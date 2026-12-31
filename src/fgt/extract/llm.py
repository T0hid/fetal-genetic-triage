"""LLM extractor for a locally hosted model behind an OpenAI-compatible API
(Ollama, llama.cpp server, vLLM, LM Studio). No data leaves the machine if the
server is local.

Step 1: the LLM lists findings as written in the report, with status and GA.
Step 2: for each finding, TermIndex returns candidate HPO terms; the LLM picks
one candidate number (or none). The LLM never writes an HPO ID itself, and any
answer outside the candidate list is rejected.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import urllib.error
import urllib.request
from pathlib import Path

from ..kb import KB
from . import Extraction, Finding
from .rules import RuleExtractor, _reconcile, parse_ga

STEP1_SYSTEM = (
    "You extract findings from fetal ultrasound or fetal MRI reports. "
    "Return only JSON. List every fetal finding the report mentions, including findings "
    "stated as normal or absent. Do not interpret, diagnose or add findings that are not written."
)
STEP1_USER = """Report:
<<<
{report}
>>>

Return JSON: {{"gestational_age_weeks": number or null,
 "findings": [{{"text": "finding in plain clinical words, e.g. 'short femur'",
               "evidence": "exact words copied from the report",
               "status": "present" | "absent" | "uncertain",
               "gestational_age_weeks": number or null}}]}}
Rules: 'present' = described as seen. 'absent' = explicitly normal, not seen or excluded.
'uncertain' = possible, suspected, query, cannot exclude. For 'normal heart', give
text 'abnormal heart morphology' with status 'absent'.
List each finding separately (e.g. 'cleft lip and palate' gives two findings). Expand
abbreviations (NT, NF, SUA, CH, VSD, EIF, FGR). When a measurement is reported as abnormal
(e.g. NT 3.5 mm or more, a biometry value below the 3rd or 5th centile or below -2 SD), give the
finding it implies, e.g. 'increased nuchal translucency', 'short femur', 'small head circumference'.
Only describe this fetus: skip findings of earlier pregnancies, siblings or after birth."""

STEP2_SYSTEM = "You map fetal findings to the best Human Phenotype Ontology term from numbered lists. Return only JSON."
STEP2_USER = """For each finding, pick the single most specific candidate that the finding fully
supports. Prefer a fetal-specific term (e.g. 'Fetal ascites') when one fits. Do not pick a term
that adds information not in the finding. If none fits, answer 0.

{blocks}

Return JSON: {{"choices": [one number per finding, in order]}}"""


def _schema(name: str, properties: dict) -> dict:
    """JSON schema in the form OpenAI-compatible servers take. Strict mode needs every field listed as required."""
    return {"type": "json_schema", "json_schema": {"name": name, "strict": True, "schema": _closed(properties)}}


def _closed(properties: dict) -> dict:
    return {"type": "object", "properties": properties, "required": list(properties), "additionalProperties": False}


_WEEKS = {"type": ["number", "null"]}
FINDINGS_SCHEMA = _schema("fetal_findings", {
    "gestational_age_weeks": _WEEKS,
    "findings": {"type": "array", "items": _closed({
        "text": {"type": "string"}, "evidence": {"type": "string"},
        "status": {"type": "string", "enum": ["present", "absent", "uncertain"]},
        "gestational_age_weeks": _WEEKS})}})
CHOICES_SCHEMA = _schema("term_choices", {"choices": {"type": "array", "items": {"type": "integer"}}})


class LLMError(RuntimeError):
    pass


class LLMClient:
    """OpenAI-compatible chat client.

    The API key is never passed on the command line or stored: it is read from the
    environment variable named by `api_key_env` (default FGT_LLM_API_KEY). A local
    server needs no key. Token usage is counted in `self.usage` so runs can report spend.

    Answers are asked for as JSON that follows a schema. Models that think before answering spend tokens on
    it, so `max_tokens` leaves room and an answer that was cut off is an error, never a shorter finding list.
    A server that refuses an optional setting (schema, temperature, reasoning) is asked once more without
    them. The privacy settings are never dropped.
    """

    def __init__(self, base_url: str = "http://localhost:11434/v1", model: str = "medgemma-27b-text",
                 api_key_env: str = "FGT_LLM_API_KEY", timeout: float = 300.0, temperature: float = 0.0,
                 max_tokens: int = 12000, cache_dir: str | Path | None = None, extra_body: dict | None = None,
                 reasoning_effort: str | None = "low"):
        self.base_url = base_url.rstrip("/")
        self.model, self.timeout, self.temperature, self.max_tokens = model, timeout, temperature, max_tokens
        self.cache_dir = Path(cache_dir) if cache_dir else None  # replay identical calls (prompts and answers only)
        self.extra_body = extra_body or {}
        self.reasoning_effort = reasoning_effort
        self._key = os.environ.get(api_key_env, "local")
        self.usage = {"calls": 0, "prompt_tokens": 0, "completion_tokens": 0, "cost": 0.0}

    def _post(self, body: dict) -> dict:
        req = urllib.request.Request(
            self.base_url + "/chat/completions", data=json.dumps(body).encode(),
            headers={"Content-Type": "application/json", "Authorization": f"Bearer {self._key}"})
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            return json.load(r)

    def chat_json(self, system: str, user: str, schema: dict | None = None) -> dict:
        cache = None
        if self.cache_dir:
            key = hashlib.sha256(json.dumps([self.model, self.extra_body, self.reasoning_effort, schema, system,
                                             user]).encode()).hexdigest()[:24]
            cache = self.cache_dir / f"{key}.json"
            if cache.exists():
                return _parse_json(json.loads(cache.read_text(encoding="utf-8"))["content"])
        body = {"model": self.model, "max_tokens": self.max_tokens,
                "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}],
                **self.extra_body}
        optional: dict = {"temperature": self.temperature}
        if schema:
            optional["response_format"] = schema
        if "openrouter.ai" in self.base_url:
            body["usage"] = {"include": True}  # OpenRouter returns cost per call
            # only providers that neither keep nor train on the text; no such provider = the call fails
            body.setdefault("provider", {"data_collection": "deny", "zdr": True})
            if self.reasoning_effort:
                optional["reasoning"] = {"effort": self.reasoning_effort}
        try:
            try:
                resp = self._post({**optional, **body})
            except urllib.error.HTTPError as e:
                if e.code not in (400, 422):
                    raise
                resp = self._post(body)
            choice = resp["choices"][0]
            content = choice["message"]["content"] or ""
        except Exception as e:  # network, HTTP or schema errors; the key is never included
            raise LLMError(f"LLM call failed: {type(e).__name__}: {str(e)[:200]}") from e
        u = resp.get("usage") or {}
        self.usage["calls"] += 1
        self.usage["prompt_tokens"] += u.get("prompt_tokens", 0) or 0
        self.usage["completion_tokens"] += u.get("completion_tokens", 0) or 0
        self.usage["cost"] += float(u.get("cost", 0) or 0)
        if choice.get("finish_reason") == "length":
            raise LLMError(f"The answer was cut off at {self.max_tokens} tokens")
        out = _parse_json(content)
        if cache:
            cache.parent.mkdir(parents=True, exist_ok=True)
            cache.write_text(json.dumps({"model": self.model, "content": content}), encoding="utf-8")
        return out

    def __repr__(self):  # never show the key
        return f"LLMClient({self.base_url!r}, {self.model!r})"


def _parse_json(content: str) -> dict:
    content = re.sub(r"^```(?:json)?|```$", "", content.strip(), flags=re.M).strip()
    m = re.search(r"\{.*\}", content, re.S)
    if not m:
        raise LLMError(f"No JSON in LLM output: {content[:200]!r}")
    return json.loads(m.group(0))


class LLMExtractor:
    name = "llm"

    def __init__(self, kb: KB, client: LLMClient, n_candidates: int = 15, fallback: bool = True):
        self.kb, self.client, self.k = kb, client, n_candidates
        self.rules = RuleExtractor(kb) if fallback else None
        self.rules_dict = RuleExtractor(kb)

    def _candidates(self, text: str, evidence: str) -> list[tuple[str, str]]:
        ont = self.kb.ont
        seen, out = set(), []

        def add(hid, surface):
            if hid not in seen and hid in ont.terms:
                seen.add(hid)
                out.append((hid, surface))
        if self.rules_dict is not None:  # dictionary hits on the finding text first
            for q in (text, evidence):
                for f in self.rules_dict.extract(q).findings:
                    add(f.hpo_id, ont.label(f.hpo_id))
        for q in (text, evidence):
            for hid, surface, _ in self.kb.index.search(q, self.k):
                add(hid, surface)
        # fetal-specific descendants of the leading candidates
        for hid, _ in list(out[:5]):
            for d in sorted(ont.descendants(hid)):
                lab = ont.label(d).lower()
                if d != hid and ("fetal" in lab or "prenatal" in lab):
                    add(d, ont.label(d))
        return out[: self.k + 5]

    def extract(self, text: str) -> Extraction:
        ex = Extraction(extractor=self.name)
        s1 = None
        for attempt in range(2):  # one retry: hosted models occasionally return broken JSON
            try:
                s1 = self.client.chat_json(STEP1_SYSTEM, STEP1_USER.format(report=text) + (" " * attempt), FINDINGS_SCHEMA)
                break
            except (LLMError, json.JSONDecodeError) as e:
                err = e
        if s1 is None:
            e = err
            if self.rules is None:
                ex.warnings.append(f"LLM failed on this report: {e}")
                return ex
            fb = self.rules.extract(text)
            fb.warnings.append(f"LLM unavailable, used rule extractor: {e}")
            return fb
        ga = s1.get("gestational_age_weeks")
        ex.ga_weeks = float(ga) if isinstance(ga, (int, float)) else parse_ga(text)
        items = []
        for item in s1.get("findings", []):
            if not isinstance(item, dict):
                continue
            ftext = str(item.get("text", "")).strip()
            evidence = str(item.get("evidence", ftext)).strip()
            status = item.get("status", "present")
            if status not in ("present", "absent", "uncertain") or not ftext:
                continue
            if evidence and evidence.lower() not in text.lower():
                ex.warnings.append(f"Evidence not found verbatim in report, kept with caution: {evidence!r}")
            cands = self._candidates(ftext, evidence)
            if not cands:
                ex.warnings.append(f"No HPO candidates for {ftext!r}")
                continue
            items.append((item, ftext, evidence, status, cands))
        out: list[Finding] = []
        for start in range(0, len(items), 12):  # batches of 12 findings per call
            chunk = items[start:start + 12]
            blocks = []
            for j, (_, ftext, evidence, _, cands) in enumerate(chunk, 1):
                listing = "\n".join(f"  {i}. {self.kb.ont.label(h)}" + (f" (also: {sf})" if sf != self.kb.ont.label(h) else "")
                                    for i, (h, sf) in enumerate(cands, 1))
                blocks.append(f"Finding {j}: \"{ftext}\" (report wording: \"{evidence}\")\n{listing}")
            try:
                choices = self.client.chat_json(STEP2_SYSTEM, STEP2_USER.format(blocks="\n\n".join(blocks)),
                                                CHOICES_SCHEMA).get("choices", [])
            except (LLMError, json.JSONDecodeError) as e:
                ex.warnings.append(f"Term choice failed: {e}")
                continue
            if len(choices) != len(chunk):  # answers can no longer be matched to findings
                ex.warnings.append(f"Term choice gave {len(choices)} answers for {len(chunk)} findings; not coded: "
                                   + "; ".join(repr(x[1]) for x in chunk))
                continue
            for (item, ftext, evidence, status, cands), choice in zip(chunk, choices):
                try:
                    choice = int(choice)
                except (TypeError, ValueError):
                    continue
                if not 1 <= choice <= len(cands):
                    ex.warnings.append(f"No suitable HPO term for {ftext!r}")
                    continue
                g = item.get("gestational_age_weeks")
                out.append(Finding(cands[choice - 1][0], "", status, evidence,
                                   float(g) if isinstance(g, (int, float)) else ex.ga_weeks, "llm"))
        ex.findings = _reconcile(self.kb, out)
        return ex
