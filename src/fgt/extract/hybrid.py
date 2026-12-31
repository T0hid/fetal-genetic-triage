"""Hybrid extractor: rule dictionary + one or more LLMs, with optional LLM verification.

Design follows two published observations:
- dictionary matching is precise but misses free-text phrasing, and combining it with a
  learned model improves recall (PhenoTagger, Luo et al. 2021, doi:10.1093/bioinformatics/btab019;
  dictionary NLP + LLM refinement, Wu et al. 2024, doi:10.1186/s12911-024-02698-7);
- LLMs map phrases to HPO far better when they choose among retrieved ontology terms than
  when they write IDs themselves (RAG-HPO, Garcia et al. 2025, doi:10.1186/s13073-025-01521-w).

Merge rule (settled on the tune split only):
1. LLM findings are kept when at least `min_votes` of the LLMs give the same term and status
   (with one LLM, every LLM finding is kept).
2. Rule findings are added unless an LLM finding already covers the same concept (same
   term, or an ancestor/descendant with the same status).
3. Optional verification: findings proposed by only one source are shown to the first LLM
   with the report; it answers yes/no for each. Unconfirmed ones are dropped.
"""
from __future__ import annotations

import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

from ..kb import KB
from . import Extraction, Finding
from .llm import LLMClient, LLMError, LLMExtractor, _schema
from .rules import RuleExtractor, _reconcile, not_counted

VERIFY_SYSTEM = "You check findings extracted from a fetal imaging report. Return only JSON."
VERIFY_USER = """Report:
<<<
{report}
>>>

For each candidate below, answer true if the report states it for this fetus with the given
status (present = seen; absent = stated normal or not seen; uncertain = suspected or possible),
and false otherwise. A broader or narrower wording of the same finding counts as true.

{items}

Return JSON: {{"answers": [true or false, one per candidate, in order]}}"""


ANSWERS_SCHEMA = _schema("checked_findings", {"answers": {"type": "array", "items": {"type": "boolean"}}})


class HybridExtractor:
    name = "hybrid"

    def __init__(self, kb: KB, clients: list[LLMClient], min_votes: int = 1, verify: bool = False,
                 keep_rules: bool = True):
        self.kb = kb
        self.rules = RuleExtractor(kb)
        self.llms = [LLMExtractor(kb, c, fallback=False) for c in clients]
        self.min_votes, self.verify, self.keep_rules = min_votes, verify, keep_rules

    def _covered(self, f: Finding, others: list[Finding]) -> bool:
        ont = self.kb.ont
        return any(o.status == f.status and (o.hpo_id == f.hpo_id or ont.is_a(o.hpo_id, f.hpo_id)
                                             or ont.is_a(f.hpo_id, o.hpo_id)) for o in others)

    def extract(self, text: str) -> Extraction:
        ex = Extraction(extractor=self.name)
        rule_ex = self.rules.extract(text)
        ex.ga_weeks = rule_ex.ga_weeks
        llm_runs = []
        with ThreadPoolExecutor(max_workers=max(1, len(self.llms))) as pool:  # models run side by side
            jobs = [pool.submit(x.extract, text) for x in self.llms]
        for x, job in zip(self.llms, jobs):
            try:
                r = job.result()
            except (LLMError, json.JSONDecodeError) as e:
                ex.warnings.append(f"{x.client.model}: LLM failed ({e}); continuing without it")
                continue
            if not r.findings and any(w.startswith("LLM failed") for w in r.warnings):
                ex.warnings += [f"{x.client.model}: {w}" for w in r.warnings]  # a failed model gets no vote
                continue
            llm_runs.append(r)
        if not llm_runs:
            rule_ex.warnings += [*ex.warnings, "No LLM available; rule extractor only"]
            return rule_ex
        for r in llm_runs:
            ex.warnings += r.warnings
            if ex.ga_weeks is None:
                ex.ga_weeks = r.ga_weeks
        votes = Counter((f.hpo_id, f.status) for r in llm_runs for f in {(g.hpo_id, g.status): g for g in r.findings}.values())
        first = {}
        for r in llm_runs:
            for f in r.findings:
                first.setdefault((f.hpo_id, f.status), f)
        need = min(self.min_votes, len(llm_runs))
        llm_keep = [first[k] for k, v in votes.items() if v >= need]
        llm_weak = [first[k] for k, v in votes.items() if v < need]
        merged = list(llm_keep)
        rule_only = []
        if self.keep_rules:
            for f in rule_ex.findings:
                if not self._covered(f, merged):
                    rule_only.append(f)
        single = rule_only + (llm_weak if self.verify else [])
        if self.verify and single:
            single = self._verify(text, single, ex)
        elif not self.verify:
            single = rule_only
        merged += single
        ex.findings = _reconcile(self.kb, merged)
        self._pass_on(rule_ex, ex)
        return ex

    def _pass_on(self, rule_ex: Extraction, ex: Extraction) -> None:
        """Warnings of the rule reader that still hold after the AI reading."""
        ont = self.kb.ont
        counted = {f.hpo_id for f in ex.findings if f.status != "absent"}
        disputed = [h for h in rule_ex.elsewhere if h in counted]
        ex.elsewhere = [h for h in rule_ex.elsewhere if h not in counted]
        ex.warnings += [w for w in rule_ex.warnings if not (rule_ex.elsewhere and w == not_counted(ont, rule_ex.elsewhere))]
        if ex.elsewhere:
            ex.warnings.append(not_counted(ont, ex.elsewhere))
        if disputed:
            ex.warnings.append(f"Check whose finding this is: {', '.join(ont.label(h) for h in disputed)}. The AI reader counted it in "
                               "this fetus, but the text seems to put it in a relative or an earlier pregnancy.")

    def _verify(self, text: str, cands: list[Finding], ex: Extraction) -> list[Finding]:
        items = "\n".join(f"{i}. {self.kb.ont.label(f.hpo_id)}: {f.status} (wording: \"{f.evidence[:80]}\")"
                          for i, f in enumerate(cands, 1))
        try:
            ans = self.llms[0].client.chat_json(VERIFY_SYSTEM, VERIFY_USER.format(report=text, items=items),
                                              ANSWERS_SCHEMA).get("answers", [])
        except (LLMError, json.JSONDecodeError) as e:
            ex.warnings.append(f"Verification failed ({e}); kept rule findings, dropped unverified LLM ones")
            return [f for f in cands if f.source != "llm"]
        out = []
        for f, a in zip(cands, ans):
            if a is True or str(a).lower() == "true":
                out.append(f)
        return out
