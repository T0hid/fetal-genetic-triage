"""Which reader finds the most in scan reports: rules alone, or rules with one or two language models.

Step 1 scores every set-up on the tune split and names the best one. Step 2 scores only that one, once, on the
frozen test split. Nothing is chosen on the test split.

    export FGT_LLM_API_KEY=...            never on the command line
    python validation/compare_readers.py tune OUT.json [--models a,b,c] [--cache FOLDER]
    python validation/compare_readers.py test OUT.json TEST.json [--cache FOLDER]
    python validation/compare_readers.py rules tune|test [OUT.json]     rules alone, offline, no key needed

The reports are excerpts of published articles, so no patient text is sent. Before tuning, each model is checked
against OpenRouter's public list of endpoints: a model without a provider that stores nothing is left out,
because real reports could not be sent to it.

Read this before trusting the result. The reference labels were written by Claude, not by a clinician. A Claude
model is likely to agree with them more often than it should. Have a fetal medicine specialist correct the labels
first (validation/label_review.py), then run both steps again.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import itertools
import json
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

from fgt.extract import fetal_map  # noqa: E402
from fgt.extract.hybrid import HybridExtractor  # noqa: E402
from fgt.extract.llm import LLMClient  # noqa: E402
from fgt.extract.rules import RuleExtractor  # noqa: E402
from fgt.kb import build_kb  # noqa: E402

URL = "https://openrouter.ai/api/v1"
MODELS = ("anthropic/claude-sonnet-5.6", "moonshotai/kimi-k3.1-pro", "z-ai/glm-5.4", "google/gemma-4-31b-it",
          "google/gemma-3-27b-it")


def storing_nothing(models: list[str]) -> dict[str, list[str]]:
    """Providers per model that keep no text at all. Endpoints that keep text for abuse checks do not count."""
    with urllib.request.urlopen(f"{URL}/endpoints/zdr", timeout=60) as r:
        rows = json.load(r)["data"]
    return {m: sorted({e["provider_name"] for e in rows if e["model_id"] == m and not e.get("safety_retention")}) for m in models}


def score(reader, reports: list[dict], kb) -> dict:
    """Exact HPO term and status. Fetal and general forms of the same finding count as one."""
    same = fetal_map(kb.ont)
    tp = fp = fn = failed = 0
    for r in reports:
        ex = reader.extract(r["text"])
        failed += any("LLM failed" in w or "No LLM available" in w or "Term choice" in w for w in ex.warnings)
        found = {(same.get(f.hpo_id, f.hpo_id), f.status) for f in ex.findings}
        gold = {(same.get(i, i), s) for label, s in r["gold"] if (i := kb.ont.id_for_label(label))}
        tp, fp, fn = tp + len(found & gold), fp + len(found - gold), fn + len(gold - found)
    p, q = tp / max(1, tp + fp), tp / max(1, tp + fn)
    return {"precision": round(p, 3), "recall": round(q, 3), "f1": round(2 * p * q / max(1e-9, p + q), 3),
            "reports_with_a_failed_call": failed}


def age_check(reader, reports: list[dict]) -> dict:
    """How often the gestational age read from the text is within half a week of the labelled one."""
    rows = [(r["ga"], reader.extract(r["text"]).ga_weeks) for r in reports if r.get("ga") is not None]
    return {"reports_with_an_age": len(rows), "within_half_a_week": sum(b is not None and abs(a - b) <= 0.5 for a, b in rows),
            "not_read": sum(b is None for _, b in rows)}


def readers(models: list[str], kb, cache: Path | None) -> dict:
    client = {m: LLMClient(URL, m, cache_dir=cache) for m in models}
    out: dict = {"rules": RuleExtractor(kb)}
    out |= {m: HybridExtractor(kb, [client[m]]) for m in models}
    out |= {f"{a} + {b}": HybridExtractor(kb, [client[a], client[b]], min_votes=2) for a, b in itertools.combinations(models, 2)}
    return out


def load(split: str) -> list[dict]:
    path = HERE / f"published_{split}.json"
    if split == "test":
        want = (HERE / "published_test.sha256").read_text().split()[0]
        if hashlib.sha256(path.read_bytes()).hexdigest() != want:
            raise SystemExit("The test split was changed. It is frozen")
    return json.loads(path.read_text(encoding="utf-8"))["reports"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    t = sub.add_parser("tune")
    t.add_argument("out", type=Path)
    t.add_argument("--models", default=",".join(MODELS))
    e = sub.add_parser("test")
    e.add_argument("tuned", type=Path)
    e.add_argument("out", type=Path)
    for p in (t, e):
        p.add_argument("--cache", type=Path)
    r = sub.add_parser("rules")
    r.add_argument("split", choices=("tune", "test"))
    r.add_argument("out", type=Path, nargs="?")
    a = ap.parse_args()
    if a.step == "rules":
        kb = build_kb()
        reader = RuleExtractor(kb)
        result = {"date": dt.date.today().isoformat(), "split": a.split, "rules": score(reader, load(a.split), kb),
                  "gestational_age": age_check(reader, load(a.split)),
                  "caution": "Reference labels were written by Claude, not by a clinician."}
        if a.out:
            a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(result, indent=2))
        return
    if not os.environ.get("FGT_LLM_API_KEY"):
        raise SystemExit("Set FGT_LLM_API_KEY first")
    kb = build_kb()
    if a.step == "tune":
        models = [m.strip() for m in a.models.split(",") if m.strip()]
        private = storing_nothing(models)
        usable = [m for m in models if private[m]]
        for m in sorted(set(models) - set(usable)):
            print(f"Left out, no provider that stores nothing: {m}")
        rows = {}
        for name, reader in readers(usable, kb, a.cache).items():
            rows[name] = score(reader, load("tune"), kb)
            print(name, rows[name], flush=True)
        clean = {k: v for k, v in rows.items() if not v["reports_with_a_failed_call"]}
        result = {"date": dt.date.today().isoformat(), "split": "tune", "providers_storing_nothing": private, "results": rows,
                  "chosen": max(clean, key=lambda k: clean[k]["f1"]),
                  "caution": "Reference labels were written by Claude, not by a clinician."}
    else:
        chosen = json.loads(a.tuned.read_text(encoding="utf-8"))["chosen"]
        if a.out.exists():
            raise SystemExit("The test split is scored once. The output file already exists")
        models = [] if chosen == "rules" else chosen.split(" + ")
        built = readers(models, kb, a.cache)
        result = {"date": dt.date.today().isoformat(), "split": "test", "chosen_on_tune": chosen,
                  "results": {k: score(built[k], load("test"), kb) for k in dict.fromkeys(("rules", chosen))},
                  "caution": "Reference labels were written by Claude, not by a clinician."}
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
