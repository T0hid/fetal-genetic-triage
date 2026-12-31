"""How firm is the answer, and what would change it?

The answer (No, Maybe, Yes) follows from the single-gene chance and two cut-offs (pathway.CONSIDER and
pathway.SEQUENCE, placeholders for clinical review). Three separate questions are asked:

1. Does the 95% range cross a cut-off? The range covers the published yields and the slope that turns the
   phenotype score into a shift. It does not cover misread reports or findings the scan missed.
2. Does the answer change when one finding is left out, or an uncertain one is confirmed or ruled out?
   This covers a single reading error, one at a time.
3. Is the group large enough? With fewer than MIN_GROUP published fetuses and a range that crosses a
   cut-off, the tool does not answer.

None of this has been checked against real referral cases: whether 'close call' cases are really the ones
the tool gets wrong is a question for validation/cohort_eval.py data.
"""
from __future__ import annotations

MIN_GROUP = 100   # placeholder for clinical review
MAX_CHECKS = 12   # findings tested one at a time, to bound the time per request
INSUFFICIENT = "Not enough evidence"


def in_sentence(label: str) -> str:
    """HPO label inside a sentence: names keep their capital (Tetralogy of Fallot -> tetralogy of Fallot)."""
    return label if label[1:2].isupper() else label[:1].lower() + label[1:]


def crossed(low: float, high: float, consider: float, sequence: float) -> list[float]:
    return [c for c in (consider, sequence) if low < c <= high]


def what_changes(answer_for, word: str, present: list[str], absent: list[str], uncertain: list[str],
                 look: list[dict], label) -> list[dict]:
    """answer_for(present, absent, uncertain) -> (word, single-gene chance). One change at a time."""
    out = []

    def tryit(kind, q, p, a, u):
        w, m = answer_for(p, a, u)
        if w != word:
            out.append({"kind": kind, "hpo_id": q, "label": in_sentence(label(q)), "answer": w, "probability": m})
        return w != word
    for q in uncertain[:MAX_CHECKS]:
        rest = [x for x in uncertain if x != q]
        tryit("confirmed", q, [*present, q], absent, rest)
        if present or rest:
            tryit("ruled_out", q, present, absent, rest)
    for q in present[:MAX_CHECKS]:
        rest = [x for x in present if x != q]
        if rest:
            tryit("not_confirmed", q, rest, absent, uncertain)
    for x in look:
        x["changes_answer"] = tryit("also_seen", x["hpo_id"], [*present, x["hpo_id"]], absent, uncertain)
    return out


def assess(mono: dict, word: str, changes: list[dict], n_findings: int, pattern: str | None,
           consider: float, sequence: float, rule: str | None = None) -> dict:
    """rule: why the answer follows a guideline and not the figure (soft markers)."""
    lo, hi = mono["low"], mono["high"]
    cut = crossed(lo, hi, consider, sequence)
    fragile = [c for c in changes if c["kind"] != "also_seen"]
    rng = f"{lo:.0%} to {hi:.0%}"
    if word == INSUFFICIENT:
        level, title = "insufficient", "Not enough evidence"
        text = f"The chance of a single-gene cause could be anywhere from {rng}, which spans more than one answer."
    elif rule:
        level, title, text = "rule", "Based on a rule", rule
    elif pattern:
        level, title = "rule", "Based on a rule"
        text = "This is a known low-yield pattern. The answer follows that rule more than the numbers."
    elif cut or fragile:
        level, title = "close", "Close call"
        bits = []
        if cut:
            bits.append(f"The range ({rng}) crosses the {' and '.join(f'{c:.0%}' for c in cut)} cut-off{'s' if len(cut) > 1 else ''}.")
        if fragile:
            bits.append("The answer depends on a single finding.")
        text = " ".join(bits)
    else:
        level, title = "clear", f"Clear {word.lower()}"
        text = f"The whole range ({rng}) gives the same answer"
        text += ", but it rests on one finding." if n_findings == 1 else ", and no single finding changes it."
    return {"level": level, "title": title, "text": text, "probability": mono["probability"], "low": lo, "high": hi,
            "consider": consider, "sequence": sequence, "changes": changes}
