"""What to look for next on the scan.

Given the findings so far, each catalogued condition has a share of the phenotype fit. For a
finding q that the report does not mention, P(seen | D) = detection sensitivity x frequency of
q in D. For each structure the finding that would best separate the conditions is chosen (expected
information gain, in bits), and structures are listed by the chance that this finding is seen.

Why not list by information gain: with one finding of a published case hidden at a time, that order
recovered the hidden finding less often than this one, and no more often than a fixed checklist
(validation/next_look_eval.py). The order was chosen on those cases, so the figure is optimistic.

Limits: disease frequencies are mostly postnatal, conditions outside the catalogue are not
modelled, and only single-gene conditions are separated (not chromosome changes). It is a
prompt for the sonographer, not a replacement for a complete anatomy scan.
"""
from __future__ import annotations

import math

from .kb import load_resource
from .score import EPS, Scorer

NOTE = ("Listed by how likely each finding is, given the single-gene conditions that fit so far. It does not cover "
        "chromosome changes, and it does not replace a complete anatomy scan. In 64 published cases it was not clearly "
        "better than a fixed checklist, and it has not been tested in clinical use.")


def _h(p: float) -> float:
    return 0.0 if p <= 0 or p >= 1 else -(p * math.log2(p) + (1 - p) * math.log2(1 - p))


class NextLook:
    def __init__(self, scorer: Scorer):
        self.sc, self.kb = scorer, scorer.kb
        self.targets = [(t["structure"], [self.kb.ont.id_for_label(x) for x in t["findings"]], t.get("ga_min", 0))
                        for t in load_resource("scan_targets.json")["targets"]]

    def _freq(self, q: str) -> dict[str, float]:
        out: dict[str, float] = {}
        for t in self.sc._expand(q):
            for d, f in self.kb.prop_freq(t).items():
                if f > out.get(d, 0.0):
                    out[d] = f
        return out

    def _known(self, q: str, mentioned: list[str], absent: list[str]) -> bool:
        """Already answered: the finding, a more specific form, or an absent broader term."""
        is_a = self.kb.ont.is_a
        forms = self.sc._expand(q)
        for m in mentioned:
            if any(is_a(x, f) for x in self.sc._expand(m) for f in forms):
                return True
        return any(is_a(f, a) for a in absent for f in forms)

    def rank(self, posterior: dict[str, float], mentioned=(), absent=(), ga_weeks: float | None = None,
             cardiac_protocol: str | None = None, strategy: str | None = None, by: str = "p_seen") -> list[dict]:
        strategy = strategy or self.sc.strategy_for(ga_weeks)
        rows = []
        for structure, findings, ga_min in self.targets:
            if ga_weeks is not None and ga_weeks < ga_min:
                continue
            best = None
            for q in findings:
                if self._known(q, list(mentioned), list(absent)):
                    continue
                sens = self.sc.sensitivity_for(q, strategy, cardiac_protocol)
                fq = self._freq(q)
                p_seen = cond = 0.0
                for d, s in posterior.items():
                    p = sens * max(EPS, fq.get(d, 0.0))
                    p_seen += s * p
                    cond += s * _h(p)
                gain = max(0.0, _h(p_seen) - cond)
                if best is None or gain > best["gain_bits"]:
                    best = {"structure": structure, "hpo_id": q, "label": self.kb.ont.label(q), "gain_bits": gain,
                            "p_seen": p_seen, "_f": fq, "_s": sens}
            if best:
                rows.append(best)
        rows.sort(key=lambda r: (-r[by], r["structure"]))
        return rows

    def suggest(self, posterior: dict[str, float], present, absent=(), uncertain=(), ga_weeks=None,
                cardiac_protocol=None, strategy=None, k: int = 5) -> dict:
        if not present and not uncertain:
            return {"items": [], "note": NOTE}
        items = []
        for r in self.rank(posterior, [*present, *uncertain], absent, ga_weeks, cardiac_protocol, strategy)[:k]:
            fq, sens = r.pop("_f"), r.pop("_s")
            after = {d: s * sens * max(EPS, fq.get(d, 0.0)) / r["p_seen"] for d, s in posterior.items()}
            up = sorted(after, key=lambda d: -(after[d] - posterior[d]))[:2]
            r["if_seen"] = [{"disease_id": d, "name": self.kb.diseases[d].name, "share_now": round(posterior[d], 4),
                             "share_then": round(after[d], 4)} for d in up if after[d] > posterior[d]]
            r["gain_bits"], r["p_seen"] = round(r["gain_bits"], 4), round(r["p_seen"], 4)
            items.append(r)
        return {"items": items, "note": NOTE}
