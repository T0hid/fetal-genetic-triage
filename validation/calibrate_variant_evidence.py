"""Count how variant patterns differ between causal genes and other candidate genes.

Causal side: solved fetuses of the studies used to fit the ranker (never the holdout or later studies) whose
authors gave ACMG codes. Two alleles, or one code string in a gene with only recessive disease, is read as two
altered copies; PS2 or PM6 as new in the fetus; PVS1 at any strength as a variant that stops the gene.
Other side: healthy children of public family exomes, passed through the case workflow's own filters. Every gene
that is left counts as a candidate that is not causal.

    python validation/calibrate_variant_evidence.py BACKGROUND.pkl [...]

BACKGROUND.pkl files are written by validation/whole_path_eval.py prepare. The table goes to
data/dev/variant_evidence.json.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pickle
import re
from collections import Counter
from pathlib import Path

from calibrate_shortlist import solved_cases

from fgt.case.variant_evidence import EVIDENCE_FILE, SCHEMA_VERSION, model_pattern
from fgt.fetal_kb import CURATION_STUDIES, load_fetal_kb
from fgt.kb import DEFAULT_DATA

RECESSIVE, X_LINKED = "Autosomal recessive", "X-linked"
ADD = 1  # added to every cell. A healthy family has almost no new gene-stopping variant; without this the ratio is unbounded
SHARE = 0.75  # part of the log ratio that is used; picked on the holdout studies by whole_path_eval.py choose


def causal_patterns() -> tuple[Counter, int]:
    """Origin and effect of the causal variants as published. X-linked single alleles are counted apart."""
    validity = load_fetal_kb().validity
    counts: Counter = Counter()
    without_codes = 0
    for case in solved_cases(CURATION_STUDIES):
        codes = (case["acmg"] or "").upper()
        if not re.search(r"\b(PVS1|P[SMP]\d)", codes):
            without_codes += 1
            continue
        modes = {m for g in case["genes"] if g.upper() in validity for m in validity[g.upper()].established_mois}
        if "||" in codes or modes == {RECESSIVE}:
            origin = "two_copies"
        elif re.search(r"\b(PS2|PM6)", codes):
            origin = "new"
        elif modes == {X_LINKED}:
            origin = "x_from_mother"
        else:
            origin = "one_inherited"  # the authors claimed no de novo evidence: inherited or not tested
        counts[(origin, "stops" if "PVS1" in codes else "changes")] += 1
    return counts, without_codes


def background_patterns(path: Path, members: str) -> Counter:
    """Patterns of the candidate genes of one healthy family. A gene counts once for each pattern it shows."""
    with open(path, "rb") as fh:
        family = pickle.load(fh)  # written on this machine by whole_path_eval.py
    genes, audits = family["candidates"][members]
    by_key = {a.allele.key: a for a in audits}
    counts: Counter = Counter()
    for g in genes:
        counts.update({p for m in g.models if (p := model_pattern(m, by_key, g.gene))})
    return counts


def shares(counts: Counter, origins: list[str]) -> dict[tuple[str, str], float]:
    cells = [(o, e) for o in origins for e in ("stops", "changes")]
    total = sum(counts[c] + ADD for c in cells)
    return {c: (counts[c] + ADD) / total for c in cells}


def ratios(causal: Counter, families: list[dict[str, Counter]]) -> dict[str, dict[str, float]]:
    """P(pattern | causal gene) / P(pattern | other candidate gene), with and without the parents' genotypes."""
    # Without the parents, "new" and "inherited" cannot be told apart and two alleles are not proven to be in trans.
    causal_alone: Counter = Counter()
    for (origin, effect), n in causal.items():
        causal_alone[("two_unproven" if origin == "two_copies" else "one_unresolved", effect)] += n
    out: dict[str, dict[str, float]] = {}
    for members, origins, top in (("trio", ["new", "two_copies", "x_from_mother", "one_inherited"], causal),
                                  ("fetus_only", ["two_unproven", "one_unresolved"], causal_alone)):
        p = shares(top, origins)
        q = shares(sum((f[members] for f in families), Counter()), origins)
        for o in origins:
            out[o] = {e: round(p[(o, e)] / q[(o, e)], 3) for e in ("stops", "changes")}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("backgrounds", type=Path, nargs="+")
    a = ap.parse_args()
    causal, without_codes = causal_patterns()
    families = {path.stem: {m: background_patterns(path, m) for m in ("trio", "fetus_only")} for path in a.backgrounds}

    def show(c: Counter) -> dict:
        return {f"{o}/{e}": n for (o, e), n in sorted(c.items())}

    result = {
        "schema_version": SCHEMA_VERSION, "generated_date": dt.date.today().isoformat(),
        "ratios": ratios(causal, list(families.values())),
        "causal": {"studies": list(CURATION_STUDIES), "fetuses": sum(causal.values()),
                   "left_out_without_codes": without_codes, "counts": show(causal)},
        "other_candidates": {name: {m: show(c) for m, c in f.items()} for name, f in families.items()},
        "added_to_every_count": ADD, "share_of_log_ratio": SHARE,
        "limitations": ["Causal patterns are read from ACMG codes in the papers, not from genotypes.",
                        "The rate for other genes comes from the few healthy families named here, and none is a fetus. "
                        "Their DNA came from cell lines, which carry more new variants than blood or amniotic fluid.",
                        "Authors used the same patterns to call a variant causal, so the ratios are optimistic."],
    }
    (DEFAULT_DATA / EVIDENCE_FILE).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
