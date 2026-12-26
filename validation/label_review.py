"""Specialist review of the reference labels, which were written by Claude and not by a clinician.

    python validation/label_review.py --make validation/review/label_review.csv
    python validation/label_review.py --score validation/review/label_review.csv

One row per label on the 46 published reports, plus one MISSED row per report for findings the
labels left out. The reviewer fills agree (y or n), corrected_term and corrected_status. The
sheet does not show what the tool or any model extracted, so the review is not steered by them.
Report texts are excerpts of published articles: check each licence before passing the sheet on.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLUMNS = ["report_id", "doi", "report_text", "label", "status", "agree", "corrected_term", "corrected_status", "comment"]


def rows() -> list[dict]:
    out = []
    for f in ("published_tune.json", "published_test.json"):
        for r in json.loads((HERE / f).read_text())["reports"]:
            for i, (label, status) in enumerate([*r["gold"], ("MISSED", "")]):
                out.append({"report_id": r["id"], "doi": r.get("doi", ""), "report_text": r["text"] if i == 0 else "",
                            "label": label, "status": status})
    return out


def score(path: Path) -> dict:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rs = list(csv.DictReader(fh))
    lab = [r for r in rs if r["label"] != "MISSED"]
    ans = Counter((r["agree"] or "").strip().lower()[:1] for r in lab)
    done = ans["y"] + ans["n"]
    return {"labels": len(lab), "reviewed": done, "agreed": ans["y"],
            "agreement": round(ans["y"] / done, 3) if done else None,
            "reports_with_missed_findings": sum(1 for r in rs if r["label"] == "MISSED" and (r["corrected_term"] or "").strip()),
            "to_change": [{k: r[k] for k in ("report_id", "label", "status", "corrected_term", "corrected_status", "comment")}
                          for r in rs if (r["agree"] or "").strip().lower()[:1] == "n" or (r["corrected_term"] or "").strip()]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--make")
    g.add_argument("--score")
    a = ap.parse_args()
    if a.score:
        print(json.dumps(score(Path(a.score)), indent=1))
        return 0
    p = Path(a.make)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "x", newline="", encoding="utf-8-sig") as fh:  # never overwrite a filled sheet
        w = csv.DictWriter(fh, COLUMNS, restval="")
        w.writeheader()
        w.writerows(rows())
    print(f"{p}: {len(rows())} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
