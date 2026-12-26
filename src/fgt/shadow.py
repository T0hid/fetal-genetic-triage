"""Default-off local governed shadow-mode evaluation harness (Requirement 23).

Independent of clinical care: designed for prospective multicentre evaluation under ethics/HREC
and site governance approval. Never transmits clinical data externally and never modifies patient care.

Privacy & Governance Controls:
  - Disabled by default (`FGT_SHADOW_ENABLED=1` + explicit `GovernanceConfig` required).
  - Rejects obvious direct identifiers (email, DOB-like strings, spaces/names in study_id).
  - Treats rare HPO + gestational age + candidate-gene combinations as POTENTIALLY IDENTIFYING
    (never claims "zero-PHI" by assumption).
  - Applies small-cell suppression (default `min_cell_size >= 5`) to all aggregate exports.
  - Blocks record-level exports unless explicit `governance_review_approved=True` is supplied.
  - Includes `close_call_disagreement_audit()` to test whether `decision.py` "close" predictions
    correlate with clinician / independent adjudication disagreement.
"""
from __future__ import annotations

import datetime as dt
import json
import math
import os
import re
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

STUDY_ID_RE = re.compile(r"^[A-Z0-9][A-Z0-9._-]{2,47}$")
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
DOB_RE = re.compile(r"\b(?:19|20)\d{2}[-/]\d{2}[-/]\d{2}\b")


@dataclass(frozen=True)
class GovernanceConfig:
    site_id: str
    ethics_approval_id: str
    consent_model: str               # e.g. "written_informed_consent" | "hrec_waiver_shadow_audit"
    retention_days: int = 365
    min_cell_size: int = 5
    protocol_version: str = "shadow-protocol-v1.0"
    enabled: bool = False

    def validate(self) -> None:
        if not self.enabled:
            raise PermissionError("Shadow-mode evaluation is disabled by default. Explicit governance activation is required.")
        if not self.site_id.strip() or not self.ethics_approval_id.strip():
            raise ValueError("site_id and ethics_approval_id are mandatory for shadow-mode logging.")
        if self.retention_days < 1 or self.retention_days > 3650:
            raise ValueError("retention_days must be between 1 and 3650.")
        if self.min_cell_size < 5:
            raise ValueError("min_cell_size must be >= 5 for small-cell protection.")


@dataclass
class ShadowRecord:
    study_id: str
    site_id: str
    recorded_utc: str
    model_version: str
    kb_hash: str
    calibration_version: str
    ga_bucket: str                           # coarsened GA bucket (e.g. "<14w", "14-20w", "20-24w", ">24w", "unknown")
    n_present_hpo: int
    organ_group: str
    decision_level: str                      # clear | close | rule | insufficient | unknown
    tool_answer: str
    tool_top_gene_rank_bucket: str           # e.g. "top1", "top5", "top10", "gt10", "none"
    blinded_clinician_verdict: str           # sequence | consider | no | uncertain
    adjudicated_verdict: str | None = None   # independent adjudication (optional until follow-up)
    subsequent_outcome: str | None = None    # diagnosed | unsolved | vus | pending
    disagreement: bool | None = None
    reidentification_warning: str = (
        "Potentially identifying in combination (rare fetal HPO/organ/GA/gene patterns). "
        "Governed research record — NOT zero-PHI."
    )
    notes_redacted: bool = True

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def coarsen_ga(ga_weeks: float | None) -> str:
    if ga_weeks is None:
        return "unknown"
    if ga_weeks < 14.0:
        return "<14w"
    if ga_weeks < 20.0:
        return "14-19w"
    if ga_weeks <= 24.0:
        return "20-24w"
    return ">24w"


def _reject_direct_identifiers(study_id: str, extra_strings: list[str]) -> None:
    if not STUDY_ID_RE.match(study_id):
        raise ValueError(
            f"study_id '{study_id}' must be a pseudonymous uppercase alphanumeric code (3-48 chars, no spaces/names)."
        )
    for s in extra_strings:
        if not s:
            continue
        if EMAIL_RE.search(s) or DOB_RE.search(s):
            raise ValueError("Direct identifier pattern (email or date-of-birth) detected and rejected.")


class ShadowAuditStore:
    """Local JSONL shadow-mode store with strict governance gates and small-cell suppressed exports."""

    def __init__(self, store_path: Path, governance: GovernanceConfig):
        governance.validate()
        self.path = Path(store_path)
        self.gov = governance

    def append(
        self,
        *,
        study_id: str,
        model_version: str,
        kb_hash: str,
        calibration_version: str,
        ga_weeks: float | None,
        n_present_hpo: int,
        organ_group: str,
        decision_level: str,
        tool_answer: str,
        blinded_clinician_verdict: str,
        tool_top_gene_rank_bucket: str = "none",
        adjudicated_verdict: str | None = None,
        subsequent_outcome: str | None = None,
    ) -> ShadowRecord:
        _reject_direct_identifiers(
            study_id,
            [organ_group, decision_level, tool_answer, blinded_clinician_verdict, adjudicated_verdict or "", subsequent_outcome or ""],
        )
        # Disagreement is computed against adjudicated_verdict if available, else blinded clinician verdict
        ref_verdict = (adjudicated_verdict or blinded_clinician_verdict).strip().lower()
        t_norm = tool_answer.strip().lower()
        disagree: bool | None = None
        if ref_verdict and t_norm:
            disagree = (ref_verdict != t_norm)

        rec = ShadowRecord(
            study_id=study_id,
            site_id=self.gov.site_id,
            recorded_utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            model_version=model_version,
            kb_hash=kb_hash,
            calibration_version=calibration_version,
            ga_bucket=coarsen_ga(ga_weeks),
            n_present_hpo=int(n_present_hpo),
            organ_group=organ_group or "Unclassified",
            decision_level=decision_level or "unknown",
            tool_answer=tool_answer,
            tool_top_gene_rank_bucket=tool_top_gene_rank_bucket,
            blinded_clinician_verdict=blinded_clinician_verdict,
            adjudicated_verdict=adjudicated_verdict,
            subsequent_outcome=subsequent_outcome,
            disagreement=disagree,
        )
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec.to_dict(), sort_keys=True) + "\n")
        return rec

    def load_records(self, *, governance_review_approved: bool = False) -> list[dict[str, Any]]:
        if not governance_review_approved:
            raise PermissionError(
                "Record-level shadow-audit export requires explicit governance_review_approved=True; "
                "use export_aggregate() for small-cell suppressed summaries."
            )
        if not self.path.exists():
            return []
        return [json.loads(line) for line in self.path.read_text(encoding="utf-8").splitlines() if line.strip()]

    def _raw_load_internal(self) -> list[dict[str, Any]]:
        if not self.path.exists():
            return []
        return [json.loads(line) for line in self.path.read_text(encoding="utf-8").splitlines() if line.strip()]

    def export_aggregate(self) -> dict[str, Any]:
        """Return aggregate counts with small-cell suppression (counts 1..min_cell_size-1 masked as '<min')."""
        rows = self._raw_load_internal()
        k = self.gov.min_cell_size

        def _suppress(counter: Counter) -> dict[str, int | str]:
            out: dict[str, int | str] = {}
            for key, cnt in sorted(counter.items()):
                if 0 < cnt < k:
                    out[key] = f"<{k}_suppressed"
                else:
                    out[key] = cnt
            return out

        return {
            "governance": {
                "site_id": self.gov.site_id,
                "ethics_approval_id": self.gov.ethics_approval_id,
                "protocol_version": self.gov.protocol_version,
                "min_cell_size": k,
                "privacy_notice": (
                    "Aggregate export with small-cell suppression. Rare fetal HPO/GA/gene combinations are "
                    "potentially re-identifying; never share record-level exports without ethics/governance review."
                ),
            },
            "total_records": len(rows) if (len(rows) == 0 or len(rows) >= k) else f"<{k}_suppressed",
            "by_decision_level": _suppress(Counter(r["decision_level"] for r in rows)),
            "by_ga_bucket": _suppress(Counter(r["ga_bucket"] for r in rows)),
            "by_organ_group": _suppress(Counter(r["organ_group"] for r in rows)),
            "by_outcome": _suppress(Counter(r.get("subsequent_outcome") or "pending" for r in rows)),
            "close_call_disagreement_test": close_call_disagreement_audit(rows, min_cell_size=k),
        }


def _wilson_ci(k: int, n: int, z: float = 1.96) -> list[float] | None:
    if n <= 0:
        return None
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, centre - half), 4), round(min(1.0, centre + half), 4)]


def close_call_disagreement_audit(records: list[dict[str, Any]], min_cell_size: int = 5) -> dict[str, Any]:
    """Test whether `decision.py` 'close' calls correlate with clinician/adjudication disagreement."""
    evaluable = [r for r in records if r.get("disagreement") is not None]
    close_rows = [r for r in evaluable if r.get("decision_level") == "close"]
    clear_rows = [r for r in evaluable if r.get("decision_level") == "clear"]

    n_close = len(close_rows)
    d_close = sum(1 for r in close_rows if r["disagreement"])
    n_clear = len(clear_rows)
    d_clear = sum(1 for r in clear_rows if r["disagreement"])

    if n_close < min_cell_size or n_clear < min_cell_size:
        return {
            "status": "insufficient_sample_or_suppressed",
            "min_cell_size": min_cell_size,
            "n_evaluable": len(evaluable) if len(evaluable) >= min_cell_size else f"<{min_cell_size}_suppressed",
            "note": "Need >= min_cell_size evaluable cases in both 'close' and 'clear' strata before reporting rates.",
        }

    rate_close = d_close / n_close
    rate_clear = d_clear / n_clear
    # 2x2 Pearson chi-square (1 df) with Yates continuity correction
    a, b = d_close, n_close - d_close
    c, d = d_clear, n_clear - d_clear
    tot = a + b + c + d
    denom = (a + b) * (c + d) * (a + c) * (b + d)
    chi2_yates = (tot * max(0.0, abs(a * d - b * c) - tot / 2.0) ** 2 / denom) if denom > 0 else 0.0
    p_approx = math.erfc(math.sqrt(chi2_yates / 2.0)) if chi2_yates > 0 else 1.0

    return {
        "status": "computed",
        "n_close": n_close,
        "close_disagreement_rate": round(rate_close, 4),
        "close_disagreement_ci95": _wilson_ci(d_close, n_close),
        "n_clear": n_clear,
        "clear_disagreement_rate": round(rate_clear, 4),
        "clear_disagreement_ci95": _wilson_ci(d_clear, n_clear),
        "risk_difference_close_minus_clear": round(rate_close - rate_clear, 4),
        "chi2_yates_1df": round(chi2_yates, 4),
        "p_value_approx": round(p_approx, 5),
    }


def shadow_enabled_from_env() -> bool:
    return os.environ.get("FGT_SHADOW_ENABLED", "").strip() == "1"
