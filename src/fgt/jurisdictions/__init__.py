"""Jurisdiction-specific prenatal genomic testing pathway modules (Requirement 22).

Separates the international phenotype/evidence core from country-specific policy proposals,
professional guidance, and funded eligibility criteria.

Supported modules:
  - `neutral`: Jurisdiction-neutral international core (no country-specific reimbursement claims)
  - `au_msac1793`: Australia — RANZCOG C-Obs 35 v3.0 (Oct 2024 guidance) + MSAC 1793 (Deferred July 2026 PSD)
  - `uk_nhs_r21`: United Kingdom — NHS National Genomic Test Directory R21 (Rapid prenatal exome sequencing)
  - `us_smfm_acmg`: United States — ACMG / SMFM / ISPD professional clinical guidance (distinct from payer coverage)

CRITICAL DISTINCTION:
Professional guidance != funded clinical coverage != regulatory approval. Every module records
its authority type, effective date, source provenance, ambiguity, and disabled unverified sub-rules.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

from ..kb import KB
from ..msac import Context, MsacCheck


@dataclass
class JurisdictionAssessment:
    jurisdiction: str
    authority_type: str              # professional_guidance | policy_proposal_deferred | national_test_directory | neutral_core
    clinical_approval_implied: bool  # always False for this research prototype
    effective_date: str
    status_summary: str
    verdict: str                     # meets | meets_excluded | grey | not_eligible | neutral_guidance | withheld
    headline: str
    met: list[str] = field(default_factory=list)
    grey: list[str] = field(default_factory=list)
    not_met: list[str] = field(default_factory=list)
    exclusions: list[str] = field(default_factory=list)
    recommended_test_order: str = ""
    disabled_unverified_rules: list[str] = field(default_factory=list)
    provenance: list[str] = field(default_factory=list)
    ambiguity_notes: list[str] = field(default_factory=list)
    raw_details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _norm_ctx(context: dict | None) -> Context:
    c = context or {}
    return Context(
        funded_genome=bool(c.get("funded_genome", False)),
        trio_available=bool(c.get("trio_available", True)),
        nt_mm=c.get("nt_mm"),
        long_bone_centile=c.get("long_bone_centile"),
        growth_centile=c.get("growth_centile"),
        placental_insufficiency=c.get("placental_insufficiency"),
        nongenetic_cause=bool(c.get("nongenetic_cause", False)),
        malformation_complex=bool(c.get("malformation_complex", False)),
    )


def _has_ancestor(kb: KB, hpos: list[str], label: str) -> bool:
    hid = kb.ont.id_for_label(label)  # a label that HPO does not have is an error here, not a "no"
    return any(kb.ont.is_a(q, hid) for q in hpos)


def _structural(kb: KB, hpos: list[str], context: dict | None = None) -> list[str]:
    """Findings that are not soft markers. A femur or humerus under the 1st centile is a skeletal finding, as in
    the main test plan."""
    centile = (context or {}).get("long_bone_centile")
    very_short = centile is not None and centile < 1
    return [q for q in hpos if q not in kb.minor_markers or (very_short and q in kb.short_long_bone)]


def _structural_systems(kb: KB, hpos: list[str], context: dict | None = None) -> set[str]:
    out = set()
    for q in _structural(kb, hpos, context):
        if q in kb.non_system:
            continue
        grp = kb.group_of(q)
        if grp:
            out.add(grp)
    return out


class NeutralJurisdiction:
    code = "neutral"

    def evaluate(
        self,
        kb: KB,
        present: list[str],
        cma_done: bool = False,
        context: dict | None = None,
        ga_weeks: float | None = None,
        mono_prob: float | None = None,
        cnv_prob: float | None = None,
        shares: dict | None = None,
    ) -> JurisdictionAssessment:
        systems = sorted(_structural_systems(kb, present, context))
        if not present:
            return JurisdictionAssessment(
                jurisdiction=self.code,
                authority_type="neutral_core",
                clinical_approval_implied=False,
                effective_date="2026-12-26",
                status_summary="Jurisdiction-neutral research phenotype summary; no local funding or regulatory rules applied.",
                verdict="withheld",
                headline="No present phenotype terms",
                provenance=["International phenotype-driven research core (no national payer rules)."],
            )
        met = [f"Structural organ systems identified ({len(systems)}): {', '.join(systems)}."] if systems else []
        return JurisdictionAssessment(
            jurisdiction=self.code,
            authority_type="neutral_core",
            clinical_approval_implied=False,
            effective_date="2026-12-26",
            status_summary="Jurisdiction-neutral international core. Apply local clinical genetics guidelines and funding rules.",
            verdict="neutral_guidance",
            headline="Jurisdiction-neutral phenotype summary (no country funding rules applied)",
            met=met,
            recommended_test_order=(
                "Follow local clinical genetics pathway (typically rapid aneuploidy + CMA, with trio ES/GS considered "
                "for major or multisystem structural anomalies)."
            ),
            provenance=["ISPD 2022 Position Statement (Van den Veyver et al., Prenat Diagn 2022); Mellis et al. 2022."],
            ambiguity_notes=["No jurisdiction-specific reimbursement eligibility is assessed in neutral mode."],
        )


class AuMsac1793Jurisdiction:
    code = "au_msac1793"

    def __init__(self, kb: KB):
        self._msac = MsacCheck(kb, set())

    def evaluate(
        self,
        kb: KB,
        present: list[str],
        cma_done: bool = False,
        context: dict | None = None,
        ga_weeks: float | None = None,
        mono_prob: float | None = None,
        cnv_prob: float | None = None,
        shares: dict | None = None,
    ) -> JurisdictionAssessment:
        ctx = _norm_ctx(context)
        raw = self._msac.run(
            present,
            shares=shares or {},
            ctx=ctx,
            cnv=cnv_prob,
            mono=mono_prob,
            cma_done=cma_done,
        )
        return JurisdictionAssessment(
            jurisdiction=self.code,
            authority_type="policy_proposal_deferred",
            clinical_approval_implied=False,
            effective_date="2026-07-30 (MSAC 1793 PSD Deferred); 2024-10 (RANZCOG C-Obs 35 v3.0)",
            status_summary=(
                "MSAC Application 1793 (Diagnostic genomic testing for fetal anomalies) was DEFERRED by MSAC on "
                "30 July 2026 — NOT an active MBS-funded item. RANZCOG C-Obs 35 v3.0 (Oct 2024) is professional "
                "clinical guidance, not a reimbursement mandate."
            ),
            verdict=raw["verdict"],
            headline=raw["label"],
            met=list(raw.get("met") or []),
            grey=list(raw.get("grey") or []),
            not_met=list(raw.get("not_met") or []),
            exclusions=list(raw.get("exclusions") or []),
            recommended_test_order=raw.get("test") or "",
            disabled_unverified_rules=[
                "MBS item AAAA/BBBB claiming eligibility is NOT active (deferred July 2026 MSAC PSD)."
            ],
            provenance=[
                "RANZCOG C-Obs 35 v3.0 (approved Oct 2024) — professional guidance.",
                "MSAC Application 1793 Ratified PICO Confirmation (Apr 2025) & Public Summary Document (30 Jul 2026, Deferred).",
            ],
            ambiguity_notes=list(raw.get("notes") or []),
            raw_details=raw,
        )


class UkNhsR21Jurisdiction:
    code = "uk_nhs_r21"

    def evaluate(
        self,
        kb: KB,
        present: list[str],
        cma_done: bool = False,
        context: dict | None = None,
        ga_weeks: float | None = None,
        mono_prob: float | None = None,
        cnv_prob: float | None = None,
        shares: dict | None = None,
    ) -> JurisdictionAssessment:
        ctx = _norm_ctx(context)
        if not present:
            return JurisdictionAssessment(
                jurisdiction=self.code,
                authority_type="national_test_directory",
                clinical_approval_implied=False,
                effective_date="NHS National Genomic Test Directory R21 (verified 2026-12-26)",
                status_summary="Research mapping of UK NHS R21 clinical indication criteria; verify against live NHS Test Directory.",
                verdict="withheld",
                headline="No present phenotype terms for R21 assessment",
                provenance=["NHS England National Genomic Test Directory — Clinical Indication R21."],
            )

        systems = _structural_systems(kb, present, context)
        met: list[str] = []
        grey: list[str] = []
        not_met: list[str] = []
        excl: list[str] = []

        # 1. Multisystem structural anomalies (>= 2 systems)
        if len(systems) >= 2:
            met.append(f"Multiple structural anomalies across {len(systems)} organ systems ({', '.join(sorted(systems))}).")

        # 2. Suspected skeletal dysplasia (excluding placental insufficiency/FGR)
        structural = _structural(kb, present, context)  # soft markers do not meet a category
        has_skel = _has_ancestor(kb, structural, "Abnormality of the skeletal system")
        if has_skel:
            met.append("Suspected skeletal dysplasia phenotype.")
            if ctx.placental_insufficiency:
                excl.append("Placental insufficiency reported; R21 excludes suspected skeletal shortening secondary to FGR/placental insufficiency.")

        # 3. Large echogenic kidneys (bilateral echogenic/enlarged kidneys with normal bladder)
        if _has_ancestor(kb, present, "Hyperechogenic kidneys") or _has_ancestor(kb, present, "Enlarged kidney"):
            met.append("Large/echogenic kidneys (verify normal bladder on scan per R21).")

        # 4. Major CNS anomaly (excluding isolated NTD)
        has_cns = _has_ancestor(kb, structural, "Abnormality of the nervous system")
        has_ntd = _has_ancestor(kb, present, "Neural tube defect")
        if has_cns and not (has_ntd and len(present) == 1):
            met.append("Major CNS anomaly (non-isolated-NTD; confirm clinical genetics MDT approval).")
        elif not structural and _has_ancestor(kb, present, "Mild fetal ventriculomegaly"):
            not_met.append("Isolated mild ventriculomegaly alone typically does not meet R21 major CNS criteria.")

        # 5. Multiple fetal contractures (excluding isolated talipes)
        has_arthrogryposis = _has_ancestor(kb, present, "Arthrogryposis multiplex congenita") or _has_ancestor(kb, present, "Joint contracture")
        has_talipes_only = len(present) == 1 and _has_ancestor(kb, present, "Talipes equinovarus")
        if has_arthrogryposis and not has_talipes_only:
            met.append("Multiple fetal contractures (excluding isolated talipes).")
        elif has_talipes_only:
            excl.append("Isolated talipes equinovarus is excluded from R21.")

        # 6. Increased NT > 6.5 mm (+ additional finding) or 3.5-6.5 mm with >= 2 systems
        if ctx.nt_mm is not None:
            if ctx.nt_mm > 6.5:
                if len(present) >= 2 or len(systems) >= 1:
                    met.append(f"Increased NT {ctx.nt_mm:.1f} mm (>6.5 mm) with additional structural/minor anomaly.")
                else:
                    grey.append(f"Isolated NT {ctx.nt_mm:.1f} mm (>6.5 mm): R21 requires an additional anomaly or MDT review.")
            elif ctx.nt_mm >= 3.5:
                if len(systems) >= 2:
                    met.append(f"Increased NT {ctx.nt_mm:.1f} mm (3.5-6.5 mm) with >=2 affected organ systems.")
                else:
                    not_met.append(f"NT {ctx.nt_mm:.1f} mm (3.5-6.5 mm) without >=2 organ systems does not meet standard R21 NT threshold.")

        # 7. Non-immune fetal hydrops (>= 2 compartments at/after 2nd trimester)
        if _has_ancestor(kb, present, "Hydrops fetalis"):
            if ga_weeks is None or ga_weeks >= 14.0:
                met.append("Non-immune fetal hydrops (confirm >=2 fluid compartments and normal QF-PCR/CMA).")
            else:
                grey.append(f"Early hydrops at {ga_weeks:.1f}w: confirm >=2 compartments at/after anomaly scan window per R21.")

        # Exclusions & prerequisites
        if ctx.nongenetic_cause:
            excl.append("Likely non-genetic/maternal/teratogenic/infectious etiology reported.")
        if ctx.placental_insufficiency and not has_skel:
            excl.append("Placental insufficiency/FGR primary cause reported (R21 exclusion).")
        if not cma_done:
            msg = "Prerequisite: rapid aneuploidy (QF-PCR) and chromosomal microarray (CMA) must be normal before/alongside R21 reporting."
            if met or grey:
                grey.append(msg)
            else:
                not_met.append(msg)

        if met and excl:
            verdict = "meets_excluded"
            headline = "Matches R21 phenotypic category, but an exclusion flag is present"
        elif met:
            verdict = "meets"
            headline = "Potentially aligns with NHS R21 phenotypic criteria (requires clinical genetics MDT & normal CMA)"
        elif grey and not excl:
            verdict = "grey"
            headline = "Borderline / incomplete R21 criteria — clinical genetics MDT review required"
        else:
            verdict = "not_eligible"
            headline = "Does not meet standard NHS R21 phenotypic criteria based on coded findings"

        return JurisdictionAssessment(
            jurisdiction=self.code,
            authority_type="national_test_directory",
            clinical_approval_implied=False,
            effective_date="NHS National Genomic Test Directory R21 (verified 2026-12-26)",
            status_summary=(
                "Research-only representation of UK NHS R21 eligibility criteria. Actual eligibility requires "
                "NHS Clinical Genetics MDT approval and current NHS Test Directory confirmation."
            ),
            verdict=verdict,
            headline=headline,
            met=met,
            grey=grey,
            not_met=not_met,
            exclusions=excl,
            recommended_test_order=(
                "QF-PCR + CMA first; if normal, R21 rapid prenatal trio exome sequencing (fetus + both parents preferred)."
                if verdict in ("meets", "grey")
                else "Standard prenatal workup (QF-PCR / CMA) per fetal medicine guidance; R21 not indicated by coded findings alone."
            ),
            disabled_unverified_rules=[
                "Automated routing to targeted single-gene pathways (R23/R24/R25 e.g. achondroplasia/thanatophoric/Apert) is disabled — requires specialist dysmorphology/radiology confirmation.",
                "Local Genomic Laboratory Hub (GLH) gestational turnaround cutoffs are not encoded.",
            ],
            provenance=[
                "NHS England National Genomic Test Directory: Clinical Indication R21 (Fetal anomalies with a likely genetic cause).",
            ],
            ambiguity_notes=[
                "Management-impact requirement ('expected to influence pregnancy/neonatal management') cannot be determined algorithmically.",
                "Normal-bladder check for echogenic kidneys and >=2 fluid compartments for hydrops require sonographic confirmation.",
            ],
        )


class UsSmfmAcmgJurisdiction:
    code = "us_smfm_acmg"

    def evaluate(
        self,
        kb: KB,
        present: list[str],
        cma_done: bool = False,
        context: dict | None = None,
        ga_weeks: float | None = None,
        mono_prob: float | None = None,
        cnv_prob: float | None = None,
        shares: dict | None = None,
    ) -> JurisdictionAssessment:
        ctx = _norm_ctx(context)
        if not present:
            return JurisdictionAssessment(
                jurisdiction=self.code,
                authority_type="professional_guidance",
                clinical_approval_implied=False,
                effective_date="ACMG 2020 (Monaghan et al.) / SMFM / ISPD 2022 guidance (verified 2026-12-26)",
                status_summary="US professional clinical guidance ONLY — does NOT represent insurance or Medicaid coverage.",
                verdict="withheld",
                headline="No present phenotype terms",
                provenance=["ACMG Points to Consider (Monaghan et al., Genet Med 2020); SMFM / ISPD guidance."],
            )

        systems = _structural_systems(kb, present, context)
        specific_structural = [q for q in _structural(kb, present, context) if q not in kb.non_system]
        has_hydrops = _has_ancestor(kb, present, "Hydrops fetalis")
        met: list[str] = []
        grey: list[str] = []
        not_met: list[str] = []
        excl: list[str] = []

        if has_hydrops:
            met.append("Non-immune hydrops fetalis: strong SMFM/ACMG indication for prenatal exome/genome sequencing when CMA is uninformative (or concurrent when high monogenic suspicion).")
        if len(systems) >= 2:
            met.append(f"Multiple major structural anomalies across {len(systems)} organ systems ({', '.join(sorted(systems))}).")
        elif len(specific_structural) >= 1:
            met.append("One or more structural fetal anomalies present (ACMG/SMFM consider ES/GS when standard karyotype/CMA is uninformative).")
        else:
            not_met.append("Only soft markers or non-structural findings coded; routine prenatal ES/GS is not indicated by ACMG/SMFM guidance.")

        if ctx.nongenetic_cause:
            excl.append("Likely non-genetic etiology reported; verify whether sequencing is clinically appropriate.")
        if not cma_done:
            grey.append("Standard karyotype/CMA not yet completed: ACMG/SMFM generally recommend CMA before ES/GS, or concurrent testing when turnaround time affects pregnancy management.")

        if met and excl:
            verdict = "meets_excluded"
            headline = "Structural anomaly present under ACMG/SMFM guidance, with non-genetic flag"
        elif met:
            verdict = "meets"
            headline = "Within ACMG/SMFM professional guidance scope for prenatal ES/GS consideration (not a coverage determination)"
        else:
            verdict = "not_eligible"
            headline = "Outside standard ACMG/SMFM structural-anomaly sequencing indications"

        return JurisdictionAssessment(
            jurisdiction=self.code,
            authority_type="professional_guidance",
            clinical_approval_implied=False,
            effective_date="ACMG 2020 (Monaghan et al.) / SMFM / ISPD 2022 guidance (verified 2026-12-26)",
            status_summary=(
                "Professional clinical guidance only (ACMG/SMFM/ISPD). US commercial/Medicaid insurance coverage "
                "and prior authorization policies vary by payer and are NOT modeled here."
            ),
            verdict=verdict,
            headline=headline,
            met=met,
            grey=grey,
            not_met=not_met,
            exclusions=excl,
            recommended_test_order=(
                "Karyotype + CMA first (or concurrent ES/GS if high monogenic suspicion & time-critical); trio sequencing preferred with formal pre/post-test genetic counseling (VUS & secondary findings)."
                if verdict in ("meets", "meets_excluded")
                else "Standard prenatal screening/diagnostic pathway; ES/GS not indicated from isolated soft markers."
            ),
            disabled_unverified_rules=[
                "US payer-specific medical necessity / prior-authorization coverage rules are disabled (vary across plans and states).",
                "ACMG secondary findings opt-in/opt-out consent workflow is not implemented.",
            ],
            provenance=[
                "Monaghan et al. (ACMG), Genet Med 2020 (doi:10.1038/s41436-019-0731-7).",
                "SMFM Consult Series / ISPD 2022 Updated Position Statement (Van den Veyver et al., Prenat Diagn 2022).",
            ],
            ambiguity_notes=[
                "Guidance does not equate to insurance reimbursement or clinical clearance.",
                "Pre-test and post-test counseling regarding VUS and incidental findings is mandatory under ACMG/SMFM guidance.",
            ],
        )


SUPPORTED_JURISDICTIONS = ("neutral", "au_msac1793", "uk_nhs_r21", "us_smfm_acmg")


def evaluate_jurisdiction(
    jurisdiction: str,
    kb: KB,
    present: list[str],
    cma_done: bool = False,
    context: dict | None = None,
    ga_weeks: float | None = None,
    mono_prob: float | None = None,
    cnv_prob: float | None = None,
    shares: dict | None = None,
) -> dict[str, Any]:
    code = (jurisdiction or "neutral").strip().lower()
    if code not in SUPPORTED_JURISDICTIONS:
        raise ValueError(f"Unsupported jurisdiction '{jurisdiction}'. Supported: {', '.join(SUPPORTED_JURISDICTIONS)}")
    if code == "neutral":
        eng = NeutralJurisdiction()
    elif code == "au_msac1793":
        eng = AuMsac1793Jurisdiction(kb)
    elif code == "uk_nhs_r21":
        eng = UkNhsR21Jurisdiction()
    else:
        eng = UsSmfmAcmgJurisdiction()
    return eng.evaluate(
        kb=kb,
        present=present,
        cma_done=cma_done,
        context=context,
        ga_weeks=ga_weeks,
        mono_prob=mono_prob,
        cnv_prob=cnv_prob,
        shares=shares,
    ).to_dict()
