# Jurisdiction Pathway Modules & Authoritative Source Provenance (Requirement 22)

- **Verified Date:** 2026-12-26
- **Implementation:** `src/fgt/jurisdictions/__init__.py`
- **Core Rule:** Professional clinical guidance != funded clinical coverage != regulatory approval. All outputs are **Research Use Only** (`clinical_approval_implied = False`).

| Module Code | Jurisdiction | Authority Type | Effective / Verified Status | Funded Coverage? |
|---|---|---|---|---|
| `neutral` *(default)* | International Core | `neutral_core` | ISPD 2022 / Mellis 2022 | Not assessed (apply local pathway) |
| `au_msac1793` | Australia | `policy_proposal_deferred` | RANZCOG C-Obs 35 v3.0 (Oct 2024 guidance); MSAC 1793 PICO (Apr 2025) & **PSD Deferred (30 Jul 2026)** | **NO** — MSAC 1793 was deferred in July 2026; items AAAA/BBBB are NOT active MBS items |
| `uk_nhs_r21` | United Kingdom | `national_test_directory` | NHS England National Genomic Test Directory — Clinical Indication **R21** (verified 2026-12-26) | Requires NHS Clinical Genetics MDT approval & normal QF-PCR/CMA |
| `us_smfm_acmg` | United States | `professional_guidance` | ACMG 2020 (Monaghan et al., `10.1038/s41436-019-0731-7`); SMFM / ISPD 2022 | **NOT MODELED** — commercial/Medicaid coverage varies by payer and prior authorization |

## Soft markers
All modules use one list (`KB.minor_markers`, see `docs/test_pathway.md`). A soft marker does not meet a category in any module. A femur or humerus under the 1st centile is a skeletal finding, not a soft marker. Every HPO label a module uses must exist: a missing one stops the run.

## Disabled Unverified Rules
- **AU (`au_msac1793`):** Active MBS claiming rules disabled (application deferred July 2026).
- **UK (`uk_nhs_r21`):** Automated routing to targeted single-gene indications (`R23`/`R24`/`R25`) and local GLH turnaround cutoffs are disabled; sonographic normal-bladder and `>= 2` fluid compartment checks require clinical confirmation.
- **US (`us_smfm_acmg`):** US payer-specific medical necessity / prior authorization and ACMG secondary-findings opt-in/opt-out workflows are disabled.
