# Prospective Multicentre Shadow-Mode Evaluation Protocol (Requirement 23)

- **Protocol Version:** `shadow-protocol-v1.0` (2026-12-26)
- **Software Harness:** `src/fgt/shadow.py` (DEFAULT OFF; requires `FGT_SHADOW_ENABLED=1` + explicit `GovernanceConfig`)
- **Status:** Protocol and local software harness ready; **prospective patient enrollment is BLOCKED pending HREC/IRB ethics approval and participating site governance sign-off.** No participants have been enrolled and no clinical care has been altered.

---

## 1. Study Design & Independence from Clinical Care
- **Design:** Prospective, consecutive-enrollment, observational shadow-mode evaluation across participating fetal medicine / clinical genetics centres.
- **Zero Impact on Patient Care:** All Stage 1 triage outputs and Stage 2 research ranking / PP4 outputs are logged silently *after* (or strictly blinded from) routine clinical decisions and variant classification. Clinicians and accredited clinical scientists do NOT view tool outputs before recording their independent assessment.
- **Consecutive Recruitment:** All consecutive pregnancies referred for prenatal chromosomal microarray / exome / genome sequencing for fetal structural anomalies during the study window are eligible (preventing spectrum/selection bias).

## 2. Governance, Privacy & Re-Identification Controls
- **Not "Zero-PHI" by Assumption:** Even without names, DOBs, or MRNs, **rare prenatal HPO combinations + gestational age + candidate gene** are potentially re-identifying. Records are treated as governed coded research data.
- **Data Minimization:** `ShadowAuditStore` stores only pseudonymous `study_id` (rejecting emails, DOB patterns, and spaces), coarsened GA buckets (`<14w`, `14-19w`, `20-24w`, `>24w`), organ group, HPO count, model/KB/calibration SHA-256 versions, tool decision level (`clear`/`close`/`rule`/`insufficient`), blinded clinician verdict, adjudicated verdict, and follow-up outcome.
- **Access & Retention:** Local site-controlled storage (`ethics_approval_id`, `site_id`, `consent_model`, `retention_days` mandatory); record-level exports are blocked in code unless `governance_review_approved=True`.
- **Small-Cell Suppression:** All aggregate exports (`export_aggregate()`) suppress cell counts `< 5` (`min_cell_size >= 5`).

## 3. Frozen Analysis Protocol & Primary Endpoints
1. **Stage 1 Primary Endpoint (`decision.py` calibration):** Test whether `"close"` calls correlate with higher clinician/adjudication disagreement than `"clear"` calls (`close_call_disagreement_audit()`, 2×2 Yates chi-square + Wilson 95% CIs).
2. **Stage 2 Primary Endpoints:**
   - Confirmed variant-level false-positive PP4 rate and incorrect VUS→LP/P upgrade rate among **real VCF-filtered candidate VUSs** adjudicated by blinded clinical scientists.
   - Calibration slope, exclusive-interval LRs (with fetus-clustered 95% CIs), sensitivity at matched alert burden, and missed diagnoses.
3. **Sample-Size Justification (Illustrative Planning):**
   - To estimate a 5% false-alert rate on unsolved fetuses with ±3% half-width 95% CI requires `n >= 203` consecutive unsolved pregnancies (total `N ~ 300–350` consecutive prenatal exomes assuming ~30% diagnostic yield).
   - To detect a ≥20% absolute increase in disagreement between `close` (e.g., 35%) and `clear` (e.g., 15%) Stage 1 calls at 80% power (`alpha = 0.05`, two-sided) requires `~75` cases per stratum (`~150–250` consecutive referrals).
