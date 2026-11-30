# Statistical Analysis Plan

| | |
|---|---|
| **Document ID** | PV-BC-01-SAP |
| **Study** | PV-BC-01 (protocol PV-BC-01-PROT v1.0) |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (self-directed study) |
| **Review** | None (self-directed; no independent reviewer) |
| **Status** | **Final. Committed to version control before any outcome model was run.** Later changes are listed in section 14 |

> **Status of this study.** Self-directed methodological study on public data, written in the structure of a sponsor SAP for practice and demonstration. Not a regulatory submission; no connection to any employer or sponsor.

## 1. Objectives

| ID | Objective |
|---|---|
| O1 | Reproduce a published Cox model for recurrence-free survival (RFS) in node-positive Rotterdam patients. |
| O2 | Validate it externally in GBSG patients (discrimination and calibration). |
| O3 | Assess whether PgR adds prediction beyond the model containing ER. |
| O4 | Describe the hormonal therapy coefficient in each dataset side by side. |

## 2. Analysis populations

| Population | Definition |
|---|---|
| Development set (DEV) | Rotterdam records with `nodes` ≥ 1 (expected n = 1,546) |
| Validation set (VAL) | All GBSG records (expected n = 686) |

If either count differs from expectation, the discrepancy is reported before any outcome result.

## 3. Endpoint derivation

**RFS.** Time from surgery to the first of recurrence or death from any cause.

- DEV: `rfs_time` = `rtime` if `recur` = 1, otherwise `dtime`. `rfs_event` = 1 if `recur` = 1 or `death` = 1.
- VAL: `rfs_time` = `rfstime`; `rfs_event` = `status`.
- **Administrative censoring at 84 months (2,557 days)** in both sets: times above 2,557 days are set to 2,557 and the event indicator to 0.
- Time unit: days for modelling; years in figures (days ÷ 365.25).

## 4. Predictors and coding

| Predictor | Coding in models |
|---|---|
| Age | Fractional polynomial: (age/100)³ and (age/100)³ × log(age/100) |
| Menopausal status | 0 pre, 1 post |
| Tumour size | Categories ≤ 20 mm (reference), 20 to 50 mm, > 50 mm. In VAL, mm values are cut at 20 and 50 |
| Positive nodes | 1 / √nodes |
| ER | ER (fmol/l) ÷ 1,000 |
| Hormonal therapy | 0 no, 1 yes |
| PgR (O3 only) | log₂(PgR + 1) |
| Grade | **Not used in any model**; described only (levels not comparable across sets) |

Functional forms are taken from the published model, not chosen from these data.

## 5. Models

| Model | Predictors |
|---|---|
| M0 (primary) | Age (FP), menopausal status, size, 1/√nodes, ER/1,000, hormonal therapy |
| M1 (clinical) | M0 without ER |
| M2 (PgR extension) | M0 plus log₂(PgR + 1) |

All models: Cox proportional hazards, Breslow ties, fitted with `survival::coxph`.

## 6. Analyses

### 6.1 Description (Table 1)
Counts and percentages, or mean (SD) and median (IQR), by dataset. Events, median follow-up by reverse Kaplan-Meier, and Kaplan-Meier RFS at 5 years in each set.

### 6.2 Development and reproduction (O1)
Fit M0 in DEV. Compare coefficients with the published values (Royston and Altman 2013):

| Term | Published coefficient |
|---|---|
| Age FP term 1 | 1.07 |
| Age FP term 2 | 9.13 |
| Menopausal status | 0.46 |
| Size 20 to 50 vs ≤ 20 | 0.23 |
| Size > 50 vs 20 to 50 | 0.31 (equals 0.54 for > 50 vs ≤ 20, the coding used here) |
| 1/√nodes | −1.74 |
| ER/1,000 | −0.34 |
| Hormonal therapy | −0.35 |

**Reproduction criterion:** each coefficient agrees with the published value to within 0.01 after rounding to two decimals. Disagreements are reported and not adjusted.

Internal validation: bootstrap optimism correction of Harrell's C for M0 (B = 200, seed 20261130).

### 6.3 External validation (O2)
The prognostic index PI = Xβ from DEV M0 is computed for VAL patients, centred at the DEV mean PI. No coefficients are re-estimated in VAL for this analysis.

| Measure | Method |
|---|---|
| Calibration slope | Coefficient of PI in a Cox model for VAL RFS, with 95% CI. Target 1 |
| Harrell's C | `survival::concordance`, with 95% CI |
| D and R²_D | Royston and Sauerbrei (2004): Cox coefficient on Blom-rank-scored PI, scaled by √(8/π); R²_D = (D²/κ²) / (σ² + D²/κ²) with κ² = 8/π and σ² = π²/6. 95% CI by bootstrap (B = 1,000) |
| Risk groups | Four groups from DEV PI quantiles at 0.16, 0.50 and 0.84, applied to VAL. Kaplan-Meier curves, log-rank test, hazard ratios against the lowest group |
| Calibration at 5 years | Predicted RFS from the DEV baseline survival at 1,826 days (5 years) versus Kaplan-Meier RFS by risk group, and overall |
| Proportional hazards | `cox.zph` for M0 in DEV; for PI in VAL |

### 6.4 PgR increment (O3)
In DEV: likelihood-ratio test of M2 versus M0, and of M0 versus M1 (value of ER). In VAL: difference in Harrell's C between M2 and M0 (and M0 and M1) using the DEV-fitted indices, with 95% CI by paired bootstrap (B = 1,000). No significance threshold is used for model choice; the effect size is reported.

### 6.5 Hormonal therapy (O4)
Adjusted hazard ratio for hormonal therapy (M0 covariates, re-estimated in each set) with 95% CI. Presented side by side without a formal test. Interpretation is limited as stated in section 11.

## 7. Missing data

None expected (PV-BC-01-FEAS). Receptor values of zero are retained as measured. If missing values are found, they are reported and complete cases are analysed.

## 8. Sensitivity analyses

| ID | Change | Purpose |
|---|---|---|
| S1 | No administrative censoring at 84 months | Effect of the follow-up cut |
| S2 | Administrative censoring at 5 years (1,826 days) | Match the calibration horizon |
| S3 | DEV: patients who died after their recurrence censoring time are censored at that time | Unrecorded recurrence |
| S4 | log(nodes) replaces 1/√nodes | Functional form |

For each: coefficients (DEV), calibration slope and Harrell's C (VAL).

## 9. Outputs

| ID | Content |
|---|---|
| Table 1 | Baseline characteristics by dataset |
| Table 2 | M0 coefficients versus published values |
| Table 3 | External validation measures |
| Table 4 | Risk groups: n, events, observed and predicted 5-year RFS |
| Table 5 | Model comparison M1, M0, M2 (DEV LR tests; VAL C and ΔC) |
| Table 6 | Hormonal therapy hazard ratio by dataset |
| Table 7 | Sensitivity analyses |
| Figure 1 | Cohort flow |
| Figure 2 | Kaplan-Meier RFS in VAL by risk group |
| Figure 3 | Calibration at 5 years |
| Figure 4 | Forest plot of M0 hazard ratios (DEV and VAL refit) |
| Figure 5 | Distribution of PI in DEV and VAL |

## 10. Software and reproducibility

R (version recorded in the session information file) with `survival`. Seed 20261130. One script per step in `scripts/`. Session information stored in `outputs/QC_Session_Info.txt`. All outputs are produced by running the scripts in order.

## 11. Interpretation rules (fixed in advance)

- Calibration slope below 1 means the DEV model is overfitted or the case mix differs; above 1 means under-fitted.
- Differences in observed and predicted 5-year RFS are read together with the case-mix differences in PV-BC-01-FEAS section 4.
- The hormonal therapy coefficient is an association and not a treatment effect.
- No claim of clinical utility is made. The study shows method and validation behaviour only.

## 12. Quality control

Key results (DEV coefficients, VAL Harrell's C, calibration slope) are re-computed with independent code in Python (`lifelines`) and compared. Agreement tolerance: coefficients to 0.005, C to 0.005.

## 13. Reporting

TRIPOD (2015) checklist, mapped to report sections in `docs/06_TRIPOD_and_Traceability.md`.

## 14. Change log

| Version | Date | Change |
|---|---|---|
| 1.0 | 30 November 2026 | First version. Committed before outcome analysis |
| 1.0 (editorial) | 30 November 2026 | Script, output and figure file names updated after the files were renamed. No analytical content changed |

## 15. References

1. Royston P, Altman DG. BMC Med Res Methodol. 2013;13:33.
2. Royston P, Sauerbrei W. Stat Med. 2004;23:723-748.
3. Collins GS, et al. TRIPOD statement. BMJ. 2015;350:g7594.
