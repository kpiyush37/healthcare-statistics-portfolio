# Study Report

| | |
|---|---|
| **Document ID** | PV-BC-01-REPORT |
| **Title** | External validation of a prognostic model for recurrence-free survival in node-positive primary breast cancer, and incremental value of the progesterone receptor |
| **Version / date** | 1.1 / 30 November 2026 (v1.0 covered objectives 1 to 4; v1.1 adds the real-world evidence module, objective 5) |
| **Author** | Piyush Kumar (self-directed study) |
| **Based on** | Protocol PV-BC-01-PROT v1.0 and Amendment 1 (PROT-A1 v1.0), SAP PV-BC-01-SAP v1.0 and Amendment 1 (SAP-A1 v1.1), data specification PV-BC-01-ADSPEC v1.0 |
| **Reporting guideline** | TRIPOD (2015); item mapping in `06_TRIPOD_Traceability_and_QC.md` |

> **Status of this study.** Independent methodological study on public data, reported in the structure of a clinical study report. Not a regulatory submission; no connection to any employer or sponsor. The patients were treated between the late 1970s and early 1990s, so no clinical recommendation follows from it.

## 1. Summary

A Cox model for recurrence-free survival (RFS) was rebuilt in 1,546 node-positive patients from the Rotterdam tumour bank (965 events) and validated in 686 patients from the GBSG trial (299 events). All eight model coefficients matched the published values to two decimals. In the validation cohort the model showed good calibration (slope 0.97, 95% CI 0.76 to 1.19) and moderate discrimination (Harrell's C 0.658, 95% CI 0.627 to 0.689; D 0.84; R²_D 0.145). It separated four risk groups clearly (hazard ratio 6.2 for highest versus lowest, 95% CI 3.9 to 10.0). Adding PgR raised validation C by 0.016 (bootstrap 95% CI 0.011 to 0.022). The proportional hazards assumption did not hold for the number of nodes and for ER in the development data.

The real-world evidence module asked whether hormonal therapy, as given in routine care in the Rotterdam cohort, was associated with longer RFS. The pre-specified propensity-score analysis could not balance the groups (hormonal therapy was almost determined by chemotherapy, menopausal status and surgery year), so its result was not interpreted. The designated fallback, overlap weighting, balanced all covariates and gave a hazard ratio of 0.68 (95% CI 0.56 to 0.84); weighted 5-year RFS was 50.0% with and 36.7% without hormonal therapy (difference 13.3 percentage points, 95% CI 6.1 to 20.0). The estimate is in the overlap population only and is sensitive to moderate unmeasured confounding (E-value 1.92).

## 2. Objectives

1. Reproduce a published Cox model for RFS in node-positive Rotterdam patients.
2. Validate it externally in the GBSG data.
3. Assess whether PgR adds prediction beyond ER.
4. Describe the hormonal therapy coefficient in both datasets.
5. (Amendment 1) Estimate the effect of hormonal therapy on RFS in routine-care Rotterdam patients with adjustment for measured confounding, assess sensitivity to unmeasured confounding, and compare with GBSG.

## 3. Methods (summary)

Details are in the SAP. RFS was the time from surgery to recurrence or death, censored at 84 months. The model (M0) used age (fractional polynomial), menopausal status, tumour size (three categories), 1/√nodes, ER/1,000 and hormonal therapy, fitted with Breslow ties. Its prognostic index was applied unchanged to the validation data. Performance was measured by calibration slope, Harrell's C, D and R²_D, four risk groups and observed against predicted 5-year RFS. Software: R 4.3.3, `survival` 3.5-8, seed 20261130. Key results were re-computed in Python as quality control.

## 4. Results

### 4.1 Cohorts

| Characteristic | Development (Rotterdam, node-positive) | Validation (GBSG) |
|---|---|---|
| Patients, n | 1,546 | 686 |
| RFS events (84-month cut), n (%) | 965 (62.4%) | 299 (43.6%) |
| Median follow-up, years (reverse KM) | 7.0 | 4.5 |
| KM RFS at 5 years, % (95% CI) | 44.0 (41.6 to 46.6) | 49.2 (44.9 to 53.9) |
| Age, mean (SD) | 56.0 (13.0) | 53.1 (10.1) |
| Postmenopausal, n (%) | 918 (59.4%) | 396 (57.7%) |
| Tumour size >50 mm, n (%) | 262 (16.9%) | 53 (7.7%) |
| Positive nodes, median (IQR) | 4 (2 to 7) | 3 (1 to 7) |
| Grade 3, n (%) | 1,177 (76.1%) | 161 (23.5%) |
| Hormonal therapy, n (%) | 339 (21.9%) | 246 (35.9%) |

Full table: `outputs/Table_1_Baseline_Characteristics.csv`. Cohort flow: `figures/Figure_1_Cohort_Flow.png`. The validation patients had less advanced disease (lower grade, smaller tumours) and shorter follow-up, as expected from the feasibility assessment.

### 4.2 Reproduction of the development model (objective 1)

| Term | Estimate (SE) | Published | Reproduced |
|---|---|---|---|
| Age FP1 | 1.074 (0.398) | 1.07 | Yes |
| Age FP2 | 9.133 (2.644) | 9.13 | Yes |
| Postmenopausal | 0.463 (0.123) | 0.46 | Yes |
| Size 20 to 50 vs ≤ 20 mm | 0.234 (0.079) | 0.23 | Yes |
| Size > 50 vs ≤ 20 mm | 0.541 (0.100) | 0.54 | Yes |
| 1/√nodes | −1.737 (0.145) | −1.74 | Yes |
| ER/1,000 | −0.338 (0.134) | −0.34 | Yes |
| Hormonal therapy | −0.346 (0.084) | −0.35 | Yes |

The published coefficients come from the reference paper as reproduced in the `survival` package vignette. Internal validation by bootstrap gave an apparent C of 0.673, optimism 0.003 and a corrected C of 0.670.

### 4.3 External validation (objective 2)

| Measure | Estimate | 95% CI |
|---|---|---|
| Calibration slope (target 1) | 0.972 | 0.755 to 1.189 |
| Harrell's C | 0.658 | 0.627 to 0.689 |
| D | 0.842 | 0.654 to 1.062 |
| R²_D | 0.145 | 0.093 to 0.212 |

| Risk group | n | Events | Observed 5-year RFS, % (95% CI) | Predicted 5-year RFS, % | Hazard ratio vs lowest (95% CI) |
|---|---|---|---|---|---|
| 1 (lowest) | 124 | 28 | 67.9 (58.1 to 79.4) | 73.1 | 1 |
| 2 | 277 | 103 | 58.6 (52.1 to 65.8) | 54.2 | 1.64 (1.08 to 2.48) |
| 3 | 224 | 122 | 37.9 (30.8 to 46.6) | 32.4 | 3.34 (2.21 to 5.04) |
| 4 (highest) | 61 | 46 | 9.8 (3.6 to 26.7) | 15.9 | 6.24 (3.88 to 10.02) |
| All | 686 | 299 | 49.2 (44.9 to 53.9) | 47.1 | |

Log-rank test across the four groups: χ² = 98.92, 3 df, p < 0.0001. Figures: `Figure_2_KM_Risk_Groups_Validation.png`, `Figure_3_Calibration_5y.png`, `Figure_5_Prognostic_Index_Distribution.png`.

In every risk group the predicted 5-year RFS lay inside the 95% confidence interval of the observed value. The two middle groups did slightly better than predicted (58.6% against 54.2%, and 37.9% against 32.4%); the lowest and highest groups did slightly worse (67.9% against 73.1%, and 9.8% against 15.9%). Overall, observed 5-year RFS was 49.2% against 47.1% predicted. Discrimination was lower than in the development data (0.658 against 0.670).

### 4.4 PgR increment (objective 3)

| Comparison | Development LR test | Validation C without → with | Change in C (bootstrap 95% CI) |
|---|---|---|---|
| ER added to clinical model | χ² 7.03, 1 df, p = 0.008 | 0.657 → 0.658 | 0.0014 (−0.0018 to 0.0046) |
| PgR added to M0 | χ² 8.47, 1 df, p = 0.004 | 0.658 → 0.674 | 0.0164 (0.0109 to 0.0219) |

The PgR term was small per doubling of the receptor value (coefficient −0.032 per log₂ unit, SE 0.011), but it improved discrimination in the validation data more than ER did.

### 4.5 Hormonal therapy (objective 4)

| Dataset | Hazard ratio (95% CI) |
|---|---|
| Development (Rotterdam) | 0.71 (0.60 to 0.83) |
| Validation (GBSG, refitted) | 0.67 (0.52 to 0.86) |

### 4.6 Sensitivity analyses

| Analysis | VAL calibration slope (95% CI) | VAL Harrell's C (95% CI) |
|---|---|---|
| Primary | 0.972 (0.755 to 1.189) | 0.658 (0.627 to 0.689) |
| S1: no 84-month cut | 1.042 (0.810 to 1.274) | 0.657 (0.626 to 0.688) |
| S2: censoring at 5 years | 0.899 (0.692 to 1.106) | 0.659 (0.628 to 0.690) |
| S3: late deaths censored (development) | 0.957 (0.743 to 1.171) | 0.658 (0.627 to 0.689) |
| S4: log(nodes) | 1.022 (0.815 to 1.230) | 0.668 (0.637 to 0.698) |

Conclusions did not change under S1 to S3. Under S4 the validation C was 0.010 higher. That analysis is a sensitivity check and was not used to change the model.

### 4.7 Model assumptions

The proportional hazards test failed in the development data for the number of nodes (χ² 14.5, p < 0.001) and ER (χ² 24.4, p < 0.001); the global test gave χ² 61.3 on 8 df (p < 0.001). For the prognostic index in the validation data the test gave p = 0.047. The SAP specified no remedy for a violation, so none was applied.

### 4.8 Real-world evidence module: hormonal therapy in routine care (objective 5)

**Design.** The analysis emulates a target trial of hormonal therapy versus none in the 1,546 node-positive Rotterdam patients (specification in PROT-A1). Treatment was chosen by clinicians, not assigned. Covariates were age, menopausal status, tumour size, nodes, grade, ER, PgR, chemotherapy and surgery year.

**Baseline differences.** Treated patients (n = 339, 21.9%) were older, more often postmenopausal (88% versus 51%), operated on later (mean year later by about 3 years), and rarely received chemotherapy (8% versus 46%). Before weighting the largest standardised mean differences were 1.07 (surgery year), 0.93 (chemotherapy) and 0.87 (postmenopausal); Figure 7, `Table_9_RWE_Balance_SMD.csv`.

**Pre-specified primary analysis failed the balance criterion.** After inverse-probability-of-treatment weighting (truncated), the largest standardised difference was still 0.80 and the effective sample size of the treated group was 38 of 339. 275 untreated patients had a propensity score below 0.01 and 59 treated patients above 0.90 (Figure 6). This is a positivity violation: for many patients the other treatment was hardly ever given. The primary hazard ratio (0.54, 95% CI 0.33 to 0.86) is therefore reported but not interpreted as a treatment effect.

**Designated analysis (SAP-A1 v1.1): overlap weighting.** Overlap weights balanced every covariate (largest absolute standardised difference 0.00; effective sample sizes 217 treated and 531 untreated).

| Analysis | Hazard ratio (95% CI) | Largest absolute SMD | Balance criterion met |
|---|---|---|---|
| **R8 Overlap-weighted Cox (designated)** | **0.68 (0.56 to 0.84)** | 0.00 | Yes |
| Primary: IPTW, truncated | 0.54 (0.33 to 0.86) | 0.80 | No |
| R1 Crude Cox | 0.85 (0.73 to 0.99) | not applicable | not applicable |
| R2 Multivariable Cox | 0.67 (0.55 to 0.81) | not applicable | not applicable |
| R3 IPTW, no truncation | 0.38 (0.15 to 0.99) | 1.27 | No |
| R4 IPTW, propensity score 0.05 to 0.95 | 0.73 (0.56 to 0.94) | 0.18 | No |
| R5 IPTW, no chemotherapy | 0.68 (0.52 to 0.88) | 0.25 | No |
| R6 IPTW, surgery 1985 or later | 0.52 (0.33 to 0.84) | 0.70 | No |

Full table with sample sizes and p-values: `Table_10_RWE_Treatment_Effect.csv`. The weighted analyses other than R8 did not reach balance, so their estimates are shown for completeness and not used for conclusions. Confounding mattered: the crude hazard ratio (0.85) is much closer to 1 than the adjusted ones (about 0.67 to 0.68), because treated patients were older and had other features linked to a worse outlook.

**Absolute effect (overlap-weighted, bootstrap 95% CI, B = 1,000).** 5-year RFS was 50.0% (43.9 to 56.1) with hormonal therapy and 36.7% (32.7 to 41.2) without; the difference was 13.3 percentage points (6.1 to 20.0). Unadjusted, the difference was 6.2 percentage points (`Table_10b_RWE_5y_RFS.csv`; Figure 8).

**Unmeasured confounding.** E-value for the hazard ratio 0.68: 1.92; for the confidence limit closest to 1: 1.52. A confounder associated with both hormonal therapy and recurrence-free survival by a risk ratio of about 1.9 each could explain the point estimate entirely; one of about 1.5 could move the interval to include no effect.

**Comparison with GBSG.** The GBSG hormonal therapy hazard ratio, adjusted for the covariates available in both datasets, was 0.67 (0.52 to 0.86). The ratio of the two hazard ratios was 1.02 (0.74 to 1.41). By the pre-specified rule the two estimates are concordant (same direction; the Rotterdam estimate lies inside the GBSG interval). GBSG is only a context comparison: its trial randomised 473 patients (per the 1994 trial report) while the public file holds 686, so part of the file is non-randomised and cannot be identified, and all GBSG patients received chemotherapy.



The model rebuilt in a registry-type cohort held up in an independent trial population: the calibration slope was close to 1 and the four risk groups were well separated. Moderate discrimination (C about 0.66) is typical of models built from routine clinical variables alone. The drop from 0.670 (development, corrected) to 0.658 (validation) is small and the intervals overlap.

The PgR result needs care. The change in C in the validation data is small in absolute terms (0.016) and its confidence interval reflects only resampling of the validation patients, with the development coefficients held fixed. It is an estimate of added discrimination, not evidence of clinical value. The ER term added almost nothing in validation despite a significant likelihood-ratio test in development.

The real-world evidence module shows what routine-care data can and cannot support. Treatment allocation in Rotterdam followed the clinical setting closely: hormonal therapy was almost never combined with chemotherapy, was concentrated in older postmenopausal patients, and became common only from about 1990. The pre-specified weighting could not create comparable groups under these conditions, and the report states this instead of presenting the primary estimate. Overlap weighting answers a narrower question (the effect in patients for whom either treatment was plausible) and does balance the covariates. Its hazard ratio of 0.68 agrees in direction and size with the adjusted GBSG estimate (0.67), but that agreement is a consistency check only: the GBSG file mixes randomised and non-randomised patients, and every GBSG patient received chemotherapy. The choice of overlap weighting was made after the balance failure and after the outcome estimates of the first run were visible; this is documented in SAP-A1 v1.1. The E-value of 1.92 means that a moderately strong unmeasured confounder could explain the result.

## 6. Limitations

- **Case mix.** The validation cohort had lower grade and smaller tumours, which affects discrimination and calibration.
- **Proportional hazards.** The effect of nodes and ER changes over time in the development data. A model with time-varying effects could fit better.
- **Endpoint.** Recurrence may be missed for patients with later recorded deaths. Sensitivity analysis S3 showed little effect.
- **Old treatments.** Patients were treated between the late 1970s and early 1990s; results say nothing about modern therapy.
- **Secondary data.** The files are public copies. Original records could not be checked.
- **Published validation numbers.** The reference paper's validation statistics (for example its C and D values) could not be retrieved in this session, so the comparison with the paper is limited to the model coefficients.
- **Single validation.** One external dataset gives one estimate of performance; more datasets would be needed to judge transportability.
- **Positivity (RWE module).** Hormonal therapy was close to deterministic given chemotherapy, menopausal status and surgery year. Only the overlap population is informative, and the primary IPTW analysis could not be interpreted.
- **Unmeasured confounding and time zero (RWE module).** Comorbidity, performance status and treatment start dates are not recorded; if treatment started after a delay, immortal time would favour treated patients. Hormonal therapy is a binary indicator without agent, dose or duration.
- **Choice of designated analysis.** Overlap weighting was chosen after the primary analysis failed its balance criterion and after the outcome estimates were seen (SAP-A1 v1.1).
- **Benchmark.** The GBSG file contains randomised and non-randomised patients that cannot be separated, and all received chemotherapy.

## 7. Conclusions

The published model was reproduced exactly at the coefficient level and showed good calibration and moderate discrimination in an independent cohort. PgR added a small amount of discrimination. In the routine-care cohort, hormonal therapy was associated with longer RFS after adjustment (overlap-weighted hazard ratio 0.68; 5-year RFS difference 13.3 percentage points), in line with the GBSG estimate, but the pre-specified weighting failed on positivity and unmeasured confounding cannot be excluded. The study demonstrates a full prognostic-model workflow on public data: feasibility, protocol, pre-specified SAP, analysis datasets, validation, quality control and reporting.

## 8. Deviations from the SAP

See the deviation log in `06_TRIPOD_Traceability_and_QC.md`. For objectives 1 to 4 no analysis method was changed after the results were seen. For objective 5 the designated analysis was changed from IPTW to overlap weighting after the balance criterion failed (SAP-A1 v1.1), as described in section 4.8; the original IPTW result is shown in full.

## 9. References

1. Royston P, Altman DG. BMC Med Res Methodol. 2013;13:33. doi:10.1186/1471-2288-13-33.
2. Royston P, Sauerbrei W. Stat Med. 2004;23:723-748.
3. Collins GS, Reitsma JB, Altman DG, Moons KGM. BMJ. 2015;350:g7594.
4. Therneau T. Recreating a Royston and Altman paper (vignette, `survival` package).
5. Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. Am J Epidemiol. 2016;183:758-764.
6. Li F, Morgan KL, Zaslavsky AM. Balancing covariates via propensity score weighting. J Am Stat Assoc. 2018;113:390-400.
7. VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. Ann Intern Med. 2017;167:268-274.
8. Schumacher M, et al. Randomized 2 x 2 trial evaluating hormonal treatment and the duration of chemotherapy in node-positive breast cancer patients. J Clin Oncol. 1994;12:2086-2093.
