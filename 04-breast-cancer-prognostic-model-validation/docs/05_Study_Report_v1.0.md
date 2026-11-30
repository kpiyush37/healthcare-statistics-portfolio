# Study Report

| | |
|---|---|
| **Document ID** | PV-BC-01-REPORT |
| **Title** | External validation of a prognostic model for recurrence-free survival in node-positive primary breast cancer, and incremental value of the progesterone receptor |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (self-directed study) |
| **Based on** | Protocol PV-BC-01-PROT v1.0, SAP PV-BC-01-SAP v1.0, data specification PV-BC-01-ADSPEC v1.0 |
| **Reporting guideline** | TRIPOD (2015); item mapping in `06_TRIPOD_Traceability_and_QC.md` |

> **Status of this study.** Self-directed methodological study on public data, reported in the structure of a clinical study report for practice and demonstration. Not a regulatory submission; no connection to any employer or sponsor. The patients were treated between the late 1970s and early 1990s, so no clinical recommendation follows from it.

## 1. Summary

A Cox model for recurrence-free survival (RFS) was rebuilt in 1,546 node-positive patients from the Rotterdam tumour bank (965 events) and validated in 686 patients from the GBSG trial (299 events). All eight model coefficients matched the published values to two decimals. In the validation cohort the model showed good calibration (slope 0.97, 95% CI 0.76 to 1.19) and moderate discrimination (Harrell's C 0.658, 95% CI 0.627 to 0.689; D 0.84; R²_D 0.145). It separated four risk groups clearly (hazard ratio 6.2 for highest versus lowest, 95% CI 3.9 to 10.0). Adding PgR raised validation C by 0.016 (bootstrap 95% CI 0.011 to 0.022). The proportional hazards assumption did not hold for the number of nodes and for ER in the development data.

## 2. Objectives

1. Reproduce a published Cox model for RFS in node-positive Rotterdam patients.
2. Validate it externally in the GBSG data.
3. Assess whether PgR adds prediction beyond ER.
4. Describe the hormonal therapy coefficient in both datasets.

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

## 5. Discussion

The model rebuilt in a registry-type cohort held up in an independent trial population: the calibration slope was close to 1 and the four risk groups were well separated. Moderate discrimination (C about 0.66) is typical of models built from routine clinical variables alone. The drop from 0.670 (development, corrected) to 0.658 (validation) is small and the intervals overlap.

The PgR result needs care. The change in C in the validation data is small in absolute terms (0.016) and its confidence interval reflects only resampling of the validation patients, with the development coefficients held fixed. It is an estimate of added discrimination, not evidence of clinical value. The ER term added almost nothing in validation despite a significant likelihood-ratio test in development.

The shared hormonal therapy hazard ratio (about 0.7 in both datasets) points the same way in a registry-type and a trial setting. The development estimate is an association because treatment was not randomised there; the dataset documentation does not describe the trial design, so the comparison was kept descriptive.

## 6. Limitations

- **Case mix.** The validation cohort had lower grade and smaller tumours, which affects discrimination and calibration.
- **Proportional hazards.** The effect of nodes and ER changes over time in the development data. A model with time-varying effects could fit better.
- **Endpoint.** Recurrence may be missed for patients with later recorded deaths. Sensitivity analysis S3 showed little effect.
- **Old treatments.** Patients were treated between the late 1970s and early 1990s; results say nothing about modern therapy.
- **Secondary data.** The files are public copies. Original records could not be checked.
- **Published validation numbers.** The reference paper's validation statistics (for example its C and D values) could not be retrieved in this session, so the comparison with the paper is limited to the model coefficients.
- **Single validation.** One external dataset gives one estimate of performance; more datasets would be needed to judge transportability.

## 7. Conclusions

The published model was reproduced exactly at the coefficient level and showed good calibration and moderate discrimination in an independent cohort. PgR added a small amount of discrimination. The study demonstrates a full prognostic-model workflow on public data: feasibility, protocol, pre-specified SAP, analysis datasets, validation, quality control and reporting.

## 8. Deviations from the SAP

See the deviation log in `06_TRIPOD_Traceability_and_QC.md`. No analysis method was changed after the results were seen.

## 9. References

1. Royston P, Altman DG. BMC Med Res Methodol. 2013;13:33. doi:10.1186/1471-2288-13-33.
2. Royston P, Sauerbrei W. Stat Med. 2004;23:723-748.
3. Collins GS, Reitsma JB, Altman DG, Moons KGM. BMJ. 2015;350:g7594.
4. Therneau T. Recreating a Royston and Altman paper (vignette, `survival` package).
