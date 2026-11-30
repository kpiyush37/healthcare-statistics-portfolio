# Statistical Analysis Plan Amendment 1: Real-World Evidence Module

| | |
|---|---|
| **Document ID** | PV-BC-01-SAP-A1 |
| **Amends** | PV-BC-01-SAP v1.0 (adds objective O5 and sections 4 to 6) |
| **Protocol** | PV-BC-01-PROT-A1 v1.0 |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (independent study) |
| **Status** | Superseded in part by v1.1 (balance failure of the primary analysis). Kept unchanged below as committed before any treatment-effect model was run |

## 1. Analysis populations

| Population | Definition | n |
|---|---|---|
| RWE analysis set | DEVFL = Y (Rotterdam, 1 or more positive nodes) | 1,546 |
| Benchmark set | VALFL = Y (GBSG) | 686 |

No missing data in the covariates (feasibility assessment).

## 2. Endpoint

RFS from ADTTE (AVAL in days, CNSR 0 = event), 84-month administrative censoring, as in SAP v1.0.

## 3. Covariates and their form

Pre-specified from clinical reasoning; not selected from outcome data.

| Covariate | Form in propensity and outcome models |
|---|---|
| Age | (age − 55) / 10, and its square |
| Menopausal status | Postmenopausal versus not |
| Tumour size | Categories ≤ 20, 20 to 50, > 50 mm |
| Positive nodes | log(nodes) |
| Grade | 2 versus 3 (no grade 1 in Rotterdam) |
| ER, PgR | log2(value + 1) each |
| Chemotherapy | Yes versus no |
| Surgery year | (year − 1988) / 5, and its square |

Polynomial terms (not splines) are used so that the quality-control programme in Python can reproduce the models exactly.

## 4. Primary analysis

1. **Propensity score.** Logistic regression of HORMFL on all covariates in section 3.
2. **Weights.** Stabilised inverse-probability-of-treatment weights for the average treatment effect: treated patients receive P(treated) / PS; untreated patients receive P(untreated) / (1 − PS). Weights are truncated at the 1st and 99th percentiles (primary).
3. **Balance.** Standardised mean differences (SMD) for every covariate before and after weighting. Balance is judged adequate if all absolute SMD after weighting are below 0.10. Effective sample size of the weighted groups is reported.
4. **Effect estimate.** Cox model of RFS on HORMFL with the weights and robust (sandwich) variance, Efron ties. Reported as a hazard ratio with a 95% confidence interval.
5. **Absolute effect.** Weighted Kaplan-Meier RFS at 5 years (1,826 days) in each group and their difference. The confidence interval is a bootstrap percentile interval (B = 1,000, seed 20261130), re-estimating the propensity score and the weights in every resample.

## 5. Secondary and sensitivity analyses

| ID | Analysis | Purpose |
|---|---|---|
| R1 | Crude Cox model (no adjustment) | Size of confounding |
| R2 | Multivariable Cox model with the covariates of section 3 | Alternative adjustment method |
| R3 | IPTW without truncation | Influence of extreme weights |
| R4 | IPTW after excluding patients with propensity score below 0.05 or above 0.95 | Positivity |
| R5 | IPTW in patients without chemotherapy | Hormonal therapy versus no systemic therapy |
| R6 | IPTW in patients operated on in 1985 or later | Calendar-time confounding and positivity |
| R7 | E-value for the primary hazard ratio and its confidence limit closest to 1 | Unmeasured confounding |

**E-value.** Because RFS is a common outcome (more than 15%), the hazard ratio is converted to an approximate risk ratio, RR = (1 − 0.5^√HR) / (1 − 0.5^√(1/HR)). For RR < 1 the ratio is inverted (RR* = 1/RR). E-value = RR* + √(RR* × (RR* − 1)). The E-value of the confidence limit closest to 1 is 1 if the interval includes 1.

## 6. Benchmark comparison with GBSG

Cox model of RFS on HORMFL in GBSG, adjusted for the covariates available in both datasets: age (same form), menopausal status, tumour size category, log(nodes), ER and PgR (log2 form). Surgery year, chemotherapy and grade are not used (not comparable or not recorded). Shown next to the primary Rotterdam estimate, with the ratio of the two hazard ratios and its 95% confidence interval (log scale, independent samples).

**Pre-specified reading.** The two estimates are called *concordant* if both point in the same direction and the Rotterdam IPTW hazard ratio lies inside the 95% confidence interval of the GBSG hazard ratio. Concordance is a consistency check, not validation of the observational estimate, because of the limitations in protocol amendment section 5.

## 7. Outputs

| ID | Content | File |
|---|---|---|
| Table 9 | Baseline characteristics by hormonal therapy with SMD before and after weighting | `Table_9_RWE_Balance_SMD.csv` |
| Table 10 | Treatment effect estimates (primary and R1 to R6) | `Table_10_RWE_Treatment_Effect.csv` |
| Table 11 | E-values and GBSG benchmark | `Table_11_RWE_EValue_and_Benchmark.csv` |
| Figure 6 | Propensity score distribution by treatment | `Figure_6_RWE_Propensity_Score_Overlap.png` |
| Figure 7 | Covariate balance (SMD) before and after weighting | `Figure_7_RWE_Balance_Plot.png` |
| Figure 8 | Weighted Kaplan-Meier curves by treatment | `Figure_8_RWE_Weighted_KM.png` |

## 8. Quality control

Propensity score, weights and the primary weighted Cox model are re-programmed in Python (`statsmodels` logistic regression, `lifelines` Cox model with weights and robust variance). Tolerance 0.005 on coefficients and 0.1 percentage points on weighted survival.

## 9. Change log

| Version | Date | Change |
|---|---|---|
| 1.0 | 30 November 2026 | First version of amendment. Committed before analysis. Adds O5 to SAP v1.0 |
