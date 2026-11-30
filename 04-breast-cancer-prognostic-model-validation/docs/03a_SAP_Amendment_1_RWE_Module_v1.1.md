# Statistical Analysis Plan Amendment 1 (version 1.1): Real-World Evidence Module

| | |
|---|---|
| **Document ID** | PV-BC-01-SAP-A1 |
| **Amends** | PV-BC-01-SAP v1.0; supersedes PV-BC-01-SAP-A1 v1.0 where stated below |
| **Version / date** | 1.1 / 30 November 2026 |
| **Author** | Piyush Kumar (independent study) |
| **Status** | Final. Committed before the overlap-weighted analysis was run |

## 1. Reason for version 1.1

Version 1.0 (committed before any treatment-effect model) specified stabilised inverse-probability-of-treatment weights (IPTW) with truncation as the primary analysis and required adequate covariate balance (all absolute standardised mean differences below 0.10).

The first run of the programme `07_RWE_Treatment_Effect.R` showed that this criterion was **not met**:

| Diagnostic (primary IPTW, truncated) | Result |
|---|---|
| Largest absolute SMD before weighting | 1.07 (surgery year); chemotherapy 0.93; postmenopausal 0.87 |
| Largest absolute SMD after weighting | 0.80 (chemotherapy) |
| Effective sample size, treated / untreated | 38 of 339 / 1,112 of 1,207 |
| Propensity score | 275 untreated patients below 0.01; 59 treated patients above 0.90 |

Cause: hormonal therapy was close to a deterministic function of chemotherapy (28 of 339 treated patients also had chemotherapy), menopausal status and surgery year. This is a violation of the positivity assumption, not a programming error. The weights of the few treated patients who resemble untreated patients become very large, and truncation at the 99th percentile does not remove enough of them.

**Consequence.** The primary IPTW hazard ratio is reported as pre-specified but is **not interpretable as a treatment effect**, because balance was not achieved.

**Transparency on what had been seen.** The outcome estimates of the run were visible before this amendment was written: IPTW primary 0.54 (95% CI 0.33 to 0.86); crude 0.85 (0.73 to 0.99); multivariable Cox 0.67 (0.55 to 0.81); IPTW untruncated 0.38 (0.15 to 0.99); IPTW with propensity score 0.05 to 0.95, 0.73 (0.56 to 0.94); IPTW without chemotherapy, 0.68 (0.52 to 0.88); IPTW surgery 1985 or later, 0.52 (0.33 to 0.84). The change below is motivated by the balance failure, which does not depend on the outcome, but the choice is not blind to outcomes. This is stated in the report.

## 2. Changes

**2.1 Designated analysis when balance fails.** If the primary analysis does not reach the balance criterion, the **overlap-weighted Cox model (R8)** is the designated analysis for O5. Overlap weights (Li, Morgan, Zaslavsky 2018) give treated patients the weight 1 − PS and untreated patients the weight PS. They put the most weight on patients whose treatment was uncertain (propensity score near 0.5) and balance the means of all covariates in the propensity model exactly, so they remain stable under poor positivity. No other weighting scheme or subset is substituted for R8.

**2.2 Estimand.** The estimand of R8 is the effect of hormonal therapy versus none in the **overlap population** (patients with a realistic chance of either treatment), expressed as a hazard ratio from a weighted Cox model with robust variance. It is not the average effect in all 1,546 patients, and the report must say so.

**2.3 Absolute effect, E-value and benchmark** (SAP-A1 v1.0 sections 4, 5 and 6) are computed for R8 as well as for the primary analysis. The pre-specified concordance reading with GBSG applies to R8.

**2.4 Balance diagnostics for every weighted analysis.** The maximum absolute SMD and the effective sample size are reported for the primary analysis and for R3 to R6 and R8. An analysis is labelled "balance criterion met" only if all absolute SMD are below 0.10.

**2.5 Implementation details not fixed in v1.0.** In R4 (propensity score 0.05 to 0.95), R5 (no chemotherapy) and R6 (surgery 1985 or later) the propensity score is re-estimated in the restricted sample; covariates that are constant in a restricted sample (chemotherapy in R5) are dropped from the propensity model.

## 3. New sensitivity analysis

| ID | Analysis | Purpose |
|---|---|---|
| R8 | Overlap-weighted Cox model, robust variance, Efron ties | Designated analysis if the primary fails balance |

All other analyses (R1 to R7) are unchanged.

## 4. Outputs (additions)

`Table_10_RWE_Treatment_Effect.csv` gains the columns maximum absolute SMD, effective sample sizes and "balance criterion met", and a row for R8. `Table_9_RWE_Balance_SMD.csv` gains the SMD after overlap weighting. `Figure_7_RWE_Balance_Plot.png` shows unweighted, IPTW and overlap-weighted balance. `Figure_8_RWE_Weighted_KM.png` shows overlap-weighted curves.

## 5. Quality control

Python re-programming (SAP-A1 v1.0 section 8) covers the propensity score, the IPTW and the overlap-weighted Cox models.

## 6. Change log

| Version | Date | Change |
|---|---|---|
| 1.0 | 30 November 2026 | First version. Committed before any treatment-effect model |
| 1.1 | 30 November 2026 | Balance criterion failed for the primary IPTW analysis (positivity). Added R8 (overlap weights) as designated analysis, estimand statement, balance reporting for all analyses, implementation details. Committed before R8 was run |
