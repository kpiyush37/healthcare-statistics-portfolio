# Study Protocol

| | |
|---|---|
| **Document ID** | PV-BC-01-PROT |
| **Title** | External validation of a prognostic model for recurrence-free survival in node-positive primary breast cancer, and incremental value of the progesterone receptor: a reproduction and extension study on public data |
| **Short title** | PV-BC-01 |
| **Version / date** | 1.0 / 30 November 2026 |
| **Study type** | Retrospective, non-interventional prognostic model development and external validation using existing public data |
| **Author** | Piyush Kumar (self-directed study) |
| **Review** | None (self-directed; no independent reviewer) |
| **Companion documents** | PV-BC-01-FEAS v1.0, PV-BC-01-SAP v1.0, PV-BC-01-ADSPEC v1.0 |

> **Status of this study.** Self-directed methodological study on public data, written in the structure of a sponsor protocol for practice and demonstration. It is not a regulatory submission and has no connection to any employer or sponsor. No ethics review was required because the data are public and de-identified; none was sought.

## 1. Synopsis

| | |
|---|---|
| Background | Prognostic models are useful only when they predict well in patients other than those used to build them. External validation of Cox models is less often reported than for logistic models. |
| Primary objective | To reproduce a published Cox prognostic model for recurrence-free survival (RFS) in node-positive breast cancer using the Rotterdam tumour bank data, and to externally validate it in the GBSG trial data. |
| Secondary objectives | (1) To assess whether adding PgR to the model improves prediction. (2) To compare the estimated association of hormonal therapy with RFS in the registry-type and trial data. |
| Design | Retrospective cohort analysis of two existing datasets: development (Rotterdam, n = 1,546 node-positive) and validation (GBSG, n = 686). |
| Endpoint | RFS: time from surgery to recurrence or death from any cause, censored at 84 months. |
| Predictors | Age, menopausal status, tumour size, number of positive nodes, ER, hormonal therapy; PgR for the secondary objective. |
| Validation measures | Calibration slope, Harrell's C, Royston-Sauerbrei D and R²_D, risk-group Kaplan-Meier curves, observed versus predicted 5-year RFS. |
| Reporting | TRIPOD statement (2015). |

## 2. Background and rationale

Breast cancer prognosis after surgery depends on nodal status, tumour size, age and receptor status. A model built in one centre may fit its own patients better than new ones because of overfitting and differences in case mix. Royston and Altman (2013) described methods to externally validate Cox models and applied them to the Rotterdam and GBSG data. This study repeats the model-building step with a pre-specified analysis plan, checks the results against the published coefficients, then carries out the validation with an extended set of measures and one biomarker extension.

## 3. Objectives and endpoints

| Objective | Endpoint or measure |
|---|---|
| Primary: reproduce the development model | Coefficients in Rotterdam node-positive patients compared with the published values |
| Primary: validate externally | Calibration slope (target 1), Harrell's C, D and R²_D, and observed versus predicted 5-year RFS in GBSG |
| Secondary 1: PgR increment | Change in likelihood-ratio statistic (development) and change in C (validation) when PgR is added |
| Secondary 2: hormonal therapy | Adjusted hazard ratio for hormonal therapy in each dataset, described side by side |

## 4. Study design and population

**Development cohort.** Rotterdam tumour bank patients with primary breast cancer and at least one positive lymph node (n = 1,546; 965 RFS events at 84 months).

**Validation cohort.** GBSG patients with node-positive breast cancer and complete prognostic data (n = 686; 299 RFS events).

**Index date.** Date of surgery (time zero). Dates are not in the public files, so follow-up times are used as given.

**Follow-up.** From surgery to first recurrence or death, last follow-up, or 84 months, whichever comes first.

**Inclusion.** Rotterdam: nodes ≥ 1. GBSG: all records in the public file (all have nodes ≥ 1).

**Exclusion.** None beyond the above. No records are removed for missing data because none are missing (see PV-BC-01-FEAS).

## 5. Data sources

| | Rotterdam | GBSG |
|---|---|---|
| Source | R `survival` package `rotterdam`, via the Rdatasets mirror | R `survival` package `gbsg`, via the Rdatasets mirror |
| Records | 2,982 (1,546 node-positive) | 686 |
| Access date | 30 November 2026 | 30 November 2026 |
| Handling | Raw files stored unchanged in `data/raw/`; analysis datasets derived by script | Same |

## 6. Variables

| Variable | Definition | Used in |
|---|---|---|
| RFS time, status | Derived as defined in the SAP | Outcome |
| Age | Age at surgery, years | Model |
| Menopausal status | 0 premenopausal, 1 postmenopausal | Model |
| Tumour size | Categories: ≤ 20, 20 to 50, > 50 mm | Model |
| Positive nodes | Count of positive lymph nodes | Model |
| ER | Oestrogen receptor, fmol/l | Model |
| PgR | Progesterone receptor, fmol/l | Secondary model |
| Hormonal therapy | 0 no, 1 yes | Model |
| Grade | Tumour grade | Description only (not comparable across datasets) |

## 7. Statistical considerations (summary)

Details are in the SAP (PV-BC-01-SAP). The development model uses the functional forms of the published model (fractional polynomial for age, inverse square root for nodes, ER divided by 1,000), with Breslow ties. The prognostic index from the development model is applied unchanged to the validation cohort. No model parameters are re-estimated in the validation data for the primary validation. The sample is fixed by data availability; no sample size calculation applies. Both cohorts exceed the usual minimum of about 100 events for validation.

## 8. Limitations

- Case mix differs between the datasets (grade, tumour size, treatment era), which can lower discrimination and shift calibration.
- The public files are secondary copies; the original records cannot be checked.
- Hormonal therapy in the development data is not randomised, so its coefficient is an association.
- Receptor values of zero may be below the assay limit and are not distinguishable from true absence.
- Recurrence may be unrecorded for patients with later deaths; a sensitivity analysis addresses this.
- Results cannot be generalised to modern treatment practice. The patients were treated between the late 1970s and early 1990s.

## 9. Data management and quality

- Raw data are stored unchanged and never edited.
- Analysis datasets are produced by one script and carry a derivation record (PV-BC-01-ADSPEC).
- Key results are re-computed with independent code in a second language (programme QC log).
- All code, documents and outputs are version controlled; the SAP is committed before any outcome analysis.

## 10. Ethics and data protection

Public, de-identified secondary data. No contact with patients and no new data collection. No additional identifiers are created or linked.

## 11. References

1. Royston P, Altman DG. BMC Med Res Methodol. 2013;13:33. doi:10.1186/1471-2288-13-33.
2. Collins GS, Reitsma JB, Altman DG, Moons KGM. TRIPOD statement. BMJ. 2015;350:g7594.
3. Royston P, Sauerbrei W. A new measure of prognostic separation in survival data. Stat Med. 2004;23:723-748.
