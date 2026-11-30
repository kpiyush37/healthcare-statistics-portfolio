# Data Source Feasibility Assessment

| | |
|---|---|
| **Document ID** | PV-BC-01-FEAS |
| **Study** | PV-BC-01: External validation of a prognostic model for recurrence-free survival in node-positive primary breast cancer |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (self-directed study) |
| **Review** | None. Self-directed portfolio study; no independent reviewer |
| **Status** | Final. Decision: **GO with conditions** (section 6) |

> **Status of this study.** This is a self-directed methodological study on public data. It follows the structure of sponsor documents for practice and demonstration. It is not a regulatory submission and has no connection to any employer or sponsor.

## 1. Purpose

This assessment decides whether the two public datasets can answer the study question before the protocol is written. It uses descriptive checks only. No outcome model was run before this document was finalised (script `scripts/00_feasibility_data_checks.R`, results in `outputs/feasibility_*.csv`).

## 2. Research question

Can a Cox model for recurrence-free survival (RFS), developed in node-positive patients from a hospital tumour bank, predict RFS in an independent trial population, and does the progesterone receptor (PgR) add prognostic value beyond the oestrogen receptor (ER)?

## 3. Candidate data sources

| | Rotterdam tumour bank | GBSG trial |
|---|---|---|
| Role | Model development | External validation |
| Origin | 2,982 primary breast cancer patients, Rotterdam tumour bank (registry-type data) | 686 node-positive patients with complete prognostic data, from a 1984 to 1989 German Breast Cancer Study Group trial (720 enrolled) |
| Access | Public, R `survival` package (`rotterdam`), mirrored in the Rdatasets collection | Public, R `survival` package (`gbsg`), same mirror |
| Reference | Royston and Altman, BMC Med Res Methodol 2013;13:33 | Same paper |

Both files were downloaded on 30 November 2026 and stored unchanged in `data/raw/`.

## 4. Assessment against the research question

| Criterion | Finding | Result |
|---|---|---|
| Record integrity | 2,982 and 686 records, no duplicate patient IDs, no missing cells in either file | Pass |
| Eligible development cohort | 1,546 Rotterdam patients with at least one positive node | Pass |
| Events (84-month cut) | 965 RFS events in development, 299 in validation. Both are well above the usual guidance of at least 100 events for validation and about 10 per candidate predictor for development | Pass |
| Endpoint available | Development: recurrence and death times held separately, so RFS must be derived. Validation: RFS time and status given directly | Pass, with a rule needed (section 5) |
| Follow-up | Validation maximum 2,659 days (about 7.3 years). Development node-positive maximum 7,027 days. A common administrative cut at 84 months (2,557 days) is possible | Pass |
| Predictors present in both | Age, menopausal status, tumour size, nodes, ER, PgR, hormonal therapy | Pass |
| Predictor coding | Tumour size: 3 categories in Rotterdam, continuous (mm) in GBSG. Grade: Rotterdam has levels 2 and 3 only; GBSG has levels 1, 2 and 3 | Conditional |
| Case mix | Grade 3: 76.1% in Rotterdam node-positive versus 26.6% in GBSG. Size above 50 mm: 16.9% versus 7.7%. Hormonal therapy: 22% versus 36%. Mean age 56.0 versus 53.1 years | Conditional |
| Receptor values | ER equals zero in 12.4% (Rotterdam) and 12.0% (GBSG). PgR equals zero in 19.0% and 12.8%. Zero is read as "below detection", not missing | Conditional |

Detailed numbers: `outputs/feasibility_counts.csv`, `feasibility_variable_comparison.csv`, `feasibility_categorical_comparison.csv`, `feasibility_receptor_zeros.csv`.

## 5. Issues found and how the study handles them

1. **RFS must be derived in the development data.** RFS time is the recurrence time if a recurrence occurred, otherwise the death time. The event is recurrence or death. This is the convention used in the reference paper.
2. **Deaths recorded after the recurrence follow-up ended.** 21 node-positive patients died without recorded recurrence, with a death time later than their recurrence censoring time (43 in the full data). The documentation warns that recurrence may be unrecorded for these patients. The primary analysis follows the convention above. A sensitivity analysis censors these patients at the recurrence censoring time.
3. **Grade is not comparable across datasets.** Grade is left out of every prediction model. It is described in Table 1 only.
4. **Tumour size is coded differently.** GBSG size in mm is cut at 20 and 50 mm to match the Rotterdam categories.
5. **Case mix differs.** The validation cohort is a trial population with lower grade and smaller tumours. This can reduce discrimination and shift calibration. Calibration in the large and by risk group is reported to show this, and it is treated as a finding, not corrected.
6. **Hormonal therapy.** In the registry-type development data, treatment assignment was clinical, so its coefficient is an association and is not a treatment effect. In the trial data, the dataset documentation does not describe the design, so the comparison between the two hormone coefficients stays descriptive.
7. **Secondary source.** Both files are secondary public copies. The original records, ethics approvals and source verification are not available. Data cannot be checked against case report forms.

## 6. Decision

**GO.** Conditions:

- Grade is excluded from all models.
- Both cohorts are administratively censored at 84 months.
- The two coding issues above are handled as stated and documented in the SAP.
- Findings are labelled as a reproduction and extension of a published validation, with the case-mix limit stated.

## 7. Limits of this assessment

- Published validation performance numbers (C statistic, D statistic) could not be retrieved from the paper in this session. The development-model coefficients are available and are used as the reproduction check.
- Feasibility checks used no outcome models. Event counts and follow-up were examined because they are needed to judge sample size.

## 8. References

1. Royston P, Altman DG. External validation of a Cox prognostic model: principles and methods. BMC Med Res Methodol. 2013;13:33. doi:10.1186/1471-2288-13-33.
2. Therneau T. Recreating a Royston and Altman paper (vignette, `survival` package documentation).
3. R `survival` package documentation for `rotterdam` and `gbsg`.
