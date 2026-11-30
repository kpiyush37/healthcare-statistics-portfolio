# Protocol Amendment 1: Real-World Evidence Module

| | |
|---|---|
| **Document ID** | PV-BC-01-PROT-A1 |
| **Amends** | PV-BC-01-PROT v1.0 |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (independent study) |
| **Status** | Final. Written and committed before the analysis described here was run |

> Independent methodological study on public data; not a regulatory submission and no connection to any employer or sponsor.

## 1. Reason for the amendment

Protocol v1.0 treated the Rotterdam cohort as a development dataset for a prognostic model, and reported the hormonal therapy coefficient only descriptively (objective O4). The Rotterdam cohort is real-world data: node-positive patients treated in routine hospital care, with treatment chosen by clinicians and not assigned by a study protocol. This amendment adds a real-world evidence (RWE) question on that cohort that is analysed with the methods used for observational treatment comparisons.

**Transparency on timing.** The primary prognostic-model analysis (SAP v1.0) was completed before this amendment. Its results included an adjusted hormonal therapy hazard ratio inside the prognostic model (0.71, Table 6), so the direction of the treatment association was already known. The analysis in this amendment (propensity-score weighting, balance diagnostics, sensitivity analyses, E-value) had not been run when the amendment was committed. Covariates were chosen from clinical reasoning. Before writing the amendment I looked only at baseline data (treatment prevalence by surgery year, cross-tabulation of hormonal therapy with chemotherapy, propensity-score overlap) and not at any outcome in relation to treatment.

## 2. New objective

**O5.** Estimate the effect of hormonal therapy versus no hormonal therapy on recurrence-free survival (RFS) in node-positive patients treated in routine care (Rotterdam), after adjustment for measured confounding; assess how sensitive the result is to unmeasured confounding and to design choices; and compare it with the hormonal therapy estimate in the GBSG trial cohort.

## 3. Target trial specification

The observational analysis is framed as the emulation of a trial that would answer O5.

| Element | Target trial | Emulation in Rotterdam data |
|---|---|---|
| Eligibility | Women with primary node-positive breast cancer after surgery | DEVFL = Y (1 or more positive nodes), n = 1,546 |
| Treatment strategies | Hormonal therapy; no hormonal therapy | HORMFL = Y versus N |
| Treatment assignment | Randomised | Not randomised. Emulated by adjustment for measured confounders (propensity-score weighting) |
| Time zero | Surgery | Surgery. Start date of hormonal therapy is not recorded; patients are assumed to start at baseline (see limitations) |
| Outcome | RFS: recurrence or death | Same definition as SAP v1.0 (ADTTE, 84-month administrative censoring) |
| Follow-up | From time zero to event, loss, or 84 months | Same |
| Causal contrast | Hazard ratio and 5-year RFS difference for the strategy "hormonal therapy" versus "no hormonal therapy" at baseline | Same, in the whole eligible population (average treatment effect) |
| Analysis | Intention to treat | Treatment received at baseline; weighted Cox model and weighted Kaplan-Meier |

## 4. Data and variables

Existing variables of ADSL and ADTTE are used; no new source data. Surgery year is available for Rotterdam only. Chemotherapy is recorded in Rotterdam (not in GBSG).

| Role | Variables |
|---|---|
| Exposure | HORMFL (Y versus N) |
| Outcome | RFS, ADTTE (AVAL, CNSR) |
| Confounders | Age, menopausal status, tumour size category, number of positive nodes, tumour grade, ER, PgR, chemotherapy, year of surgery |

Observations from baseline data used in the design (no outcomes): hormonal therapy was given to 21.9% of patients; it was more frequent in older and postmenopausal patients (32% versus 7% of postmenopausal versus premenopausal patients) and after 1990 (none before 1981; few before 1990); and it was rarely combined with chemotherapy (28 of 339 treated patients). Treated and untreated patients therefore differ materially at baseline, and patients operated in the early 1980s have almost no chance of receiving the treatment.

## 5. Limitations specific to the RWE module

- **Unmeasured confounding.** Performance status, comorbidity, tumour biology beyond ER and PgR, and the reasons for treatment choice are not recorded.
- **Calendar time.** Treatment and care changed over the recruitment period; surgery year is adjusted for and an era restriction is a sensitivity analysis.
- **Time zero and immortal time.** Treatment start dates are not recorded. If treatment began after a delay, treated patients had to survive recurrence-free until then, which would bias toward benefit.
- **Treatment definition.** HORMFL does not record agent, dose or duration. It is a binary indicator of recorded hormonal therapy.
- **Co-treatment.** Chemotherapy and hormonal therapy are largely alternatives in this cohort, so the contrast "hormonal therapy versus none" is mixed with the chemotherapy mix. A restriction to patients without chemotherapy is a sensitivity analysis.
- **GBSG as a benchmark.** The GBSG-2 trial randomised 473 patients (tamoxifen and chemotherapy duration, 2 by 2 design, per the 1994 trial report), whereas the public file holds 686 patients, so part of the file comes from patients who were not randomised, and the file does not identify them. All GBSG patients received chemotherapy. It is therefore a context comparison and not an unbiased reference for the treatment effect.
- **Old treatments.** Patients were treated between 1978 and 1993; results do not describe current endocrine therapy.

## 6. Ethics and data

Same as protocol v1.0: public, de-identified data; no ethics review required.

## 7. References

1. Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. Am J Epidemiol. 2016;183:758-764.
2. Schumacher M, et al. Randomized 2 x 2 trial evaluating hormonal treatment and the duration of chemotherapy in node-positive breast cancer patients. J Clin Oncol. 1994;12:2086-2093.
3. VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. Ann Intern Med. 2017;167:268-274.
