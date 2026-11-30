# TRIPOD Mapping, Traceability and Quality Control

| | |
|---|---|
| **Document ID** | PV-BC-01-QC |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (self-directed study) |
| **Status** | Final. Independent study on public data; not a regulatory submission |

## 1. Document inventory

| ID | Document | File | Finalised |
|---|---|---|---|
| PV-BC-01-FEAS | Data source feasibility assessment | `01_Data_Source_Feasibility_Assessment_v1.0.md` | 30 Nov 2026, before the protocol |
| PV-BC-01-PROT | Study protocol | `02_Study_Protocol_v1.0.md` | 30 Nov 2026, before the analysis |
| PV-BC-01-SAP | Statistical analysis plan | `03_Statistical_Analysis_Plan_v1.0.md` | 30 Nov 2026, committed before outcome models were run |
| PV-BC-01-ADSPEC | Analysis data specification | `04_Analysis_Data_Specification_v1.0.md` | 30 Nov 2026, before datasets were created |
| PV-BC-01-PROT-A1 | Protocol Amendment 1 (RWE module, target trial specification) | `02a_Protocol_Amendment_1_RWE_Module_v1.0.md` | 30 Nov 2026, before the RWE analysis |
| PV-BC-01-SAP-A1 v1.0 | SAP Amendment 1 (IPTW primary analysis) | `03a_SAP_Amendment_1_RWE_Module_v1.0.md` | 30 Nov 2026, before any treatment-effect model; superseded in part by v1.1 |
| PV-BC-01-SAP-A1 v1.1 | SAP Amendment 1, version 1.1 (balance failure, overlap weights designated) | `03a_SAP_Amendment_1_RWE_Module_v1.1.md` | 30 Nov 2026, before the overlap-weighted analysis |
| PV-BC-01-REPORT | Study report (v1.1 adds objective 5) | `05_Study_Report_v1.0.md` | 30 Nov 2026, after analysis and QC |
| PV-BC-01-QC | This document | `06_TRIPOD_Traceability_and_QC.md` | 30 Nov 2026 |

The order of work is visible in the git history: the first commit holds the feasibility assessment, protocol, SAP and data specification with the raw data; the analysis code and results come in later commits.

## 2. Traceability: objective to output

| Objective | SAP section | Script | Output |
|---|---|---|---|
| O1 Reproduce published model | 6.2 | `03_Statistical_Analysis.R` | `Table_2_Model_Coefficients_vs_Published.csv`, `SUPP_Internal_Validation_Dev.csv` |
| O2 External validation | 6.3 | `03_Statistical_Analysis.R` | `Table_3_External_Validation_Performance.csv`, `Table_4a_Risk_Groups_5y_Calibration.csv`, `Table_4b_Risk_Group_Hazard_Ratios.csv`, `SUPP_Logrank_Risk_Groups.txt`, `ph_test_*.csv`, `SUPP_Validation_Predictions.csv`, Figures 2, 3, 5 |
| O3 PgR increment | 6.4 | `03_Statistical_Analysis.R` | `Table_5_Biomarker_Model_Comparison.csv`, `SUPP_M2_Coefficients_Dev.csv` |
| O4 Hormonal therapy | 6.5 | `03_Statistical_Analysis.R` | `Table_6_Hormonal_Therapy_HR.csv`, `Table_8_Forest_Plot_Data.csv`, Figure 4 |
| O5 RWE: hormonal therapy effect in routine care (A1) | SAP-A1 v1.0 sections 4 to 6, v1.1 section 2 | `07_RWE_Treatment_Effect.R` | `Table_9_RWE_Balance_SMD.csv`, `Table_10_RWE_Treatment_Effect.csv`, `Table_10b_RWE_5y_RFS.csv`, `Table_11_RWE_EValue_and_Benchmark.csv`, `SUPP_RWE_Propensity_Weights.csv`, `SUPP_RWE_Diagnostics.csv`, Figures 6 to 8 |
| Description | 6.1 | `03_Statistical_Analysis.R` | `Table_1_Baseline_Characteristics.csv`, Figure 1 |
| Sensitivity S1 to S4 | 8 | `03_Statistical_Analysis.R` | `Table_7_Sensitivity_Analyses.csv` |
| Feasibility | FEAS | `01_Feasibility_Data_Checks.R` | `feasibility_*.csv` |
| Analysis datasets | ADSPEC | `02_Derive_ADaM_Datasets.R` | `data/adam/ADSL.csv`, `data/adam/ADTTE.csv` |
| Derivation check, standard layouts | ADSPEC 6, SAP 11 | `05_ADaM_Admiral_Derivation.R`, `06_TLG_rtables_tern.R` | `data/adam/ADTTE_admiral.csv`, `QC_Admiral_vs_BaseR_ADTTE.csv`, `TLG_Table_1_Baseline_rtables.*`, `TLG_Table_4_Risk_Groups_tern.*`, `TLG_Figure_2_KM_Risk_Groups_tern.png`, `QC_TLG_vs_BaseR_Check.csv` |

## 3. TRIPOD checklist (2015) mapping

| Item | Topic | Where | Status |
|---|---|---|---|
| 1 | Title identifies prediction model study, development and validation | Report title | Reported |
| 2 | Abstract | Report section 1 (summary) | Reported |
| 3a | Background and rationale | Protocol 2 | Reported |
| 3b | Objectives | Protocol 3, SAP 1 | Reported |
| 4a | Study design and source of data | Protocol 4 and 5, FEAS 3 | Reported |
| 4b | Key dates | Protocol 5 (access date); treatment era in report limitations | Partly: surgery dates are not in the public files |
| 5a | Setting | FEAS 3 | Partly: limited detail in the public files |
| 5b | Eligibility | Protocol 4 | Reported |
| 5c | Treatments | Report 4.1 (hormonal therapy), 4.5 | Partly: only hormonal therapy and, in Rotterdam, chemotherapy are recorded |
| 6a | Outcome definition | SAP 3, ADSPEC 4 | Reported |
| 6b | Blinding of outcome assessment | Not applicable | Retrospective public data |
| 7a | Predictor definition | SAP 4, Protocol 6 | Reported |
| 7b | Blinding of predictor assessment | Not applicable | Retrospective public data |
| 8 | Sample size | Protocol 7 | Reported (fixed by data availability) |
| 9 | Missing data | SAP 7, FEAS 4 | Reported (none) |
| 10a | Predictor handling in development | SAP 4 | Reported |
| 10b | Model type and internal validation | SAP 5 and 6.2 | Reported |
| 10c | Validation: how predictions were calculated | SAP 6.3 | Reported |
| 10d | Performance measures | SAP 6.3 | Reported |
| 10e | Model updating | Not done | Not applicable |
| 11 | Risk groups | SAP 6.3 | Reported |
| 12 | Differences between development and validation | FEAS 4 and 5, Report 4.1 | Reported |
| 13a | Participant flow | Figure 1 | Reported |
| 13b | Participant characteristics | Table 1 | Reported |
| 13c | Comparison of development and validation data | Table 1, Figure 5 | Reported |
| 14a | Number of events | Report 4.1 | Reported |
| 14b | Unadjusted associations | Not reported | Not done |
| 15a | Full model presented | Report 4.2 (coefficients); baseline survival is held in code, not tabulated | Partly |
| 15b | How to use the model | Not provided | Not done: no calculator or baseline hazard table |
| 16 | Performance measures with CIs | Report 4.3 | Reported |
| 17 | Model updating results | Not applicable | Not applicable |
| 18 | Limitations | Report 6 | Reported |
| 19a | Interpretation of validation | Report 5 | Reported |
| 19b | Overall interpretation | Report 5 and 7 | Reported |
| 20 | Implications | Report 7 | Reported (method demonstration only) |
| 21 | Where to find supplementary information | `README.md`, `outputs/` | Reported |
| 22 | Funding | None | Self-directed; no funding |

## 4. Programme quality control

**Method.** Key results were re-computed with independent code in Python (`scripts/04_QC_Double_Programming.py`, `statsmodels` Cox model with Breslow ties and `lifelines` concordance) and compared with the R results, tolerance 0.005 (SAP 12).

| Quantity | R | Python | Absolute difference |
|---|---|---|---|
| Age FP1 | 1.074 | 1.074 | 0.0000 |
| Age FP2 | 9.133 | 9.133 | 0.0001 |
| Postmenopausal | 0.463 | 0.463 | 0.0003 |
| Size 20 to 50 | 0.234 | 0.234 | 0.0004 |
| Size > 50 | 0.541 | 0.541 | 0.0004 |
| 1/√nodes | −1.737 | −1.737 | 0.0002 |
| ER/1,000 | −0.338 | −0.338 | 0.0004 |
| Hormonal therapy | −0.346 | −0.346 | 0.0004 |
| Validation calibration slope | 0.972 | 0.972 | 0.0003 |
| Validation Harrell's C | 0.658 | 0.658 | 0.0001 |

Result: **all ten quantities within tolerance** (`outputs/QC_Python_vs_R_Comparison.csv`). The R values in the comparison are rounded to three decimals, which accounts for the differences shown.

**Not independently re-computed:** D and R²_D, the bootstrap intervals, the calibration at 5 years and the sensitivity analyses. These were checked by inspection and by consistency with the primary results (for example, sensitivity analyses S1 to S3 give a slope and C close to the primary ones).

**Built-in checks.** `02_Derive_ADaM_Datasets.R` stops if counts differ from the specification (1,546 and 686 patients; 965 and 299 events; no duplicate IDs; positive times; valid flags). `03_Statistical_Analysis.R` stops if the same counts differ.

**Second derivation of ADTTE with {admiral}.** `scripts/05_ADaM_Admiral_Derivation.R` derives ADTTE with `derive_param_tte()`; AVAL, CNSR, EVNTDESC and CNSDTDSC are identical to the base-R ADTTE for all 3,668 subjects (`outputs/QC_Admiral_vs_BaseR_ADTTE.csv`).

**Standard reporting layout with {rtables} and {tern}.** `scripts/06_TLG_rtables_tern.R` produces Table 1 and the risk-group survival table (events, 5-year Kaplan-Meier RFS) and a Kaplan-Meier figure. Events and 5-year RFS per risk group agree with Table 4a (`outputs/QC_TLG_vs_BaseR_Check.csv`). Hazard ratios are not repeated in the {tern} table because pairwise fits against group 1 differ slightly from the single four-group Cox model required by the SAP.

**RWE module (objective 5).** `scripts/08_QC_RWE_Python.py` re-programs the propensity score, IPTW and overlap weights, balance, the weighted Cox models and the weighted 5-year Kaplan-Meier estimates in Python (`statsmodels`, `lifelines`). All 11 comparisons are within tolerance (`outputs/QC_RWE_Python_vs_R_Comparison.csv`): propensity scores and weights to 1e-4 and 1e-3, hazard ratios and balance statistics to 0.005, 5-year RFS to 0.1 percentage points. The bootstrap confidence intervals and the E-value were not independently re-computed.

**Reference check.** All eight development coefficients match the published values to two decimals (Report 4.2).

## 5. Deviation log

| # | Date | Description | Impact |
|---|---|---|---|
| 1 | 30 Nov 2026 | After viewing the draft figures, the axis range and subtitle of Figure 3 were changed so the highest-risk group is visible, the title of Figure 4 was shortened, and the log-rank p-value was printed as "< 0.0001" instead of "0" | Presentation only; no estimate changed |
| 2 | 30 Nov 2026 | Extra outputs not listed in the SAP: `SUPP_Internal_Validation_Dev.csv`, `SUPP_M2_Coefficients_Dev.csv`, `Table_8_Forest_Plot_Data.csv`, `SUPP_Validation_Predictions.csv`, `ph_test_*.csv` | Added for transparency; no effect on pre-specified analyses |
| 3 | 30 Nov 2026 | The PH assumption failed for nodes and ER (development). The SAP named no remedy, so none was applied; this is reported as a limitation | None on results; limitation stated |
| 4 | 30 Nov 2026 | Scripts, outputs, figures and ADaM files were renamed (prefixes `Table_`, `Figure_`, `FEAS_`, `SUPP_`, `QC_`; scripts numbered 01 to 04). File names in the documents were updated. The SAP section 12 mentions a document called `06_TRIPOD_and_Traceability.md`; the file is named `06_TRIPOD_Traceability_and_QC.md` | Naming only; all analyses re-run, identical results |
| 5 | 30 Nov 2026 | Added scripts 05 ({admiral} derivation of ADTTE) and 06 ({rtables}/{tern} tables and figure) after the primary analysis, as QC and standard-format outputs. No primary analysis changed | None on results; see section 4 |
| 6 | 30 Nov 2026 | Protocol Amendment 1 and SAP Amendment 1 v1.0 added objective 5 (RWE module) after the primary analysis, before any treatment-effect model was run. Covariates and design were chosen from clinical reasoning and baseline data only; the adjusted hormonal therapy coefficient from the prognostic model (HR 0.71) had already been seen | Disclosed in PROT-A1 section 1 |
| 7 | 30 Nov 2026 | The pre-specified primary IPTW analysis failed the balance criterion (largest SMD 0.80; effective sample size of treated 38). SAP Amendment 1 v1.1 designated overlap weighting (R8) before it was run; the outcome estimates of the first run had been seen. The IPTW result is reported in full and labelled not interpretable. Implementation details for R4 to R6 (propensity score re-estimated in the restricted sample) were fixed in v1.1 | The reported effect estimate is from a fallback analysis chosen after a diagnostic failure; stated in report sections 4.8, 5 and 6 |

For objectives 1 to 4, no analysis method, endpoint, model or threshold was changed after results were seen. For objective 5 see deviations 6 and 7.

## 6. Reproducibility

- Raw data: `data/raw/` (unchanged copies of the public files).
- One command runs everything: `Rscript run_all.R` from the project folder. Scripts 01 to 03 need `survival` and `ggplot2` (original run: R 4.3.3, `survival` 3.5-8). Scripts 05 and 06 need R 4.4 or later with `admiral`, `rtables`, `tern`, `dplyr` and `htmltools`; `run_all.R` runs them when available and otherwise skips them.
- The whole pipeline was also run on R 4.5.3 (`survival` 3.8-12, `admiral` 1.5.0, `rtables` 0.6.17, `tern` 0.9.13). All tables, supporting outputs and ADaM datasets were byte-identical to the R 4.3.3 run.
- Seed: 20261130. Session information: `outputs/QC_Session_Info.txt`.
- Optional QC: `python3 scripts/04_QC_Double_Programming.py` and `python3 scripts/08_QC_RWE_Python.py` (need `pandas`, `statsmodels`, `lifelines`).
