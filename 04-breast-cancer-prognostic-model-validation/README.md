# Project 4: Prognostic Model Validation and Real-World Treatment-Effect Analysis in Node-Positive Breast Cancer

A full study workflow on public data: data source feasibility, protocol, pre-specified statistical analysis plan, ADaM-style analysis datasets, analysis in R, independent quality control, and a study report. A Cox model for recurrence-free survival is rebuilt in the Rotterdam tumour bank data and validated in the German Breast Cancer Study Group (GBSG) trial data, with a biomarker extension (progesterone receptor). A real-world evidence (RWE) module then asks, in the routine-care cohort, whether hormonal therapy was associated with longer recurrence-free survival (target trial emulation with propensity-score methods, E-value and a trial benchmark).

> **Status.** Independent methodological study on public data. The documents follow the structure of sponsor documents. It is not a regulatory submission, and the patients were treated between the late 1970s and early 1990s, so it carries no clinical recommendation.

## Study question

Can a Cox model for recurrence-free survival (RFS), built in node-positive patients from a hospital tumour bank, predict RFS in an independent trial population? Does the progesterone receptor (PgR) add prediction beyond the oestrogen receptor (ER)? In routine care, was hormonal therapy associated with longer recurrence-free survival after adjustment for confounding, and does the answer agree with the trial cohort?

## Data

| | Development | Validation |
|---|---|---|
| Source | Rotterdam tumour bank (`rotterdam`, R `survival` package) | German Breast Cancer Study Group trial, 1984 to 1989 (`gbsg`, R `survival` package) |
| Patients | 1,546 node-positive (of 2,982) | 686 |
| RFS events (84-month cut) | 965 | 299 |

Reference: Royston and Altman, *BMC Med Res Methodol* 2013;13:33. The raw files are in `data/raw/` and are unchanged.

## Methods

- Endpoint: RFS (recurrence or death), censored administratively at 84 months
- Cox model (Breslow ties) with fractional polynomial age, menopausal status, tumour size, 1/√nodes, ER and hormonal therapy
- Reproduction of the published coefficients; bootstrap optimism correction (B = 200)
- External validation: calibration slope, Harrell's C, Royston-Sauerbrei D and R²_D (bootstrap CIs), four risk groups, observed versus predicted 5-year RFS
- Biomarker increment: likelihood-ratio tests and paired-bootstrap change in C for ER and PgR
- Four pre-specified sensitivity analyses; proportional hazards checks
- Independent re-computation of key results in Python (programme QC)
- RWE module: target trial specification, propensity score, inverse-probability weighting and overlap weighting, balance diagnostics, sensitivity analyses, E-value, benchmark against the trial cohort (pre-specified in protocol and SAP amendments)
- Second derivation of ADTTE with the pharmaverse package `admiral` (identical to the base-R dataset for all 3,668 subjects) and clinical-style tables with `rtables` and `tern`

## Key findings

- **Reproduction:** all 8 development coefficients matched the published values to two decimals.
- **Calibration:** slope 0.97 (95% CI 0.76 to 1.19); overall observed 5-year RFS 49.2% versus 47.1% predicted.
- **Discrimination:** Harrell's C 0.658 (95% CI 0.627 to 0.689); D 0.84 (0.65 to 1.06); R²_D 0.145 (0.093 to 0.212). Optimism-corrected C in development: 0.670.
- **Risk groups:** observed 5-year RFS 67.9%, 58.6%, 37.9% and 9.8% from lowest to highest; hazard ratio 6.2 (95% CI 3.9 to 10.0) for highest versus lowest; log-rank p < 0.0001.
- **PgR:** adding PgR raised validation C by 0.016 (bootstrap 95% CI 0.011 to 0.022); adding ER changed it by 0.001 (−0.002 to 0.005).
- **Hormonal therapy:** hazard ratio 0.71 (0.60 to 0.83) in Rotterdam and 0.67 (0.52 to 0.86) in GBSG.
- **Assumptions:** proportional hazards did not hold for nodes and ER in the development data (reported as a limitation).
- **RWE, balance failure:** the pre-specified inverse-probability weighting could not balance the groups (largest standardised difference 0.80; hormonal therapy was almost determined by chemotherapy, menopausal status and surgery year), so its hazard ratio (0.54) is reported but not interpreted. This is documented in a SAP amendment.
- **RWE, designated analysis (overlap weighting, balanced):** hormonal therapy hazard ratio 0.68 (95% CI 0.56 to 0.84); weighted 5-year RFS 50.0% versus 36.7%, difference 13.3 percentage points (6.1 to 20.0); crude hazard ratio 0.85. E-value 1.92 (1.52 for the confidence limit). Consistent with the trial cohort (0.67), which is only a context comparison.
- **Quality control:** all 10 prognostic-model quantities and all 11 RWE quantities agreed between R and Python within tolerance.

## Documents (`docs/`)

| Document | File |
|---|---|
| Data source feasibility assessment | [`01_Data_Source_Feasibility_Assessment_v1.0.md`](docs/01_Data_Source_Feasibility_Assessment_v1.0.md) |
| Study protocol | [`02_Study_Protocol_v1.0.md`](docs/02_Study_Protocol_v1.0.md) |
| Statistical analysis plan (committed before the analysis) | [`03_Statistical_Analysis_Plan_v1.0.md`](docs/03_Statistical_Analysis_Plan_v1.0.md) |
| Analysis data specification | [`04_Analysis_Data_Specification_v1.0.md`](docs/04_Analysis_Data_Specification_v1.0.md) |
| Protocol Amendment 1: RWE module and target trial specification | [`02a_Protocol_Amendment_1_RWE_Module_v1.0.md`](docs/02a_Protocol_Amendment_1_RWE_Module_v1.0.md) |
| SAP Amendment 1 v1.0 (IPTW primary) and v1.1 (balance failure, overlap weights) | [`03a_…_v1.0.md`](docs/03a_SAP_Amendment_1_RWE_Module_v1.0.md), [`03a_…_v1.1.md`](docs/03a_SAP_Amendment_1_RWE_Module_v1.1.md) |
| Study report (v1.1 includes the RWE module) | [`05_Study_Report_v1.0.md`](docs/05_Study_Report_v1.0.md) |
| TRIPOD mapping, traceability, QC and deviation log | [`06_TRIPOD_Traceability_and_QC.md`](docs/06_TRIPOD_Traceability_and_QC.md) |

## RWE module outputs

| Output | File |
|---|---|
| Balance before and after weighting (SMD) | `outputs/Table_9_RWE_Balance_SMD.csv`, `figures/Figure_7_RWE_Balance_Plot.png` |
| Treatment effect estimates, all analyses with balance diagnostics | `outputs/Table_10_RWE_Treatment_Effect.csv` |
| 5-year RFS by treatment | `outputs/Table_10b_RWE_5y_RFS.csv`, `figures/Figure_8_RWE_Weighted_KM.png` |
| E-value and trial benchmark | `outputs/Table_11_RWE_EValue_and_Benchmark.csv` |
| Propensity score overlap | `figures/Figure_6_RWE_Propensity_Score_Overlap.png` |

## Standard-format outputs (pharmaverse)

| Output | File |
|---|---|
| ADTTE built with `admiral` (`derive_param_tte`) | `data/adam/ADTTE_admiral.csv` |
| Baseline table (`rtables`/`tern`) | `outputs/TLG_Table_1_Baseline_rtables.html` and `.txt` |
| Risk-group survival table (`tern`) | `outputs/TLG_Table_4_Risk_Groups_tern.html` and `.txt` |
| Kaplan-Meier figure with risk table (`tern::g_km`) | `figures/TLG_Figure_2_KM_Risk_Groups_tern.png` |

## Run it on your own computer

You need R (version 4.1 or later). No data download is needed; the public source data are in `data/raw/`.

1. Download or clone the repository and open the folder `04-breast-cancer-prognostic-model-validation`.
2. In RStudio, open `run_all.R` and click **Source**. Or, in a terminal inside that folder, run:

   ```
   Rscript run_all.R
   ```

3. Tables appear in `outputs/` and figures in `figures/`. The run takes about 1 to 2 minutes.

`run_all.R` installs `survival` and `ggplot2` if they are missing, then runs the first four R scripts in order (feasibility, ADaM-style datasets, prognostic analysis, RWE module). If you have R 4.4 or later with `admiral`, `rtables`, `tern`, `dplyr` and `htmltools` installed (`install.packages(c("admiral", "rtables", "tern", "dplyr", "htmltools"))`), it also runs scripts 05 and 06; otherwise it skips them. To run the steps one by one, set the working directory to the project folder and run the scripts in `scripts/` in numeric order.

Optional independent QC (Python 3 with `pandas`, `statsmodels`, `lifelines`):

```
python3 scripts/04_QC_Double_Programming.py
python3 scripts/08_QC_RWE_Python.py
```

## Folder structure

```
04-breast-cancer-prognostic-model-validation/
├── run_all.R                      # one command for the whole analysis
├── docs/                          # feasibility, protocol, SAP, data spec, report, QC
├── data/raw/                      # public source data (unchanged)
├── data/adam/                     # ADSL and ADTTE analysis datasets
├── scripts/
│   ├── 01_Feasibility_Data_Checks.R
│   ├── 02_Derive_ADaM_Datasets.R
│   ├── 03_Statistical_Analysis.R
│   ├── 04_QC_Double_Programming.py
│   ├── 05_ADaM_Admiral_Derivation.R
│   ├── 06_TLG_rtables_tern.R
│   ├── 07_RWE_Treatment_Effect.R
│   └── 08_QC_RWE_Python.py
├── outputs/                       # tables (CSV), logs, session information
└── figures/                       # figures 1 to 5
```

## Tools

R, `survival`, `ggplot2`, `admiral`, `rtables`, `tern`; Python (`statsmodels`, `lifelines`) for quality control.
