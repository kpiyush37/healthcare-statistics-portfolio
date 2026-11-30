# Project 4: External Validation of a Prognostic Model in Node-Positive Breast Cancer

A full study workflow on public data: data source feasibility, protocol, pre-specified statistical analysis plan, ADaM-style analysis datasets, analysis in R, independent quality control, and a study report. A Cox model for recurrence-free survival is rebuilt in the Rotterdam tumour bank data and validated in the German Breast Cancer Study Group (GBSG) trial data, with a biomarker extension (progesterone receptor).

> **Status.** Independent methodological study on public data. The documents follow the structure of sponsor documents. It is not a regulatory submission, and the patients were treated between the late 1970s and early 1990s, so it carries no clinical recommendation.

## Study question

Can a Cox model for recurrence-free survival (RFS), built in node-positive patients from a hospital tumour bank, predict RFS in an independent trial population? Does the progesterone receptor (PgR) add prediction beyond the oestrogen receptor (ER)?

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
- Second derivation of ADTTE with the pharmaverse package `admiral` (identical to the base-R dataset for all 3,668 subjects) and clinical-style tables with `rtables` and `tern`

## Key findings

- **Reproduction:** all 8 development coefficients matched the published values to two decimals.
- **Calibration:** slope 0.97 (95% CI 0.76 to 1.19); overall observed 5-year RFS 49.2% versus 47.1% predicted.
- **Discrimination:** Harrell's C 0.658 (95% CI 0.627 to 0.689); D 0.84 (0.65 to 1.06); R²_D 0.145 (0.093 to 0.212). Optimism-corrected C in development: 0.670.
- **Risk groups:** observed 5-year RFS 67.9%, 58.6%, 37.9% and 9.8% from lowest to highest; hazard ratio 6.2 (95% CI 3.9 to 10.0) for highest versus lowest; log-rank p < 0.0001.
- **PgR:** adding PgR raised validation C by 0.016 (bootstrap 95% CI 0.011 to 0.022); adding ER changed it by 0.001 (−0.002 to 0.005).
- **Hormonal therapy:** hazard ratio 0.71 (0.60 to 0.83) in Rotterdam and 0.67 (0.52 to 0.86) in GBSG.
- **Assumptions:** proportional hazards did not hold for nodes and ER in the development data (reported as a limitation).
- **Quality control:** all 10 key quantities agreed between R and Python within 0.0005.

## Documents (`docs/`)

| Document | File |
|---|---|
| Data source feasibility assessment | [`01_Data_Source_Feasibility_Assessment_v1.0.md`](docs/01_Data_Source_Feasibility_Assessment_v1.0.md) |
| Study protocol | [`02_Study_Protocol_v1.0.md`](docs/02_Study_Protocol_v1.0.md) |
| Statistical analysis plan (committed before the analysis) | [`03_Statistical_Analysis_Plan_v1.0.md`](docs/03_Statistical_Analysis_Plan_v1.0.md) |
| Analysis data specification | [`04_Analysis_Data_Specification_v1.0.md`](docs/04_Analysis_Data_Specification_v1.0.md) |
| Study report | [`05_Study_Report_v1.0.md`](docs/05_Study_Report_v1.0.md) |
| TRIPOD mapping, traceability, QC and deviation log | [`06_TRIPOD_Traceability_and_QC.md`](docs/06_TRIPOD_Traceability_and_QC.md) |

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

`run_all.R` installs `survival` and `ggplot2` if they are missing, then runs the first three R scripts in order. If you have R 4.4 or later with `admiral`, `rtables`, `tern`, `dplyr` and `htmltools` installed (`install.packages(c("admiral", "rtables", "tern", "dplyr", "htmltools"))`), it also runs scripts 05 and 06; otherwise it skips them. To run the steps one by one, set the working directory to the project folder and run the scripts in `scripts/` in numeric order.

Optional independent QC (Python 3 with `pandas`, `statsmodels`, `lifelines`):

```
python3 scripts/04_QC_Double_Programming.py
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
│   └── 06_TLG_rtables_tern.R
├── outputs/                       # tables (CSV), logs, session information
└── figures/                       # figures 1 to 5
```

## Tools

R, `survival`, `ggplot2`, `admiral`, `rtables`, `tern`; Python (`statsmodels`, `lifelines`) for quality control.
