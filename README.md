# Healthcare Statistics Portfolio

A portfolio of applied statistical analyses in healthcare using real-world and clinical trial datasets. Each project follows a complete analytical workflow from data acquisition and preprocessing through modelling, diagnostics, and interpretation.

---

## Projects

### 1. Real-World Evidence Analysis: Factors Associated with Type 2 Diabetes in NHANES 2017–2018

**Objective:** Identify demographic, socioeconomic, and clinical factors independently associated with prevalent Type 2 Diabetes among U.S. adults using NHANES 2017–2018 data.

**Dataset:** National Health and Nutrition Examination Survey (NHANES) 2017–2018 — n = 4,339 adults (complete-case analytic cohort)

**Methods**
- Cohort construction with participant flow tracking (9,254 → 4,339 after exclusions)
- Exploratory data analysis and missing data assessment
- Descriptive statistics (Table 1 by diabetes status)
- Univariable logistic regression for all predictors
- Multivariable logistic regression — three nested models (Basic, Clinical, Extended)
- Survey-weighted logistic regression (`svyglm`) — primary analysis
- Biomarker-confirmed outcome sensitivity analysis (HbA1c ≥ 6.5% or fasting glucose ≥ 126 mg/dL)
- Model diagnostics: VIF (multicollinearity), Hosmer–Lemeshow test (calibration), AUC/ROC curve (discrimination)

**Key Findings**
- Unweighted diabetes prevalence: 16.2%; survey-weighted nationally representative estimate: 11.7%
- **Hypertension:** OR 2.51 (95% CI 2.06–3.07, p < 0.001) unweighted; OR 2.97 (95% CI 2.32–3.81) weighted — strongest clinical predictor
- **Age:** OR 1.06 per year (95% CI 1.05–1.07, p < 0.001)
- **BMI:** OR 1.08 per unit (95% CI 1.06–1.09, p < 0.001)
- **Non-Hispanic Asian vs. White:** OR 2.52 (95% CI 1.84–3.46, p < 0.001) — elevated independent of BMI
- **Mexican American vs. White:** OR 2.00 (95% CI 1.46–2.74, p < 0.001)
- **Female sex:** OR 0.64 (95% CI 0.53–0.78, p < 0.001) — lower odds than male
- **Education < 9th grade vs. College+:** OR 1.79 (95% CI 1.21–2.64, p = 0.003)
- Smoking and income ratio were not independently significant after full adjustment
- Model AUC = 0.812 (95% CI 0.796–0.828); Hosmer–Lemeshow p = 0.161
- Findings consistent across all model specifications and between self-reported and biomarker-confirmed outcomes

**Tools:** R, `nhanesA`, `tidyverse`, `survey`, `gtsummary`, `broom`, `pROC`, `car`, `ResourceSelection`

📁 [`01-rwe-diabetes-risk-factors/`](./01-rwe-diabetes-risk-factors/)

---

### 2. Survival Analysis: Predictors of Overall Survival in Advanced Lung Cancer

**Objective:** Identify clinical and demographic predictors of overall survival in patients with advanced inoperable lung cancer using a randomised clinical trial dataset.

**Dataset:** Veterans' Administration Lung Cancer Trial — Kalbfleisch & Prentice (1980); `veteran` dataset in R `survival` package — n = 137, 128 deaths (93.4% event rate)

**Methods**
- Kaplan–Meier survival estimation with numbers-at-risk tables
- Log-rank tests (treatment, performance status, cell type, prior therapy)
- Cox proportional hazards regression — three nested models (Basic, Clinical, Full)
- Model specification sensitivity analysis
- Adjusted survival curves with covariates fixed at median/reference values
- Proportional hazards assumption testing via Schoenfeld residuals (`cox.zph`)
- Stratified Cox model as remedy for PH violations (Karnofsky score and cell type)
- Model discrimination via concordance statistic (C-index)

**Key Findings**
- Median overall survival: 80 days (95% CI: 52–105), reflecting the aggressive nature of advanced lung cancer
- **Karnofsky performance score:** HR 0.97 per unit (95% CI 0.96–0.98, p < 0.001) — strongest independent predictor; each unit increase associated with 3% lower hazard of death
- **Adenocarcinoma vs. Squamous:** HR 3.31 (95% CI 1.83–5.96, p < 0.001)
- **Small Cell vs. Squamous:** HR 2.37 (95% CI 1.38–4.06, p = 0.002)
- **Treatment (Test vs. Standard):** HR 1.34 (95% CI 0.89–2.02, p = 0.156) — no significant survival benefit in either unadjusted (log-rank p = 0.928) or adjusted analysis
- Age, time since diagnosis, and prior therapy were not independently associated with survival
- Proportional hazards assumption violated for Karnofsky score (p < 0.001) and cell type (p = 0.002); stratified model confirmed the treatment finding (HR 1.09, p = 0.701) and resolved the violation (GLOBAL p = 0.153)
- C-index: Basic 0.514 → Clinical 0.738 → Full 0.736; adding Karnofsky and cell type accounted for nearly all model discrimination

**Tools:** R, `survival`, `tidyverse`, `gtsummary`, `broom`, `cowplot`, `ggplot2`, `admiral`, `rtables`, `tern`

📁 [`02-survival-analysis-clinical-outcomes/`](./02-survival-analysis-clinical-outcomes/)

---

### 3. Bayesian Statistical Modelling: Low Birth Weight Risk Factors

**Objective:** Implement Bayesian logistic regression using a Metropolis-Hastings MCMC sampler built entirely from scratch to estimate posterior distributions of odds ratios for maternal risk factors associated with low birth weight.

**Dataset:** Baystate Medical Center, Springfield MA (1986) — `MASS::birthwt`; n = 189 singleton births, 59 low birth weight cases (31.2%), no missing data

**Methods**
- Bayesian logistic regression via Metropolis-Hastings MCMC (built from scratch in base R — no `rstanarm`, `brms`, or `rjags`)
- Normal(0, 2.5²) weakly informative prior on all coefficients
- 40,000 MCMC iterations, 10,000 burn-in, 30,000 post-burn-in samples retained
- Posterior summary: median OR, 95% credible interval, P(OR > 1)
- Frequentist logistic regression as a validation benchmark
- Prior sensitivity analysis across three prior scales (σ = 1.5, 2.5, 5.0)
- Posterior predictive check for model fit assessment
- MCMC diagnostics: trace plots, acceptance rate, posterior density plots

**Key Findings**
- MCMC acceptance rate: 70.0%; trace plots confirm stationarity and good chain mixing
- **Hypertension:** posterior OR 6.09 (95% CrI 1.65–25.18); P(OR > 1) = 99.5% — strongest predictor; wide CrI reflects small cell count (n = 12)
- **Previous preterm labour:** OR 3.65 (95% CrI 1.55–9.61); P(OR > 1) = 99.9% — most certain finding
- **Black vs. White:** OR 3.13 (95% CrI 1.20–9.21); P(OR > 1) = 99.1%
- **Smoking during pregnancy:** OR 2.16 (95% CrI 1.04–4.74); P(OR > 1) = 98.1%
- **Maternal weight:** OR 0.62 (95% CrI 0.41–0.94); P(OR > 1) = 1.1% — only predictor with credible protective effect
- Age, other race, and uterine irritability showed elevated posterior probabilities (92–97%) but credible intervals crossed OR = 1
- Bayesian and frequentist estimates consistent in direction and magnitude across all predictors
- Findings robust across all three prior scales; posterior predictive check: observed = 59, simulated mean = 59.4 (95% PI: 44–75)

**Tools:** R, `MASS`, `tidyverse`, `gtsummary`, `broom`, `ggplot2`

📁 [`03-bayesian-statistical-modelling/`](./03-bayesian-statistical-modelling/)

---

### 4. End-to-End Prognostic Model Validation and Real-World Treatment-Effect Analysis: Node-Positive Breast Cancer

**Objective:** Run a complete study workflow on public data: rebuild a published Cox prognostic model for recurrence-free survival in a hospital tumour bank cohort, validate it externally in a clinical trial cohort, test whether the progesterone receptor adds prediction beyond the oestrogen receptor, and estimate the association of hormonal therapy with recurrence-free survival in routine-care data (real-world evidence module with target trial emulation).

**Dataset:** Rotterdam tumour bank (development, n = 1,546 node-positive patients, 965 events) and German Breast Cancer Study Group trial (validation, n = 686, 299 events); `rotterdam` and `gbsg` in the R `survival` package — Royston & Altman (2013)

**Workflow and documents:** data source feasibility assessment, study protocol, statistical analysis plan (committed before any outcome model was run), analysis data specification, ADaM-style datasets (ADSL, ADTTE), analysis in R, independent quality control in Python, study report, TRIPOD checklist mapping, traceability matrix and deviation log

**Methods**
- Cox proportional hazards model with fractional polynomial age, tumour size, nodal count, ER and hormonal therapy
- Reproduction of the published coefficients and bootstrap optimism correction
- External validation: calibration slope, Harrell's C, Royston–Sauerbrei D and R²_D, risk-group Kaplan–Meier curves, observed versus predicted 5-year survival
- Biomarker increment (ER, PgR): likelihood-ratio tests and paired-bootstrap change in C
- Pre-specified sensitivity analyses (follow-up cut, endpoint definition, functional form); proportional hazards diagnostics
- Real-world evidence module: target trial specification, propensity score, IPTW and overlap weighting, balance diagnostics, E-value, benchmark against trial data (protocol and SAP amendments committed before the analysis)
- Independent re-computation of key results in Python (programme QC)
- ADTTE re-derived with pharmaverse `admiral` (identical for all 3,668 subjects); tables and Kaplan–Meier figure in clinical-reporting layout with `rtables` and `tern`

**Key Findings**
- All 8 development coefficients matched the published values to two decimals
- Calibration slope 0.97 (95% CI 0.76–1.19); observed 5-year recurrence-free survival 49.2% versus 47.1% predicted
- Harrell's C 0.658 (95% CI 0.627–0.689); D 0.84; R²_D 0.145
- Four risk groups separated clearly: observed 5-year RFS 67.9%, 58.6%, 37.9% and 9.8%; HR 6.2 (95% CI 3.9–10.0) highest vs. lowest
- **PgR** raised validation C by 0.016 (bootstrap 95% CI 0.011–0.022); **ER** added 0.001 (−0.002 to 0.005)
- Hormonal therapy HR 0.71 (95% CI 0.60–0.83) in the tumour bank and 0.67 (95% CI 0.52–0.86) in the trial data
- Proportional hazards did not hold for nodal count and ER in the development data (reported as a limitation)
- RWE: the pre-specified IPTW analysis failed its balance criterion (positivity violation; documented in a SAP amendment); the designated overlap-weighted analysis balanced all covariates: hormonal therapy HR 0.68 (95% CI 0.56–0.84), weighted 5-year RFS 50.0% vs 36.7%, E-value 1.92
- R and Python results agreed within tolerance for all 10 prognostic-model and all 11 RWE quality-control quantities

**Tools:** R, `survival`, `ggplot2`, pharmaverse (`admiral`, `rtables`, `tern`); Python (`statsmodels`, `lifelines`) for QC. Run everything with `Rscript run_all.R`.

📁 [`04-breast-cancer-prognostic-model-validation/`](./04-breast-cancer-prognostic-model-validation/)

*Independent methodological study on public data; the documents follow sponsor-document structure and are not a regulatory submission.*

---

## Tools and Methods Summary

| Method | Project |
|---|---|
| Survey-weighted regression (`svyglm`) | Project 1 |
| Logistic regression (univariable and multivariable) | Projects 1 and 3 |
| Bayesian logistic regression (MH-MCMC from scratch) | Project 3 |
| AUC / ROC curve | Project 1 |
| Hosmer–Lemeshow calibration test | Project 1 |
| VIF multicollinearity diagnostics | Project 1 |
| Kaplan–Meier survival estimation | Projects 2 and 4 |
| Log-rank test | Project 2 |
| Cox proportional hazards regression | Projects 2 and 4 |
| Proportional hazards diagnostics (`cox.zph`) | Projects 2 and 4 |
| Stratified Cox model | Project 2 |
| Concordance statistic (C-index) | Projects 2 and 4 |
| Fractional polynomial Cox model; reproduction of a published model | Project 4 |
| External validation: calibration slope, D / R²_D, risk groups | Project 4 |
| Bootstrap optimism correction and bootstrap confidence intervals | Project 4 |
| Biomarker incremental value (likelihood-ratio test, change in C) | Project 4 |
| Data source feasibility assessment, protocol, SAP, ADaM-style datasets, study report | Project 4 |
| Independent programme QC (R vs. Python), TRIPOD mapping, traceability | Project 4 |
| Target trial emulation, propensity score weighting (IPTW, overlap), balance diagnostics, E-value | Project 4 |
| CDISC-style ADaM derivation with `admiral`; tables with `rtables` / `tern` | Project 4 |
| Prior sensitivity analysis | Project 3 |
| Posterior predictive check | Project 3 |
| MCMC diagnostics (trace plots, acceptance rate) | Project 3 |
| Sensitivity analysis (multiple model specifications) | Projects 1, 2, 3, and 4 |

**Languages:** R, Python (quality control)

**Key packages:** `survival`, `survey`, `nhanesA`, `MASS`, `tidyverse`, `gtsummary`, `broom`, `pROC`, `car`, `ResourceSelection`, `cowplot`, `ggplot2`, `admiral`, `rtables`, `tern`
