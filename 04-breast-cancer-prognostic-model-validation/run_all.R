# run_all.R -- runs the whole PV-BC-01 analysis, start to finish.
#
# How to run (any of these):
#   * In RStudio: open this file and click "Source".
#   * In a terminal, from this folder:  Rscript run_all.R
#
# Needs R (>= 4.1) and the packages below (installed automatically if missing).
# No internet access is needed for the analysis: the public source data are in data/raw/.
# Runtime: about 1 to 2 minutes (bootstrap steps).

# ---- 1. Work from the project folder ------------------------------------------------
args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(f)) dirname(normalizePath(f)) else {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    dirname(rstudioapi::getSourceEditorContext()$path) else getwd() }
setwd(here)
stopifnot("Run this from the project folder (data/raw must exist)" = dir.exists("data/raw"))

# ---- 2. Packages ---------------------------------------------------------------------
need <- c("survival", "ggplot2")          # 'scales' is installed together with ggplot2
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")

# ---- 3. Run the steps in order ------------------------------------------------------
steps <- c("scripts/01_Feasibility_Data_Checks.R",   # data source feasibility (no outcome models)
           "scripts/02_Derive_ADaM_Datasets.R",               # ADSL / ADTTE with built-in checks
           "scripts/03_Statistical_Analysis.R",                  # all analyses in the SAP, tables and figures
           "scripts/07_RWE_Treatment_Effect.R")                  # real-world evidence module (SAP Amendment 1)
for (s in steps) { cat("\n==== Running", s, "====\n"); source(s, echo = FALSE) }
# ---- 4. Optional pharmaverse layer (needs R >= 4.4 and the packages admiral, rtables, tern, dplyr, htmltools)
pv <- c("admiral", "rtables", "tern", "dplyr", "htmltools")
if (getRversion() >= "4.4.0" && all(vapply(pv, requireNamespace, logical(1), quietly = TRUE))) {
  for (s in c("scripts/05_ADaM_Admiral_Derivation.R", "scripts/06_TLG_rtables_tern.R")) {
    cat("\n==== Running", s, "====\n"); source(s, echo = FALSE) }
} else cat("\nSkipped scripts 05 and 06 (pharmaverse layer). To run them: R >= 4.4 and",
           "install.packages(c('admiral', 'rtables', 'tern', 'dplyr', 'htmltools'))\n")
cat("\nAll steps finished. Tables: outputs/   Figures: figures/\n")
cat("Optional independent QC (needs Python): python3 scripts/04_QC_Double_Programming.py and python3 scripts/08_QC_RWE_Python.py\n")
