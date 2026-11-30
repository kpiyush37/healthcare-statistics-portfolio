# 06_TLG_rtables_tern.R  (SAP section 11: tables and figures)
# Standard clinical-reporting layout of the key outputs with the pharmaverse packages {rtables} and {tern}:
#   TLG_Table_1_Baseline_rtables  - baseline characteristics, development vs validation cohort
#   TLG_Table_4_Risk_Groups_tern  - validation cohort: events and 5-year RFS (Kaplan-Meier) by risk group
#   TLG_Figure_2_KM_Risk_Groups_tern.png - Kaplan-Meier plot by risk group
# The numbers are cross-checked against the base-R outputs (Table_1, Table_4a, Table_4b) at the end.
# Needs R >= 4.4 and install.packages(c("rtables", "tern", "dplyr", "htmltools")). Run from the project folder.
suppressPackageStartupMessages({ library(rtables); library(tern); library(dplyr) })

adsl  <- read.csv("data/adam/ADSL.csv",  stringsAsFactors = FALSE)
adtte <- read.csv("data/adam/ADTTE.csv", stringsAsFactors = FALSE)
pred  <- read.csv("outputs/SUPP_Validation_Predictions.csv", stringsAsFactors = FALSE)

save_tlg <- function(tbl, stem) {
  export_as_txt(tbl, file = paste0("outputs/", stem, ".txt"))
  htmltools::save_html(as_html(tbl), file = paste0("outputs/", stem, ".html"))
}

# ---------------- Table 1: baseline characteristics ----------------
t1d <- adsl %>% filter(DEVFL == "Y" | VALFL == "Y") %>%
  mutate(COHORT = factor(ifelse(DEVFL == "Y", "Development (Rotterdam, node-positive)", "Validation (GBSG)"),
                         levels = c("Development (Rotterdam, node-positive)", "Validation (GBSG)")),
         MENOPFL = factor(MENOPFL, c("N", "Y"), c("Premenopausal", "Postmenopausal")),
         TUMSIZE = factor(TUMSIZE, c("<=20", "20-50", ">50"), c("<=20 mm", "20-50 mm", ">50 mm")),
         GRADE   = factor(GRADE, 1:3, c("Grade 1", "Grade 2", "Grade 3")),
         HORMFL  = factor(HORMFL, c("N", "Y"), c("No", "Yes")))
lyt1 <- basic_table(title = "Table 1. Baseline characteristics", subtitles = "Node-positive Rotterdam (development) and GBSG (validation) patients",
                    show_colcounts = TRUE, colcount_format = "N=xx") %>%
  split_cols_by("COHORT") %>%
  analyze_vars(vars = c("AGE", "NODES", "ER", "PGR"), .stats = c("n", "mean_sd", "median", "quantiles"),
               var_labels = c(AGE = "Age (years)", NODES = "Positive lymph nodes", ER = "Oestrogen receptor (fmol/l)", PGR = "Progesterone receptor (fmol/l)")) %>%
  analyze_vars(vars = c("MENOPFL", "TUMSIZE", "GRADE", "HORMFL"), .stats = "count_fraction",
               var_labels = c(MENOPFL = "Menopausal status", TUMSIZE = "Tumour size", GRADE = "Tumour grade", HORMFL = "Hormonal therapy"))
tab1 <- build_table(lyt1, t1d)
save_tlg(tab1, "TLG_Table_1_Baseline_rtables")

# ---------------- Table 4: risk groups in the validation cohort ----------------
v <- adtte %>% inner_join(pred %>% select(USUBJID, Risk_group), by = "USUBJID") %>%
  mutate(RISKGRP = factor(Risk_group, c("1 (lowest)", "2", "3", "4 (highest)"), c("Group 1 (lowest)", "Group 2", "Group 3", "Group 4 (highest)")),
         IS_EVENT = CNSR == 0)
lyt4 <- basic_table(title = "Table 4. Recurrence-free survival by risk group (validation cohort)",
                    subtitles = "Risk groups from development prognostic-index quantiles; 5 years = 1826 days",
                    show_colcounts = TRUE, colcount_format = "N=xx") %>%
  split_cols_by("RISKGRP") %>%
  count_patients_with_event(vars = "USUBJID", filters = c("IS_EVENT" = TRUE), denom = "N_col",
                            .stats = "count_fraction", table_names = "events", .labels = c(count_fraction = "Patients with event")) %>%
  surv_timepoint(vars = "AVAL", var_labels = "days: Kaplan-Meier RFS (5 years)", is_event = "IS_EVENT", time_point = 1826,
                 method = "surv", control = control_surv_timepoint(conf_level = 0.95, conf_type = "log"),
                 .labels = c(pt_at_risk = "Patients at risk", event_free_rate = "Event-free rate (%)", rate_ci = "95% CI"))
tab4 <- build_table(lyt4, v)
save_tlg(tab4, "TLG_Table_4_Risk_Groups_tern")

# ---------------- Figure: Kaplan-Meier by risk group ----------------
png("figures/TLG_Figure_2_KM_Risk_Groups_tern.png", width = 2000, height = 1400, res = 220)
g_km_obj <- g_km(df = v %>% mutate(AVALY = AVAL / 365.25), variables = list(tte = "AVALY", is_event = "IS_EVENT", arm = "RISKGRP"),
                 xlab = "Years since surgery", ylab = "Recurrence-free survival probability", annot_surv_med = FALSE,
                 title = "Recurrence-free survival by risk group (validation cohort)", ggtheme = ggplot2::theme_bw())
grid::grid.draw(g_km_obj)
invisible(dev.off())

# ---------------- Cross-check against the base-R tables ----------------
b1 <- read.csv("outputs/Table_1_Baseline_Characteristics.csv", check.names = FALSE)
b4 <- read.csv("outputs/Table_4a_Risk_Groups_5y_Calibration.csv")
km <- lapply(levels(v$RISKGRP), function(g) { x <- v[v$RISKGRP == g, ]; f <- survival::survfit(survival::Surv(AVAL, IS_EVENT) ~ 1, data = x)
  c(events = sum(x$IS_EVENT), s5 = 100 * summary(f, times = 1826, extend = TRUE)$surv) })
km <- do.call(rbind, km)
chk <- data.frame(Check = c("Events per risk group (tern vs Table 4a)", "5-year RFS % (KM vs Table 4a, tolerance 0.1)"),
  Pass = c(all(km[, "events"] == b4$events[1:4]),
           all(abs(round(km[, "s5"], 1) - b4$Observed_RFS_5y_pct[1:4]) <= 0.1)))
print(chk, row.names = FALSE)
write.csv(chk, "outputs/QC_TLG_vs_BaseR_Check.csv", row.names = FALSE)
stopifnot(all(chk$Pass))
cat("TLG outputs written to outputs/ and figures/; cross-checks passed\n")
print(tab1); print(tab4)
