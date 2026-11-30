# 03_Statistical_Analysis.R
# Implements PV-BC-01-SAP v1.0 (committed before this script was run).
# Run from the project folder:  Rscript scripts/03_Statistical_Analysis.R
suppressMessages({library(survival); library(ggplot2)})
set.seed(20261130)
dir.create("outputs", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)
adsl  <- read.csv("data/adam/ADSL.csv",  stringsAsFactors = FALSE)
adtte <- read.csv("data/adam/ADTTE.csv", stringsAsFactors = FALSE)
d <- merge(adsl, adtte, by = c("STUDYID", "USUBJID"))
H5 <- 1826                                  # 5 years, days (SAP 6.3)
B_BOOT <- 1000                              # SAP 6.3 / 6.4
rnd <- function(x, k = 3) round(x, k)

# ---------------- covariate coding (SAP section 4) ----------------
code <- function(x, nodes_form = "invsqrt") {
  x$age1 <- (x$AGE / 100)^3
  x$age2 <- (x$AGE / 100)^3 * log(x$AGE / 100)
  x$meno <- as.numeric(x$MENOPFL == "Y")
  x$size2 <- as.numeric(x$TUMSIZE == "20-50")
  x$size3 <- as.numeric(x$TUMSIZE == ">50")
  x$nodes_t <- if (nodes_form == "invsqrt") 1 / sqrt(x$NODES) else log(x$NODES)
  x$er_k <- x$ER / 1000
  x$horm <- as.numeric(x$HORMFL == "Y")
  x$pgr_l <- log2(x$PGR + 1)
  x
}
set_endpoint <- function(x, which = "primary") {
  if (which == "primary")  { x$T_ <- x$AVAL;         x$E_ <- 1 - x$CNSR }
  if (which == "S1")       { x$T_ <- x$AVAL_UNTRUNC; x$E_ <- 1 - x$CNSR_UNTRUNC }
  if (which == "S2")       { x$T_ <- pmin(x$AVAL, H5); x$E_ <- ifelse(x$AVAL > H5, 0, 1 - x$CNSR) }
  if (which == "S3")       { x$T_ <- x$AVAL_S3;      x$E_ <- 1 - x$CNSR_S3 }
  x
}
F0 <- Surv(T_, E_) ~ age1 + age2 + meno + size2 + size3 + nodes_t + er_k + horm
F1 <- Surv(T_, E_) ~ age1 + age2 + meno + size2 + size3 + nodes_t + horm
F2 <- Surv(T_, E_) ~ age1 + age2 + meno + size2 + size3 + nodes_t + er_k + horm + pgr_l

# ---------------- measures ----------------
cidx <- function(pi_, time, evt) {          # Harrell's C; higher PI = higher risk
  cc <- concordance(Surv(time, evt) ~ pi_, reverse = TRUE)
  c(C = unname(cc$concordance), se = sqrt(cc$var))
}
dstat <- function(pi_, time, evt) {         # Royston-Sauerbrei D, R2_D
  n <- length(pi_)
  z <- qnorm((rank(pi_) - 3/8) / (n + 1/4)) / sqrt(8 / base::pi)
  f <- coxph(Surv(time, evt) ~ z); D <- unname(coef(f))
  k2 <- 8 / base::pi; s2 <- base::pi^2 / 6
  c(D = D, se = sqrt(vcov(f)[1, 1]), R2D = (D^2 / k2) / (s2 + D^2 / k2))
}
base_surv_at <- function(fit, t) {          # Breslow baseline survival, centred covariates
  bh <- basehaz(fit, centered = TRUE); exp(-bh$hazard[max(which(bh$time <= t))])
}
km_at <- function(time, evt, t) {
  s <- summary(survfit(Surv(time, evt) ~ 1), times = t, extend = TRUE)
  c(S = s$surv, lo = s$lower, hi = s$upper)
}
validate <- function(pi_v, time, evt, B = 0) {
  f <- coxph(Surv(time, evt) ~ pi_v); sl <- unname(coef(f)); se <- sqrt(vcov(f)[1, 1])
  cc <- cidx(pi_v, time, evt); dd <- dstat(pi_v, time, evt)
  o <- data.frame(slope = sl, slope_lo = sl - 1.96 * se, slope_hi = sl + 1.96 * se,
                  C = cc["C"], C_lo = cc["C"] - 1.96 * cc["se"], C_hi = cc["C"] + 1.96 * cc["se"],
                  D = dd["D"], R2D = dd["R2D"], row.names = NULL)
  if (B > 0) {
    bs <- replicate(B, { ix <- sample(length(pi_v), replace = TRUE); dstat(pi_v[ix], time[ix], evt[ix])[c("D", "R2D")] })
    o$D_lo <- unname(quantile(bs["D", ], .025)); o$D_hi <- unname(quantile(bs["D", ], .975))
    o$R2D_lo <- unname(quantile(bs["R2D", ], .025)); o$R2D_hi <- unname(quantile(bs["R2D", ], .975))
  }
  o
}
contrast_hr <- function(fit, v, label) {     # HR and 95% CI for a linear contrast of coefficients
  b <- coef(fit)[names(v)]; V <- vcov(fit)[names(v), names(v)]
  est <- sum(v * b); se <- sqrt(as.numeric(t(v) %*% V %*% v))
  data.frame(Contrast = label, HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
}

# ================= datasets =================
dev <- set_endpoint(code(d[d$DEVFL == "Y", ])); val <- set_endpoint(code(d[d$VALFL == "Y", ]))
stopifnot(nrow(dev) == 1546, nrow(val) == 686, sum(dev$E_) == 965, sum(val$E_) == 299)

# ================= Table 1 =================
mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
med_iqr <- function(x) sprintf("%.0f (%.0f to %.0f)", median(x), quantile(x, .25), quantile(x, .75))
npct <- function(n, N) sprintf("%d (%.1f%%)", n, 100 * n / N)
rev_km_med <- function(time, evt) unname(summary(survfit(Surv(time, 1 - evt) ~ 1))$table["median"]) / 365.25
t1 <- function(x) {
  N <- nrow(x); km <- km_at(x$T_, x$E_, H5)
  c(N, npct(sum(x$E_), N), sprintf("%.1f", rev_km_med(x$T_, x$E_)),
    sprintf("%.1f (%.1f to %.1f)", 100 * km["S"], 100 * km["lo"], 100 * km["hi"]),
    mean_sd(x$AGE), med_iqr(x$AGE), npct(sum(x$MENOPFL == "Y"), N),
    npct(sum(x$TUMSIZE == "<=20"), N), npct(sum(x$TUMSIZE == "20-50"), N), npct(sum(x$TUMSIZE == ">50"), N),
    med_iqr(x$NODES), npct(sum(x$GRADE == 1), N), npct(sum(x$GRADE == 2), N), npct(sum(x$GRADE == 3), N),
    med_iqr(x$ER), med_iqr(x$PGR), npct(sum(x$HORMFL == "Y"), N))
}
T1 <- data.frame(Characteristic = c("Patients, n", "RFS events (84-month cut), n (%)", "Median follow-up, years (reverse KM)",
  "KM RFS at 5 years, % (95% CI)", "Age, years: mean (SD)", "Age, years: median (IQR)", "Postmenopausal, n (%)",
  "Tumour size <=20 mm, n (%)", "Tumour size 20-50 mm, n (%)", "Tumour size >50 mm, n (%)", "Positive nodes: median (IQR)",
  "Grade 1, n (%)", "Grade 2, n (%)", "Grade 3, n (%)", "ER, fmol/l: median (IQR)", "PgR, fmol/l: median (IQR)",
  "Hormonal therapy, n (%)"),
  Development = t1(dev), Validation = t1(val))
names(T1)[2:3] <- c("Development (Rotterdam, node-positive)", "Validation (GBSG)")
write.csv(T1, "outputs/Table_1_Baseline_Characteristics.csv", row.names = FALSE)

# ================= Development: M0, reproduction (O1) =================
m0 <- coxph(F0, data = dev, ties = "breslow")
terms <- c("age1", "age2", "meno", "size2", "size3", "nodes_t", "er_k", "horm")
pub <- c(1.07, 9.13, 0.46, 0.23, 0.54, -1.74, -0.34, -0.35); names(pub) <- terms
est <- coef(m0)[terms]
T2 <- data.frame(Term = c("Age FP1 ((age/100)^3)", "Age FP2 ((age/100)^3 x log(age/100))", "Postmenopausal",
                          "Size 20-50 vs <=20", "Size >50 vs <=20", "1/sqrt(nodes)", "ER/1000", "Hormonal therapy"),
  Estimate = rnd(est), SE = rnd(sqrt(diag(vcov(m0)))[terms]), HR = rnd(exp(est)), Published = pub,
  Difference = round(round(est, 2) - pub, 2),
  Reproduced = ifelse(abs(round(est, 2) - pub) <= 0.0101, "Yes", "No"), row.names = NULL)
write.csv(T2, "outputs/Table_2_Model_Coefficients_vs_Published.csv", row.names = FALSE)

pi_dev <- predict(m0, type = "lp"); pi_val <- predict(m0, newdata = val, type = "lp")   # centred at DEV means
S0_5 <- base_surv_at(m0, H5)

# internal validation: bootstrap optimism, B = 200
c_app <- cidx(pi_dev, dev$T_, dev$E_)["C"]
opt <- replicate(200, {
  b <- dev[sample(nrow(dev), replace = TRUE), ]; fb <- coxph(F0, data = b, ties = "breslow")
  cidx(predict(fb, newdata = b, type = "lp"), b$T_, b$E_)["C"] - cidx(predict(fb, newdata = dev, type = "lp"), dev$T_, dev$E_)["C"]
})
internal <- data.frame(C_apparent = rnd(c_app), optimism = rnd(mean(opt)), C_optimism_corrected = rnd(c_app - mean(opt)))
write.csv(internal, "outputs/SUPP_Internal_Validation_Dev.csv", row.names = FALSE)

# ================= External validation (O2) =================
v0 <- validate(pi_val, val$T_, val$E_, B = B_BOOT)
T3 <- data.frame(Measure = c("Calibration slope (target 1)", "Harrell's C", "D (Royston-Sauerbrei)", "R2_D"),
  Estimate = rnd(c(v0$slope, v0$C, v0$D, v0$R2D)),
  CI_lower = rnd(c(v0$slope_lo, v0$C_lo, v0$D_lo, v0$R2D_lo)), CI_upper = rnd(c(v0$slope_hi, v0$C_hi, v0$D_hi, v0$R2D_hi)),
  CI_method = c("Wald", "Wald", "Bootstrap (B=1000)", "Bootstrap (B=1000)"))
write.csv(T3, "outputs/Table_3_External_Validation_Performance.csv", row.names = FALSE)

cuts <- quantile(pi_dev, c(.16, .5, .84))
glab <- c("1 (lowest)", "2", "3", "4 (highest)")
grp <- function(p) cut(p, c(-Inf, cuts, Inf), labels = glab)
val$grp <- grp(pi_val); dev$grp <- grp(pi_dev)
val$pred5 <- S0_5^exp(pi_val); dev$pred5 <- S0_5^exp(pi_dev)
rg_row <- function(s, lab) { km <- km_at(s$T_, s$E_, H5)
  data.frame(Risk_group = lab, n = nrow(s), events = sum(s$E_), Observed_RFS_5y_pct = rnd(100 * km["S"], 1),
             Obs_lo = rnd(100 * km["lo"], 1), Obs_hi = rnd(100 * km["hi"], 1), Predicted_RFS_5y_pct = rnd(100 * mean(s$pred5), 1), row.names = NULL) }
T4 <- rbind(do.call(rbind, lapply(glab, function(g) rg_row(val[val$grp == g, ], g))), rg_row(val, "All"))
T4$Dev_n <- c(as.numeric(table(dev$grp)), nrow(dev))
write.csv(T4, "outputs/Table_4a_Risk_Groups_5y_Calibration.csv", row.names = FALSE)
cox_g <- coxph(Surv(T_, E_) ~ grp, data = val)
lr_g <- survdiff(Surv(T_, E_) ~ grp, data = val)
hr_g <- data.frame(Risk_group = glab[-1], HR_vs_lowest = rnd(exp(coef(cox_g))), lo = rnd(exp(confint(cox_g)[, 1])), hi = rnd(exp(confint(cox_g)[, 2])))
write.csv(hr_g, "outputs/Table_4b_Risk_Group_Hazard_Ratios.csv", row.names = FALSE)
writeLines(sprintf("Log-rank test across 4 risk groups (VAL): chi-square = %.2f, df = 3, p %s", lr_g$chisq, ifelse(1 - pchisq(lr_g$chisq, 3) < 1e-4, "< 0.0001", sprintf("= %.4f", 1 - pchisq(lr_g$chisq, 3)))),
           "outputs/SUPP_Logrank_Risk_Groups.txt")
ph_dev <- cox.zph(m0); ph_val <- cox.zph(coxph(Surv(T_, E_) ~ pi_val, data = val))
write.csv(data.frame(Term = rownames(ph_dev$table), round(ph_dev$table, 3)), "outputs/SUPP_PH_Test_Dev_M0.csv", row.names = FALSE)
write.csv(data.frame(Term = rownames(ph_val$table), round(ph_val$table, 3)), "outputs/SUPP_PH_Test_Val_PI.csv", row.names = FALSE)
write.csv(data.frame(USUBJID = val$USUBJID, PI = rnd(pi_val, 4), Risk_group = val$grp, Pred_RFS_5y = rnd(val$pred5, 4)),
          "outputs/SUPP_Validation_Predictions.csv", row.names = FALSE)

# ================= PgR increment (O3) =================
m1 <- coxph(F1, data = dev, ties = "breslow"); m2 <- coxph(F2, data = dev, ties = "breslow")
lr <- function(a, b) { x <- anova(a, b); c(chisq = x$Chisq[2], df = x$Df[2], p = x[["Pr(>|Chi|)"]][2]) }
lr_er  <- lr(m1, m0); lr_pgr <- lr(m0, m2)
p1 <- predict(m1, newdata = val, type = "lp"); p2 <- predict(m2, newdata = val, type = "lp")
cC <- function(pp, ix = seq_len(nrow(val))) unname(cidx(pp[ix], val$T_[ix], val$E_[ix])["C"])
cs <- c(M1 = cC(p1), M0 = cC(pi_val), M2 = cC(p2))
bs <- replicate(B_BOOT, { ix <- sample(nrow(val), replace = TRUE); c(d_er = cC(pi_val, ix) - cC(p1, ix), d_pgr = cC(p2, ix) - cC(pi_val, ix)) })
T5 <- data.frame(Comparison = c("M0 (adds ER) vs M1 (no receptors)", "M2 (adds PgR) vs M0"),
  DEV_LR_chisq = rnd(c(lr_er["chisq"], lr_pgr["chisq"]), 2), DEV_df = c(lr_er["df"], lr_pgr["df"]),
  DEV_p = signif(c(lr_er["p"], lr_pgr["p"]), 3),
  VAL_C_without = rnd(c(cs["M1"], cs["M0"])), VAL_C_with = rnd(c(cs["M0"], cs["M2"])),
  VAL_deltaC = rnd(c(cs["M0"] - cs["M1"], cs["M2"] - cs["M0"]), 4),
  deltaC_lo = rnd(c(quantile(bs["d_er", ], .025), quantile(bs["d_pgr", ], .025)), 4),
  deltaC_hi = rnd(c(quantile(bs["d_er", ], .975), quantile(bs["d_pgr", ], .975)), 4), row.names = NULL)
write.csv(T5, "outputs/Table_5_Biomarker_Model_Comparison.csv", row.names = FALSE)
write.csv(data.frame(Term = names(coef(m2)), Estimate = rnd(coef(m2)), SE = rnd(sqrt(diag(vcov(m2))))), "outputs/SUPP_M2_Coefficients_Dev.csv", row.names = FALSE)

# ================= Hormonal therapy (O4) =================
m0_val <- coxph(F0, data = val, ties = "breslow")
hr_h <- function(m, nm) { ci <- exp(confint(m)["horm", ]); data.frame(Dataset = nm, HR = rnd(exp(coef(m)["horm"])), lo = rnd(ci[1]), hi = rnd(ci[2]), row.names = NULL) }
T6 <- rbind(hr_h(m0, "Development (Rotterdam)"), hr_h(m0_val, "Validation (GBSG, refitted)"))
write.csv(T6, "outputs/Table_6_Hormonal_Therapy_HR.csv", row.names = FALSE)

# ================= Sensitivity analyses (S1 to S4) =================
sens <- function(lab, ep, nodes_form = "invsqrt", dev_ep = ep) {
  dv <- set_endpoint(code(d[d$DEVFL == "Y", ], nodes_form), dev_ep); vl <- set_endpoint(code(d[d$VALFL == "Y", ], nodes_form), ep)
  m <- coxph(F0, data = dv, ties = "breslow"); v <- validate(predict(m, newdata = vl, type = "lp"), vl$T_, vl$E_)
  data.frame(Analysis = lab, DEV_n = nrow(dv), DEV_events = sum(dv$E_), VAL_events = sum(vl$E_),
             slope = rnd(v$slope), slope_lo = rnd(v$slope_lo), slope_hi = rnd(v$slope_hi), C = rnd(v$C), C_lo = rnd(v$C_lo), C_hi = rnd(v$C_hi))
}
T7 <- rbind(sens("Primary (84-month cut)", "primary"),
  sens("S1: no administrative censoring", "S1"),
  sens("S2: censoring at 5 years", "S2"),
  sens("S3: DEV late deaths censored at recurrence censoring time", "primary", dev_ep = "S3"),
  sens("S4: log(nodes) instead of 1/sqrt(nodes)", "primary", nodes_form = "log"))
write.csv(T7, "outputs/Table_7_Sensitivity_Analyses.csv", row.names = FALSE)

# ================= Figures =================
theme_set(theme_minimal(base_size = 12))
pal <- c("#2b6cb0", "#38a169", "#d69e2e", "#c53030")
# Figure 1: flow
nR <- sum(d$SRCDATA == "ROTTERDAM"); nG <- sum(d$SRCDATA == "GBSG")
bx <- data.frame(x = c(1, 1, 3, 3), y = c(3, 1.2, 3, 1.2),
  lab = c(sprintf("Rotterdam tumour bank\nn = %s", format(nR, big.mark = ",")),
          sprintf("Development set (nodes >= 1)\nn = %s, RFS events = %d", format(nrow(dev), big.mark = ","), sum(dev$E_)),
          sprintf("GBSG trial data (complete data)\nn = %d", nG),
          sprintf("Validation set\nn = %d, RFS events = %d", nrow(val), sum(val$E_))))
p1f <- ggplot(bx) + geom_label(aes(x, y, label = lab), size = 3.6, label.padding = unit(0.6, "lines"), fill = "#edf2f7") +
  annotate("segment", x = 1, xend = 1, y = 2.6, yend = 1.7, arrow = arrow(length = unit(0.2, "cm"))) +
  annotate("segment", x = 3, xend = 3, y = 2.6, yend = 1.7, arrow = arrow(length = unit(0.2, "cm"))) +
  annotate("text", x = 1.02, y = 2.15, hjust = 0, size = 3.3, label = sprintf("excluded: node-negative (n = %d)", nR - nrow(dev))) +
  annotate("text", x = 3.02, y = 2.15, hjust = 0, size = 3.3, label = "excluded: none") +
  xlim(0, 4.5) + ylim(0.7, 3.5) + theme_void() + labs(title = "Figure 1. Cohort flow")
ggsave("figures/Figure_1_Cohort_Flow.png", p1f, width = 9, height = 4, dpi = 200, bg = "white")
# Figure 2: KM by risk group in VAL
sf <- survfit(Surv(T_, E_) ~ grp, data = val)
kd <- data.frame(time = sf$time / 365.25, surv = sf$surv, grp = rep(glab, sf$strata))
kd <- rbind(kd, data.frame(time = 0, surv = 1, grp = glab))
p2f <- ggplot(kd, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.9) + scale_colour_manual(values = pal, name = "Risk group\n(DEV PI quantiles)") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) + scale_x_continuous(breaks = 0:7) +
  labs(title = "Figure 2. Recurrence-free survival by risk group, validation set (GBSG)", x = "Years since surgery", y = "RFS")
ggsave("figures/Figure_2_KM_Risk_Groups_Validation.png", p2f, width = 8, height = 5, dpi = 200, bg = "white")
# Figure 3: calibration
cal <- T4[T4$Risk_group != "All", ]
p3f <- ggplot(cal, aes(Predicted_RFS_5y_pct, Observed_RFS_5y_pct)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(ymin = Obs_lo, ymax = Obs_hi), width = 1, colour = "#2b6cb0") + geom_point(size = 3, colour = "#2b6cb0") +
  geom_text(aes(label = Risk_group), nudge_x = 3, nudge_y = -4, size = 3.2, hjust = 0) + coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(title = "Figure 3. Calibration at 5 years, validation set", subtitle = "Dashed line = perfect calibration\nBars = 95% CI of the Kaplan-Meier estimate",
       x = "Predicted 5-year RFS (%)", y = "Observed 5-year RFS (%)")
ggsave("figures/Figure_3_Calibration_5y.png", p3f, width = 6.5, height = 6, dpi = 200, bg = "white")
# Figure 4: forest plot
cv <- function(fit) rbind(
  contrast_hr(fit, c(meno = 1), "Postmenopausal vs premenopausal"),
  contrast_hr(fit, c(size2 = 1), "Size 20-50 vs <=20 mm"), contrast_hr(fit, c(size3 = 1), "Size >50 vs <=20 mm"),
  contrast_hr(fit, c(nodes_t = 1/2 - 1), "4 vs 1 positive nodes"),
  contrast_hr(fit, c(nodes_t = 1/sqrt(10) - 1), "10 vs 1 positive nodes"),
  contrast_hr(fit, c(er_k = 0.1), "ER +100 fmol/l"),
  contrast_hr(fit, c(age1 = .65^3 - .5^3, age2 = .65^3 * log(.65) - .5^3 * log(.5)), "Age 65 vs 50 years"),
  contrast_hr(fit, c(horm = 1), "Hormonal therapy"))
fd <- rbind(cbind(cv(m0), Dataset = "Development (Rotterdam)"), cbind(cv(m0_val), Dataset = "Validation (GBSG, refitted)"))
fd$Contrast <- factor(fd$Contrast, levels = rev(unique(fd$Contrast)))
write.csv(transform(fd, HR = rnd(HR), lo = rnd(lo), hi = rnd(hi)), "outputs/Table_8_Forest_Plot_Data.csv", row.names = FALSE)
p4f <- ggplot(fd, aes(HR, Contrast, colour = Dataset, shape = Dataset)) + geom_vline(xintercept = 1, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.5) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("#2b6cb0", "#c53030")) +
  labs(title = "Figure 4. Hazard ratios for recurrence or death",
  subtitle = "Model M0 refitted in each dataset", x = "Hazard ratio (log scale), 95% CI", y = NULL)
ggsave("figures/Figure_4_Forest_Plot.png", p4f, width = 9, height = 5.5, dpi = 200, bg = "white")
# Figure 5: PI distribution
pd <- rbind(data.frame(PI = pi_dev, Dataset = "Development (Rotterdam)"), data.frame(PI = pi_val, Dataset = "Validation (GBSG)"))
p5f <- ggplot(pd, aes(PI, fill = Dataset)) + geom_density(alpha = 0.45, colour = NA) + scale_fill_manual(values = c("#2b6cb0", "#c53030")) +
  geom_vline(xintercept = cuts, linetype = 3) + labs(title = "Figure 5. Prognostic index distribution", subtitle = "Dotted lines = risk-group cut points (DEV 16th, 50th, 84th percentiles)",
  x = "Prognostic index (centred at development mean)", y = "Density")
ggsave("figures/Figure_5_Prognostic_Index_Distribution.png", p5f, width = 8, height = 4.5, dpi = 200, bg = "white")

writeLines(c(capture.output(sessionInfo()), "", paste("survival package:", as.character(packageVersion("survival")))), "outputs/QC_Session_Info.txt")
cat("DONE\n"); print(T2); print(T3); print(T4); print(hr_g); print(T5); print(T6); print(T7); print(internal); print(T1)
