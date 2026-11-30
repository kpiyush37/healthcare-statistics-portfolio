# 07_RWE_Treatment_Effect.R  (PV-BC-01-SAP-A1 v1.0)
# Real-world evidence module: effect of hormonal therapy on RFS in the routine-care Rotterdam cohort
# (target trial emulation with propensity-score weighting), sensitivity analyses, E-value, GBSG benchmark.
# Version 1.1 of the SAP amendment: if the primary IPTW analysis fails the balance criterion (all |SMD| < 0.10),
# the overlap-weighted Cox model (R8) is the designated analysis.
# Base R + {survival} + {ggplot2}. Run from the project folder.
suppressPackageStartupMessages({ library(survival); library(ggplot2) })
set.seed(20261130); B_BOOT <- 1000; H5 <- 1826
rnd <- function(x, k = 3) round(x, k)

adsl <- read.csv("data/adam/ADSL.csv", stringsAsFactors = FALSE); adtte <- read.csv("data/adam/ADTTE.csv", stringsAsFactors = FALSE)
d <- merge(adsl, adtte[, c("USUBJID", "AVAL", "CNSR")], by = "USUBJID")
d$E <- as.integer(d$CNSR == 0); d$trt <- as.integer(d$HORMFL == "Y")
rwe <- d[d$DEVFL == "Y", ]; gb <- d[d$VALFL == "Y", ]
stopifnot(nrow(rwe) == 1546, nrow(gb) == 686, sum(rwe$E) == 965, sum(gb$E) == 299)

# ---- covariates in their pre-specified form (SAP-A1 section 3)
covs <- function(x, with_extra = TRUE) {
  o <- data.frame(age_c = (x$AGE - 55) / 10, meno = as.integer(x$MENOPFL == "Y"),
                  size2 = as.integer(x$TUMSIZE == "20-50"), size3 = as.integer(x$TUMSIZE == ">50"),
                  lognodes = log(x$NODES), er_l = log2(x$ER + 1), pgr_l = log2(x$PGR + 1))
  o$age_c2 <- o$age_c^2; o <- o[, c("age_c", "age_c2", "meno", "size2", "size3", "lognodes", "er_l", "pgr_l")]
  if (with_extra) { o$grade3 <- as.integer(x$GRADE == 3); o$chemo <- as.integer(x$CHEMOFL == "Y")
                    o$yr_c <- (x$SURGYR - 1988) / 5; o$yr_c2 <- o$yr_c^2 }
  o }
labs <- c(age_c = "Age, (years - 55) / 10", age_c2 = "Age, squared", meno = "Postmenopausal", size2 = "Tumour size 20-50 mm",
          size3 = "Tumour size > 50 mm", lognodes = "log(positive nodes)", er_l = "ER, log2(fmol/l + 1)", pgr_l = "PgR, log2(fmol/l + 1)",
          grade3 = "Grade 3 (vs 2)", chemo = "Chemotherapy", yr_c = "Surgery year, (year - 1988) / 5", yr_c2 = "Surgery year, squared")

# ---- propensity score, stabilised ATE weights, truncation
ps_weights <- function(x, trunc = TRUE) {
  X <- covs(x); X <- X[, vapply(X, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]   # drop constant columns in subsets
  f <- glm(x$trt ~ ., data = X, family = binomial()); ps <- fitted(f)
  pt <- mean(x$trt); w <- ifelse(x$trt == 1, pt / ps, (1 - pt) / (1 - ps))
  if (trunc) { q <- quantile(w, c(0.01, 0.99)); w <- pmin(pmax(w, q[1]), q[2]) }
  list(ps = ps, w = w, ow = ifelse(x$trt == 1, 1 - ps, ps), X = X) }

smd <- function(X, trt, w = NULL) {
  if (is.null(w)) w <- rep(1, length(trt))
  sapply(X, function(v) { m1 <- weighted.mean(v[trt == 1], w[trt == 1]); m0 <- weighted.mean(v[trt == 0], w[trt == 0])
    s <- sqrt((var(v[trt == 1]) + var(v[trt == 0])) / 2); if (s == 0) 0 else (m1 - m0) / s }) }
ess <- function(w) sum(w)^2 / sum(w^2)
bal <- function(x, X, w) { sm <- max(abs(smd(X, x$trt, w))); c(Max_abs_SMD = sm, ESS_treated = ess(w[x$trt == 1]), ESS_untreated = ess(w[x$trt == 0]), Balance_met = sm < 0.10) }

# ---- effect estimators
cox_w <- function(x, w, label) {
  f <- coxph(Surv(AVAL, E) ~ trt, data = x, weights = w, robust = TRUE, ties = "efron"); s <- summary(f)$coefficients
  data.frame(Analysis = label, N = nrow(x), N_treated = sum(x$trt), Events = sum(x$E),
             HR = exp(s[1, "coef"]), lo = exp(s[1, "coef"] - 1.96 * s[1, "robust se"]), hi = exp(s[1, "coef"] + 1.96 * s[1, "robust se"]),
             p = s[1, "Pr(>|z|)"], logHR = s[1, "coef"], se = s[1, "robust se"]) }
add_bal <- function(res, b) cbind(res, Max_abs_SMD = b[["Max_abs_SMD"]], ESS_treated = b[["ESS_treated"]], ESS_untreated = b[["ESS_untreated"]], Balance_met = ifelse(b[["Balance_met"]] == 1, "Yes", "No"))
iptw <- function(x, label, trunc = TRUE) { pw <- ps_weights(x, trunc); list(res = add_bal(cox_w(x, pw$w, label), bal(x, pw$X, pw$w)), pw = pw) }
km5 <- function(x, w) sapply(0:1, function(g) { i <- x$trt == g
  summary(survfit(Surv(AVAL, E) ~ 1, data = x[i, ], weights = w[i]), times = H5, extend = TRUE)$surv })

# ================= primary analysis =================
prim <- iptw(rwe, "Primary: IPTW Cox (truncated 1st/99th percentile)"); pw <- prim$pw
X <- pw$X
# Table 9: balance
t9 <- data.frame(Covariate = labs[names(X)],
  Mean_treated = sapply(X, function(v) mean(v[rwe$trt == 1])), Mean_untreated = sapply(X, function(v) mean(v[rwe$trt == 0])),
  SMD_unweighted = smd(X, rwe$trt), Wmean_treated = sapply(X, function(v) weighted.mean(v[rwe$trt == 1], pw$w[rwe$trt == 1])),
  Wmean_untreated = sapply(X, function(v) weighted.mean(v[rwe$trt == 0], pw$w[rwe$trt == 0])), SMD_weighted = smd(X, rwe$trt, pw$w),
  SMD_overlap = smd(X, rwe$trt, pw$ow))
rownames(t9) <- NULL; t9[-1] <- lapply(t9[-1], rnd)
write.csv(t9, "outputs/Table_9_RWE_Balance_SMD.csv", row.names = FALSE)
max_smd_w <- max(abs(t9$SMD_weighted)); max_smd_u <- max(abs(t9$SMD_unweighted)); max_smd_o <- max(abs(t9$SMD_overlap))
ess_t <- ess(pw$w[rwe$trt == 1]); ess_u <- ess(pw$w[rwe$trt == 0])
write.csv(data.frame(USUBJID = rwe$USUBJID, HORMFL = rwe$HORMFL, PS = rnd(pw$ps, 5), Weight_IPTW_truncated = rnd(pw$w, 5), Weight_overlap = rnd(pw$ow, 5)),
          "outputs/SUPP_RWE_Propensity_Weights.csv", row.names = FALSE)

# Table 10: effect estimates
na_bal <- function(r) cbind(r, Max_abs_SMD = NA, ESS_treated = NA, ESS_untreated = NA, Balance_met = "n/a")
r1 <- na_bal(cox_w(rwe, NULL, "R1: Crude Cox (no adjustment)"))
fm <- coxph(Surv(AVAL, E) ~ trt + ., data = cbind(trt = rwe$trt, covs(rwe)) |> transform(AVAL = rwe$AVAL, E = rwe$E), ties = "efron")
sm <- summary(fm)$coefficients
r2 <- data.frame(Analysis = "R2: Multivariable Cox (same covariates)", N = nrow(rwe), N_treated = sum(rwe$trt), Events = sum(rwe$E),
  HR = exp(sm["trt", "coef"]), lo = exp(sm["trt", "coef"] - 1.96 * sm["trt", "se(coef)"]), hi = exp(sm["trt", "coef"] + 1.96 * sm["trt", "se(coef)"]),
  p = sm["trt", "Pr(>|z|)"], logHR = sm["trt", "coef"], se = sm["trt", "se(coef)"]); r2 <- na_bal(r2)
r3 <- iptw(rwe, "R3: IPTW without truncation", trunc = FALSE)$res
keep4 <- pw$ps >= 0.05 & pw$ps <= 0.95
r4 <- iptw(rwe[keep4, ], "R4: IPTW, propensity score 0.05 to 0.95")$res
r5 <- iptw(rwe[rwe$CHEMOFL == "N", ], "R5: IPTW, patients without chemotherapy")$res
r6 <- iptw(rwe[rwe$SURGYR >= 1985, ], "R6: IPTW, surgery in 1985 or later")$res
r8 <- add_bal(cox_w(rwe, pw$ow, "R8: Overlap-weighted Cox"), bal(rwe, pw$X, pw$ow))
t10 <- rbind(prim$res, r1, r2, r3, r4, r5, r6, r8)
t10_out <- t10; t10_out[c("HR", "lo", "hi")] <- lapply(t10_out[c("HR", "lo", "hi")], rnd); t10_out$p <- signif(t10_out$p, 3); t10_out$Max_abs_SMD <- rnd(t10_out$Max_abs_SMD, 2); t10_out$ESS_treated <- round(t10_out$ESS_treated); t10_out$ESS_untreated <- round(t10_out$ESS_untreated)
write.csv(t10_out[, c("Analysis", "N", "N_treated", "Events", "HR", "lo", "hi", "p", "Max_abs_SMD", "ESS_treated", "ESS_untreated", "Balance_met")], "outputs/Table_10_RWE_Treatment_Effect.csv", row.names = FALSE)

des_is_primary <- max_smd_w < 0.10
des <- if (des_is_primary) prim$res else r8; des_w <- if (des_is_primary) pw$w else pw$ow
des_label <- if (des_is_primary) "primary IPTW" else "overlap-weighted (R8)"
cat("Designated analysis:", des_label, "\n")
# 5-year weighted KM with bootstrap CI (PS re-estimated in every resample)
s_prim <- km5(rwe, pw$w); s_ow <- km5(rwe, pw$ow); s_crude <- km5(rwe, rep(1, nrow(rwe)))
bs <- replicate(B_BOOT, { b <- rwe[sample(nrow(rwe), replace = TRUE), ]; q <- ps_weights(b); a1 <- km5(b, q$w); a2 <- km5(b, q$ow)
  c(a1, a1[2] - a1[1], a2, a2[2] - a2[1]) })
ci <- function(v) quantile(v, c(0.025, 0.975))
mk <- function(est, idx) data.frame(est = 100 * est, lo = 100 * sapply(idx, function(i) ci(bs[i, ])[1]), hi = 100 * sapply(idx, function(i) ci(bs[i, ])[2]))
m1 <- mk(c(s_prim, s_prim[2] - s_prim[1]), 1:3); m2 <- mk(c(s_ow, s_ow[2] - s_ow[1]), 4:6)
t10b <- data.frame(Quantity = c("5-year RFS, no hormonal therapy (%)", "5-year RFS, hormonal therapy (%)", "Difference, hormonal minus none (percentage points)"),
  Unadjusted = 100 * c(s_crude, s_crude[2] - s_crude[1]),
  IPTW = m1$est, IPTW_lo = m1$lo, IPTW_hi = m1$hi, Overlap = m2$est, Overlap_lo = m2$lo, Overlap_hi = m2$hi)
t10b[-1] <- lapply(t10b[-1], function(v) round(v, 1))
write.csv(t10b, "outputs/Table_10b_RWE_5y_RFS.csv", row.names = FALSE)

# Table 11: E-value and benchmark
rr_from_hr <- function(h) (1 - 0.5^sqrt(h)) / (1 - 0.5^sqrt(1 / h))
evalue <- function(h) { rr <- rr_from_hr(h); if (rr < 1) rr <- 1 / rr; rr + sqrt(rr * (rr - 1)) }
hp <- des; lim <- if (hp$HR < 1) hp$hi else hp$lo
ev_point <- evalue(hp$HR); ev_ci <- if ((hp$HR < 1 && hp$hi >= 1) || (hp$HR > 1 && hp$lo <= 1)) 1 else evalue(lim)
gbX <- covs(gb, with_extra = FALSE)
fg <- coxph(Surv(AVAL, E) ~ trt + ., data = cbind(trt = gb$trt, gbX) |> transform(AVAL = gb$AVAL, E = gb$E), ties = "efron")
sg <- summary(fg)$coefficients["trt", ]
g_hr <- exp(sg["coef"]); g_lo <- exp(sg["coef"] - 1.96 * sg["se(coef)"]); g_hi <- exp(sg["coef"] + 1.96 * sg["se(coef)"])
lr <- hp$logHR - sg["coef"]; lr_se <- sqrt(hp$se^2 + sg["se(coef)"]^2)
concordant <- (hp$HR < 1) == (g_hr < 1) && hp$HR >= g_lo && hp$HR <= g_hi
t11 <- data.frame(Item = c(paste0("Rotterdam hazard ratio, designated analysis: ", des_label, " (95% CI)"), "E-value, point estimate", "E-value, confidence limit closest to 1",
                           "GBSG hazard ratio, adjusted (95% CI)", "Ratio of hazard ratios, Rotterdam / GBSG (95% CI)",
                           "Concordant by the pre-specified rule (same direction and Rotterdam HR inside GBSG 95% CI)", "Balance criterion met by the primary IPTW analysis"),
  Value = c(sprintf("%.2f (%.2f to %.2f)", hp$HR, hp$lo, hp$hi), sprintf("%.2f", ev_point), sprintf("%.2f", ev_ci),
            sprintf("%.2f (%.2f to %.2f)", g_hr, g_lo, g_hi), sprintf("%.2f (%.2f to %.2f)", exp(lr), exp(lr - 1.96 * lr_se), exp(lr + 1.96 * lr_se)),
            ifelse(concordant, "Yes", "No"), ifelse(des_is_primary, "Yes", "No")))
write.csv(t11, "outputs/Table_11_RWE_EValue_and_Benchmark.csv", row.names = FALSE)

# ================= figures =================
cols <- c("No hormonal therapy" = "#4C78A8", "Hormonal therapy" = "#E45756")
tl <- function(g) factor(ifelse(g == 1, "Hormonal therapy", "No hormonal therapy"), levels = names(cols))
f6 <- ggplot(data.frame(PS = pw$ps, G = tl(rwe$trt)), aes(PS, fill = G, colour = G)) + geom_density(alpha = 0.35, adjust = 1.2) +
  scale_fill_manual(values = cols, name = NULL) + scale_colour_manual(values = cols, name = NULL) +
  labs(title = "Propensity score overlap", subtitle = sprintf("%.0f%% of untreated patients have a score below 0.05", 100 * mean(pw$ps[rwe$trt == 0] < 0.05)),
       x = "Propensity score for hormonal therapy", y = "Density") + theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/Figure_6_RWE_Propensity_Score_Overlap.png", f6, width = 8, height = 5, dpi = 200, bg = "white")
lp <- rbind(data.frame(Covariate = t9$Covariate, SMD = abs(t9$SMD_unweighted), Set = "Unweighted"),
            data.frame(Covariate = t9$Covariate, SMD = abs(t9$SMD_weighted), Set = "Weighted"))
lp$Covariate <- factor(lp$Covariate, levels = t9$Covariate[order(abs(t9$SMD_unweighted))])
lp <- rbind(lp, data.frame(Covariate = t9$Covariate, SMD = abs(t9$SMD_overlap), Set = "Overlap weights"))
lp$Set <- factor(lp$Set, c("Unweighted", "Weighted", "Overlap weights"), c("Unweighted", "IPTW (primary)", "Overlap weights"))
f7 <- ggplot(lp, aes(SMD, Covariate, colour = Set, shape = Set)) + geom_vline(xintercept = 0.1, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.5) + scale_colour_manual(values = c("Unweighted" = "#E45756", "IPTW (primary)" = "#4C78A8", "Overlap weights" = "#54A24B"), name = NULL) +
  scale_shape_manual(values = c("Unweighted" = 17, "IPTW (primary)" = 16, "Overlap weights" = 15), name = NULL) +
  labs(title = "Covariate balance before and after weighting", subtitle = "Absolute standardised mean difference; dashed line at 0.10", x = "Absolute SMD", y = NULL) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/Figure_7_RWE_Balance_Plot.png", f7, width = 8, height = 5.5, dpi = 200, bg = "white")
sf <- survfit(Surv(AVAL, E) ~ trt, data = rwe, weights = des_w)
sd5 <- if (des_is_primary) s_prim else s_ow
kd <- data.frame(t = sf$time / 365.25, s = sf$surv, G = tl(rep(0:1, sf$strata)))
kd <- rbind(kd, data.frame(t = 0, s = 1, G = tl(0)), data.frame(t = 0, s = 1, G = tl(1)))
f8 <- ggplot(kd, aes(t, s, colour = G)) + geom_step(linewidth = 0.9) + scale_colour_manual(values = cols, name = NULL) +
  coord_cartesian(xlim = c(0, 7), ylim = c(0, 1)) + scale_x_continuous(breaks = 0:7) +
  labs(title = paste0("Recurrence-free survival by hormonal therapy: ", des_label), subtitle = sprintf("Weighted 5-year RFS: %.1f%% treated, %.1f%% untreated",
       100 * sd5[2], 100 * sd5[1]), x = "Years since surgery", y = "Recurrence-free survival probability") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/Figure_8_RWE_Weighted_KM.png", f8, width = 8, height = 5, dpi = 200, bg = "white")

# ================= console summary =================
cat(sprintf("Balance: max |SMD| unweighted %.3f, IPTW %.3f, overlap %.3f; IPTW ESS treated %.0f, untreated %.0f\n", max_smd_u, max_smd_w, max_smd_o, ess_t, ess_u))
print(t10_out[, c("Analysis", "N", "HR", "lo", "hi", "p", "Max_abs_SMD", "ESS_treated", "Balance_met")], row.names = FALSE); print(t10b, row.names = FALSE); print(t11, row.names = FALSE)
write.csv(data.frame(Item = c("Max abs SMD unweighted", "Max abs SMD weighted", "ESS treated", "ESS untreated", "Weights truncated at", "Bootstrap B"),
  Value = c(rnd(max_smd_u), rnd(max_smd_w), round(ess_t), round(ess_u), "1st and 99th percentile", B_BOOT)), "outputs/SUPP_RWE_Diagnostics.csv", row.names = FALSE)
cat("RWE DONE\n")
