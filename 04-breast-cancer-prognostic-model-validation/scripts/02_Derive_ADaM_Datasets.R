# 02_Derive_ADaM_Datasets.R  (PV-BC-01-ADSPEC v1.0)
# Derives ADSL and ADTTE from the raw public files. No outcome models.
rot <- read.csv("data/raw/rotterdam.csv"); gb <- read.csv("data/raw/gbsg.csv")
CUT <- round(7 * 365.25)   # 2557 days
size_cat <- function(mm) as.character(cut(mm, c(0, 20, 50, Inf), c("<=20", "20-50", ">50")))

# ---- ADSL
r <- data.frame(STUDYID = "PV-BC-01", USUBJID = paste0("ROT-", rot$pid), SRCDATA = "ROTTERDAM",
  DEVFL = ifelse(rot$nodes >= 1, "Y", "N"), VALFL = "N", AGE = rot$age,
  MENOPFL = ifelse(rot$meno == 1, "Y", "N"), TUMSIZE = rot$size, TUMSIZEMM = NA_real_,
  NODES = rot$nodes, GRADE = rot$grade, ER = rot$er, PGR = rot$pgr,
  HORMFL = ifelse(rot$hormon == 1, "Y", "N"), CHEMOFL = ifelse(rot$chemo == 1, "Y", "N"),
  SURGYR = rot$year, stringsAsFactors = FALSE)
g <- data.frame(STUDYID = "PV-BC-01", USUBJID = paste0("GBS-", gb$pid), SRCDATA = "GBSG",
  DEVFL = "N", VALFL = "Y", AGE = gb$age, MENOPFL = ifelse(gb$meno == 1, "Y", "N"),
  TUMSIZE = size_cat(gb$size), TUMSIZEMM = gb$size, NODES = gb$nodes, GRADE = gb$grade,
  ER = gb$er, PGR = gb$pgr, HORMFL = ifelse(gb$hormon == 1, "Y", "N"), CHEMOFL = NA_character_,
  SURGYR = NA_real_, stringsAsFactors = FALSE)
adsl <- rbind(r, g)

# ---- ADTTE
# Rotterdam
r_time <- ifelse(rot$recur == 1, rot$rtime, rot$dtime)
r_evt  <- pmax(rot$recur, rot$death)
r_desc <- ifelse(rot$recur == 1, "Recurrence", ifelse(rot$death == 1, "Death", "Censored"))
# S3: death after the recurrence censoring time -> censor at rtime
s3 <- rot$death == 1 & rot$recur == 0 & rot$dtime > rot$rtime
r_time_s3 <- ifelse(s3, rot$rtime, r_time); r_evt_s3 <- ifelse(s3, 0, r_evt)
# GBSG
g_time <- gb$rfstime; g_evt <- gb$status
mk <- function(id, time, evt, desc, t3, e3) {
  tt <- pmin(time, CUT); ee <- ifelse(time > CUT, 0, evt)
  t3c <- pmin(t3, CUT); e3c <- ifelse(t3 > CUT, 0, e3)
  data.frame(STUDYID = "PV-BC-01", USUBJID = id, PARAMCD = "RFS", PARAM = "Recurrence-free survival (days)",
    AVAL = tt, AVALY = round(tt / 365.25, 4), CNSR = 1 - ee,
    EVNTDESC = ifelse(ee == 1, desc, "Censored"),
    CNSDTDSC = ifelse(ee == 1, NA, ifelse(time > CUT, "Administrative censoring at 84 months", "Last follow-up")),
    AVAL_UNTRUNC = time, CNSR_UNTRUNC = 1 - evt, AVAL_S3 = t3c, CNSR_S3 = 1 - e3c, stringsAsFactors = FALSE)
}
adtte <- rbind(mk(paste0("ROT-", rot$pid), r_time, r_evt, r_desc, r_time_s3, r_evt_s3),
               mk(paste0("GBS-", gb$pid), g_time, g_evt, "Event (recurrence or death)", g_time, g_evt))

# ---- Checks (ADSPEC section 5): stop on failure
dev <- adsl$USUBJID[adsl$DEVFL == "Y"]; val <- adsl$USUBJID[adsl$VALFL == "Y"]
stopifnot(length(dev) == 1546, length(val) == 686,
          sum(adtte$CNSR[adtte$USUBJID %in% dev] == 0) == 965,
          sum(adtte$CNSR[adtte$USUBJID %in% val] == 0) == 299,
          !anyDuplicated(adsl$USUBJID), !anyDuplicated(adtte$USUBJID),
          all(adtte$AVAL > 0), !anyNA(adtte$AVAL), all(adtte$CNSR %in% 0:1))
cat("ADSPEC checks passed: DEV n =", length(dev), "events =", sum(adtte$CNSR[adtte$USUBJID %in% dev] == 0),
    "| VAL n =", length(val), "events =", sum(adtte$CNSR[adtte$USUBJID %in% val] == 0), "\n")
write.csv(adsl, "data/adam/ADSL.csv", row.names = FALSE, na = "")
write.csv(adtte, "data/adam/ADTTE.csv", row.names = FALSE, na = "")
