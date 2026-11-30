# 05_ADaM_Admiral_Derivation.R  (PV-BC-01-ADSPEC v1.0, section 6)
# Second, independent derivation of ADTTE (parameter RFS) with the pharmaverse package {admiral}
# (derive_param_tte with event and censoring sources). The result is compared record by record
# with the base-R ADTTE from 02_Derive_ADaM_Datasets.R. The analysis in 03_Statistical_Analysis.R
# keeps using the base-R datasets; this script is a derivation QC and the standard-conforming build.
#
# Needs R >= 4.4 and install.packages(c("admiral", "dplyr")). Run from the project folder.
suppressPackageStartupMessages({ library(admiral); library(dplyr) })

CUT  <- round(7 * 365.25)                    # 84 months = 2557 days (SAP section 3)
# The public files hold relative times in days, not calendar dates. A fixed index date is used
# only so that the date-based {admiral} functions can be applied. AVAL = ADT - STARTDT + 1 day,
# so each event or censoring date is set to INDEXDT + time - 1 and AVAL returns the source days.
INDEXDT <- as.Date("1970-01-01")
d <- function(days) INDEXDT + days - 1

rot <- read.csv("data/raw/rotterdam.csv"); gb <- read.csv("data/raw/gbsg.csv")

# ---- Subject-level source with event / last follow-up dates (one row per subject)
# LSTDT = date of last event-free follow-up or of the first event (whichever the source records).
r <- with(rot, data.frame(STUDYID = "PV-BC-01", USUBJID = paste0("ROT-", pid), INDEXDT = INDEXDT,
  RECDT  = d(ifelse(recur == 1, rtime, NA)),                       # recurrence
  DTHDT  = d(ifelse(death == 1 & recur == 0, dtime, NA)),          # death without prior recurrence
  EVTDT  = as.Date(NA),                                            # (GBSG combined event)
  LSTDT  = d(ifelse(recur == 1, rtime, dtime)),
  CUTDT  = d(CUT)))
g <- with(gb, data.frame(STUDYID = "PV-BC-01", USUBJID = paste0("GBS-", pid), INDEXDT = INDEXDT,
  RECDT = as.Date(NA), DTHDT = as.Date(NA),
  EVTDT  = d(ifelse(status == 1, rfstime, NA)),
  LSTDT  = d(rfstime),
  CUTDT  = d(CUT)))
adsl <- rbind(r, g)
for (v in c("RECDT", "DTHDT", "EVTDT")) adsl[[v]] <- as.Date(adsl[[v]], origin = "1970-01-01")

# ---- Event and censoring rules. {admiral} takes the earliest event; with no event it takes the
# latest censoring date. The 84-month data cut is therefore applied in the source filters:
# events after the cut do not count, and those subjects are censored at the cut date.
ev_rec <- event_source(dataset_name = "adsl", filter = !is.na(RECDT) & RECDT <= CUTDT, date = RECDT,
                       set_values_to = exprs(EVNTDESC = "Recurrence", CNSDTDSC = NA_character_))
ev_dth <- event_source(dataset_name = "adsl", filter = !is.na(DTHDT) & DTHDT <= CUTDT, date = DTHDT,
                       set_values_to = exprs(EVNTDESC = "Death", CNSDTDSC = NA_character_))
ev_gb  <- event_source(dataset_name = "adsl", filter = !is.na(EVTDT) & EVTDT <= CUTDT, date = EVTDT,
                       set_values_to = exprs(EVNTDESC = "Event (recurrence or death)", CNSDTDSC = NA_character_))
cn_fu  <- censor_source(dataset_name = "adsl", filter = LSTDT <= CUTDT, date = LSTDT, censor = 1,
                        set_values_to = exprs(EVNTDESC = "Censored", CNSDTDSC = "Last follow-up"))
cn_adm <- censor_source(dataset_name = "adsl", filter = LSTDT > CUTDT, date = CUTDT, censor = 1,
                        set_values_to = exprs(EVNTDESC = "Censored",
                                              CNSDTDSC = "Administrative censoring at 84 months"))

adtte_ad <- derive_param_tte(
  dataset_adsl = adsl, source_datasets = list(adsl = adsl), start_date = INDEXDT,
  event_conditions = list(ev_rec, ev_dth, ev_gb), censor_conditions = list(cn_fu, cn_adm),
  set_values_to = exprs(PARAMCD = "RFS", PARAM = "Recurrence-free survival (days)")) %>%
  derive_vars_duration(new_var = AVAL, start_date = STARTDT, end_date = ADT, out_unit = "days", add_one = TRUE) %>%
  mutate(AVALY = round(AVAL / 365.25, 4)) %>%
  select(STUDYID, USUBJID, PARAMCD, PARAM, AVAL, AVALY, CNSR, EVNTDESC, CNSDTDSC, STARTDT, ADT)

# ---- Compare with the base-R ADTTE (record by record)
base <- read.csv("data/adam/ADTTE.csv", stringsAsFactors = FALSE)
cmp  <- inner_join(base %>% select(USUBJID, AVAL, CNSR, EVNTDESC, CNSDTDSC),
                   adtte_ad %>% select(USUBJID, AVAL_AD = AVAL, CNSR_AD = CNSR, EVNTDESC_AD = EVNTDESC, CNSDTDSC_AD = CNSDTDSC),
                   by = "USUBJID")
res <- data.frame(
  Check = c("Subjects in base-R ADTTE", "Subjects in admiral ADTTE", "Subjects matched",
            "AVAL identical", "CNSR identical", "EVNTDESC identical", "CNSDTDSC identical"),
  Result = c(nrow(base), nrow(adtte_ad), nrow(cmp),
             sum(cmp$AVAL == cmp$AVAL_AD), sum(cmp$CNSR == cmp$CNSR_AD),
             sum(cmp$EVNTDESC == cmp$EVNTDESC_AD),
             sum(replace(cmp$CNSDTDSC, is.na(cmp$CNSDTDSC), "") == replace(cmp$CNSDTDSC_AD, is.na(cmp$CNSDTDSC_AD), ""))))
print(res, row.names = FALSE)
write.csv(res, "outputs/QC_Admiral_vs_BaseR_ADTTE.csv", row.names = FALSE)
write.csv(adtte_ad, "data/adam/ADTTE_admiral.csv", row.names = FALSE)
stopifnot(nrow(cmp) == nrow(base), all(cmp$AVAL == cmp$AVAL_AD), all(cmp$CNSR == cmp$CNSR_AD))
cat("admiral ADTTE agrees with base-R ADTTE on AVAL and CNSR for all", nrow(cmp), "subjects\n")
