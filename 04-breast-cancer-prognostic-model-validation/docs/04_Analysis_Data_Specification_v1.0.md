# Analysis Data Specification

| | |
|---|---|
| **Document ID** | PV-BC-01-ADSPEC |
| **Version / date** | 1.0 / 30 November 2026 |
| **Author** | Piyush Kumar (self-directed study) |
| **Status** | Final. Written before the analysis datasets were created |

> **Scope.** The source files are secondary public datasets, so there is no SDTM layer. The analysis datasets follow ADaM conventions (subject-level ADSL, time-to-event ADTTE with `CNSR`) as far as the source allows. They are ADaM-inspired and have not been validated against CDISC conformance rules.

## 1. Source to analysis flow

```
data/raw/rotterdam.csv ─┐                         ┌─ data/adam/ADSL.csv   (one row per subject)
                        ├─ scripts/02_Derive_ADaM_Datasets.R ─┤
data/raw/gbsg.csv ──────┘                         └─ data/adam/ADTTE.csv  (one row per subject per parameter)
```

## 2. ADSL (subject level)

| Variable | Label | Type | Derivation |
|---|---|---|---|
| STUDYID | Study identifier | Char | `"PV-BC-01"` |
| USUBJID | Unique subject identifier | Char | `"ROT-"` or `"GBS-"` followed by source `pid` |
| SRCDATA | Source dataset | Char | `ROTTERDAM` or `GBSG` |
| DEVFL | Development set flag | Char | `Y` if SRCDATA = ROTTERDAM and nodes ≥ 1, else `N` |
| VALFL | Validation set flag | Char | `Y` if SRCDATA = GBSG, else `N` |
| AGE | Age at surgery (years) | Num | Source `age` |
| MENOPFL | Postmenopausal | Char | `Y` if `meno` = 1, else `N` |
| TUMSIZE | Tumour size category | Char | Rotterdam: source `size`. GBSG: `size` mm cut at 20 and 50 mm into `<=20`, `20-50`, `>50` |
| TUMSIZEMM | Tumour size (mm) | Num | GBSG only; missing for Rotterdam |
| NODES | Positive lymph nodes | Num | Source `nodes` |
| GRADE | Tumour grade | Num | Source `grade` (not used in models) |
| ER | Oestrogen receptor (fmol/l) | Num | Source `er` |
| PGR | Progesterone receptor (fmol/l) | Num | Source `pgr` |
| HORMFL | Hormonal therapy | Char | `Y` if `hormon` = 1, else `N` |
| CHEMOFL | Chemotherapy | Char | Rotterdam source `chemo`; not available in GBSG (missing) |
| SURGYR | Year of surgery | Num | Rotterdam `year`; missing for GBSG |

## 3. ADTTE (time to event)

One row per subject for the parameter RFS.

| Variable | Label | Type | Derivation |
|---|---|---|---|
| STUDYID, USUBJID | As in ADSL | Char | As in ADSL |
| PARAMCD | Parameter code | Char | `RFS` |
| PARAM | Parameter | Char | `Recurrence-free survival (days)` |
| AVAL | Analysis value (days) | Num | After 84-month censoring (rules in section 4) |
| AVALY | Analysis value (years) | Num | `AVAL / 365.25` |
| CNSR | Censor flag | Num | 0 = event (recurrence or death), 1 = censored (CDISC convention; the opposite of the source event indicator) |
| EVNTDESC | Event description | Char | `Recurrence`, `Death`, or `Censored` where identifiable |
| CNSDTDSC | Censor description | Char | `Administrative censoring at 84 months` or `Last follow-up` |
| AVAL_UNTRUNC | AVAL without 84-month cut (days) | Num | Needed for sensitivity S1 |
| CNSR_UNTRUNC | CNSR without 84-month cut | Num | Needed for sensitivity S1 |
| AVAL_S3 | AVAL for sensitivity S3 (days) | Num | Rotterdam only: where a patient died without recurrence after the recurrence censoring time, `rtime` replaces `dtime`; CNSR set to 1. Otherwise equal to AVAL |
| CNSR_S3 | CNSR for sensitivity S3 | Num | See AVAL_S3 |

## 4. Derivation rules

1. **Rotterdam RFS:** time = `rtime` if `recur` = 1, else `dtime`. Event = 1 if `recur` = 1 or `death` = 1.
2. **GBSG RFS:** time = `rfstime`; event = `status`.
3. **Administrative censoring:** cut = round(7 × 365.25) = 2,557 days. If time > cut, AVAL = 2,557 and event = 0.
4. **CNSR** = 1 − event.
5. **EVNTDESC** for Rotterdam: `Recurrence` if `recur` = 1, `Death` if event but no recurrence, else `Censored`. For GBSG, recurrence and death are not distinguished: `Event (recurrence or death)`.

## 5. Checks on the derived data (run in `02_Derive_ADaM_Datasets.R`)

| Check | Expected |
|---|---|
| Rows in ADSL with DEVFL = Y | 1,546 |
| Rows in ADSL with VALFL = Y | 686 |
| DEV events in ADTTE at 84 months | 965 |
| VAL events in ADTTE at 84 months | 299 |
| Unique USUBJID | One per row |
| AVAL | Positive; no missing values |
| CNSR | 0 or 1 only |

Any failed check stops the script.

## 6. Derivation with {admiral} (added 30 November 2026, after the analysis)

ADTTE (parameter RFS) is derived a second time with `derive_param_tte()` from the pharmaverse package {admiral} (`scripts/05_ADaM_Admiral_Derivation.R`), using event sources (recurrence, death without recurrence, and the combined GBSG event) and censoring sources (last follow-up, administrative censoring at 84 months). The public files hold relative days, not calendar dates, so a fixed index date (1 January 1970) is used only to let the date-based functions run; AVAL equals the source days.

{admiral} takes the earliest event and, with no event, the latest censoring date. The 84-month cut is therefore applied in the event and censoring source filters (events after the cut do not count; those patients are censored at day 2,557).

Result: AVAL, CNSR, EVNTDESC and CNSDTDSC are identical to the base-R ADTTE for all 3,668 subjects (`outputs/QC_Admiral_vs_BaseR_ADTTE.csv`). The analysis datasets used in `03_Statistical_Analysis.R` remain the base-R files; the {admiral} file `data/adam/ADTTE_admiral.csv` is the standard-conforming build and the derivation check. Neither dataset has been run through a CDISC conformance validator.

