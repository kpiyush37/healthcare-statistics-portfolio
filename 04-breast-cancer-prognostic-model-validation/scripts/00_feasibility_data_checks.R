# 00_feasibility_data_checks.R
# Purpose: data source feasibility assessment (descriptive checks only; NO outcome models).
# Inputs : data/raw/rotterdam.csv, data/raw/gbsg.csv
# Outputs: outputs/feasibility_*.csv
suppressMessages({library(survival)})
rot <- read.csv("data/raw/rotterdam.csv"); gb <- read.csv("data/raw/gbsg.csv")
dir.create("outputs", showWarnings = FALSE)

# 1. Row counts, duplicates, missingness
chk <- data.frame(
  dataset = c("rotterdam","gbsg"),
  n_records = c(nrow(rot), nrow(gb)),
  n_unique_pid = c(length(unique(rot$pid)), length(unique(gb$pid))),
  n_missing_cells = c(sum(is.na(rot)), sum(is.na(gb))))
write.csv(chk, "outputs/feasibility_integrity.csv", row.names = FALSE)

# 2. Eligible population and event counts (node-positive; endpoint definition per SAP v1.0)
trunc_d <- round(7 * 365.25)
rot2 <- subset(rot, nodes > 0)
rfs_time <- with(rot2, ifelse(recur == 1, rtime, dtime))
rfs_evt  <- with(rot2, pmax(death, recur))
t84 <- pmin(rfs_time, trunc_d); e84 <- ifelse(rfs_time > trunc_d, 0, rfs_evt)
g_t84 <- pmin(gb$rfstime, trunc_d); g_e84 <- ifelse(gb$rfstime > trunc_d, 0, gb$status)
feas <- data.frame(
  quantity = c("Rotterdam, all records","Rotterdam, node-positive (nodes>0)",
               "Rotterdam node-positive: RFS events (untruncated)","Rotterdam node-positive: RFS events (84-month cut)",
               "GBSG records","GBSG RFS events (untruncated)","GBSG RFS events (84-month cut)",
               "GBSG max follow-up (days)","Rotterdam node-positive max follow-up (days)",
               "Rotterdam node-pos: deaths with death time > recurrence-censoring time"),
  value = c(nrow(rot), nrow(rot2), sum(rfs_evt), sum(e84), nrow(gb), sum(gb$status), sum(g_e84),
            max(gb$rfstime), max(rfs_time),
            sum(rot2$death == 1 & rot2$recur == 0 & rot2$dtime > rot2$rtime)))
write.csv(feas, "outputs/feasibility_counts.csv", row.names = FALSE)

# 3. Variable availability and comparability between development and validation sets
vars <- c("age","meno","size","grade","nodes","pgr","er","hormon")
cmp <- do.call(rbind, lapply(vars, function(v) {
  x <- rot2[[v]]; y <- gb[[v]]
  data.frame(variable = v,
    rot_type = class(x)[1], gbsg_type = class(y)[1],
    rot_mean_or_n = if (is.numeric(x)) round(mean(x), 2) else NA,
    gbsg_mean_or_n = if (is.numeric(y)) round(mean(y), 2) else NA,
    rot_median = if (is.numeric(x)) median(x) else NA,
    gbsg_median = if (is.numeric(y)) median(y) else NA)
}))
write.csv(cmp, "outputs/feasibility_variable_comparison.csv", row.names = FALSE)

# 4. Receptor zero values (assay below detection vs missing) and categorical comparability
zero <- data.frame(
  variable = c("pgr","er"),
  rot_node_pos_pct_zero = round(100 * c(mean(rot2$pgr == 0), mean(rot2$er == 0)), 1),
  gbsg_pct_zero = round(100 * c(mean(gb$pgr == 0), mean(gb$er == 0)), 1))
write.csv(zero, "outputs/feasibility_receptor_zeros.csv", row.names = FALSE)
size_gb <- cut(gb$size, c(0,20,50,150), c("<=20","20-50",">50"))
pct <- function(x, lv) round(100 * as.numeric(prop.table(table(factor(x, levels = lv)))), 1)
catcmp <- rbind(
  data.frame(variable = "size",  level = c("<=20","20-50",">50"), rot_pct = pct(rot2$size, c("<=20","20-50",">50")), gbsg_pct = pct(size_gb, c("<=20","20-50",">50"))),
  data.frame(variable = "grade", level = c("2","3"),               rot_pct = pct(rot2$grade, c(2,3)),          gbsg_pct = pct(gb$grade, c(2,3))))
rownames(catcmp) <- NULL
write.csv(catcmp, "outputs/feasibility_categorical_comparison.csv", row.names = FALSE)
cat("grade levels GBSG:", names(table(gb$grade)), "\n")
print(chk); print(feas); print(cmp); print(zero); print(catcmp)
