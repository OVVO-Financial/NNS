# Summarizes empirical_results.rds (from empirical_comparison.R), in the
# working directory. A prediction is a failure when it is not finite or its
# error exceeds 100 times the range of the training response.
#
#   Rscript tools/boundary-extrapolation/analyze_empirical.R
res <- readRDS("empirical_results.rds")
res$fail <- !is.finite(res$err) | abs(res$err) > 100 * res$yrange
summ <- function(d) {
  e <- d$err[is.finite(d$err)]
  c(RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)), bias = mean(e), max_abs = max(abs(e)),
    fail_pct = 100 * mean(d$fail), n = nrow(d))
}
est_order <- c("single", "historical", "span_K2", "span_K3", "span_K4", "span_K5", "span_K2_notol", "constant")

# ---- Pre-registered selection on VALIDATION only ----
val <- res[res$split == "validation", ]
cells <- split(val, list(val$dgp, val$n), drop = TRUE)
rmse_cell <- t(sapply(cells, function(d) sapply(c("span_K2", "span_K3", "span_K4", "span_K5"), function(en) {
  e <- d$err[d$estimator == en]; sqrt(mean(e^2)) })))
wins_vs_K2 <- colMeans(rmse_cell[, -1, drop = FALSE] < rmse_cell[, 1])
gm_ratio <- exp(colMeans(log(rmse_cell[, -1, drop = FALSE] / rmse_cell[, 1])))
cat("=== Validation: larger K vs K=2 across", nrow(rmse_cell), "(dgp, n) cells ===\n")
print(rbind(share_of_cells_better_than_K2 = wins_vs_K2, geomean_RMSE_ratio_vs_K2 = gm_ratio), digits = 3)
adopt <- names(which(wins_vs_K2 >= 2/3 & gm_ratio < 0.95))
cat("Rule: adopt K>2 only if better in >= 2/3 of cells AND geomean ratio < 0.95 ->",
    if (length(adopt)) paste("adopt", adopt) else "keep K = 2", "\n\n")

# ---- Test-split report ----
tst <- res[res$split == "test", ]
agg <- do.call(rbind, lapply(split(tst, list(tst$dgp, tst$estimator), drop = TRUE), function(d)
  data.frame(dgp = d$dgp[1], estimator = d$estimator[1], t(summ(d)))))
agg$estimator <- factor(agg$estimator, est_order)
agg <- agg[order(agg$dgp, agg$estimator), ]
for (g in unique(agg$dgp)) {
  cat("---", g, "(test split; errors vs noise-free truth; horizons 2-20% of range; n in 50/200/1000) ---\n")
  print(format(agg[agg$dgp == g, c("estimator", "RMSE", "MAE", "bias", "max_abs", "fail_pct")], digits = 3), row.names = FALSE)
}
overall <- do.call(rbind, lapply(split(tst, tst$estimator), function(d) data.frame(estimator = d$estimator[1], t(summ(d)))))
overall$estimator <- factor(overall$estimator, est_order); overall <- overall[order(overall$estimator), ]
cat("\n=== Test split, all DGPs pooled ===\n"); print(format(overall, digits = 3), row.names = FALSE)
# pooled excluding the stress DGP
ns <- tst[tst$dgp != "ulp_split_boundary", ]
overall2 <- do.call(rbind, lapply(split(ns, ns$estimator), function(d) data.frame(estimator = d$estimator[1], t(summ(d)))))
overall2$estimator <- factor(overall2$estimator, est_order); overall2 <- overall2[order(overall2$estimator), ]
cat("\n=== Test split, pooled excluding ulp_split_boundary stress DGP ===\n"); print(format(overall2, digits = 3), row.names = FALSE)
# median per-cell RMSE ratio vs single on the test split
tcells <- split(tst, list(tst$dgp, tst$n), drop = TRUE)
rm_t <- t(sapply(tcells, function(d) sapply(est_order, function(en) { e <- d$err[d$estimator == en]; e <- e[is.finite(e)]; sqrt(mean(e^2)) })))
cat("\n=== Test split: share of (dgp,n) cells where estimator beats single-segment RMSE; median RMSE ratio vs single ===\n")
print(rbind(beats_single = colMeans(rm_t < rm_t[, "single"]), median_ratio = apply(rm_t / rm_t[, "single"], 2, median)), digits = 3)
write.csv(agg, "empirical_test_by_dgp.csv", row.names = FALSE)
write.csv(rm_t, "empirical_test_rmse_by_cell.csv")
saveRDS(list(rmse_cell_val = rmse_cell, wins = wins_vs_K2, gm = gm_ratio, agg = agg, overall = overall, overall_nostress = overall2, rm_t = rm_t), "analysis.rds")
