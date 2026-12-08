# Summarizes quantization_stress.rds (from quantization_stress.R), in the
# working directory: pooled, unclipped RMSE, MAE, bias, largest absolute error
# and failure rate per DGP, grid, model and boundary rule; the share of seeds
# whose training index fit has a near-coincident boundary segment; and the
# share of test rows whose prediction depends on the boundary rule.
#
#   Rscript tools/boundary-extrapolation/analyze_quantization_stress.R
suppressPackageStartupMessages(library(data.table))
r <- readRDS("quantization_stress.rds")
P <- as.data.table(r$pred)
D <- as.data.table(r$diag)
cat("rows", nrow(P), "seeds", r$n_seeds, "R", r$R, "NNS", r$nns, "\n")
P[, err := pred - y]
P[, fail := !is.finite(pred) | abs(err) > 100 * yrange]
P[, Lf := ifelse(is.finite(L), paste0("1/", L), "none")]
# Pooled metrics, unclipped
m <- P[, .(n = .N, nonfinite = sum(!is.finite(pred)),
           rmse = sqrt(mean(err^2)), mae = mean(abs(err)), bias = mean(err),
           maxabs = max(abs(err)), fail_pct = 100 * mean(fail),
           seed_rmse_med = median(.SD[, sqrt(mean(err^2)), by = seed]$V1),
           seed_rmse_max = max(.SD[, sqrt(mean(err^2)), by = seed]$V1)),
       by = .(dgp, L, Lf, model, estimator)]
# Rows whose prediction depends on the boundary rule (differs from corrected)
W <- dcast(P[estimator != "none"], seed + dgp + L + model + row ~ estimator, value.var = "pred")
aff <- W[, .(orig_vs_corr = 100 * mean(original != corrected | xor(is.na(original), is.na(corrected))),
             hist_vs_corr = 100 * mean(historical != corrected),
             const_vs_corr = 100 * mean(constant != corrected)),
         by = .(dgp, L, model)]
splits <- D[, .(lower_split_pct = 100 * mean(lower_split), upper_split_pct = 100 * mean(upper_split),
                any_split_pct = 100 * mean(lower_split | upper_split)), by = .(dgp, L, model)]
saveRDS(list(metrics = m, affected = aff, splits = splits), "quantization_stress_summary.rds")
fwrite(m, "quantization_stress_metrics.csv")
fwrite(aff, "quantization_stress_affected.csv")
fwrite(splits, "quantization_stress_splits.csv")

options(width = 220)
fmt <- function(v) formatC(v, format = "g", digits = 3)
ests <- c("original", "constant_safeguarded", "historical", "corrected", "constant")
for (d in c("linear", "nonlinear")) {
  for (mm in c("reg_equal_max", "reg_equal_default", "reg_cor_max", "stack_m2_equal_max", "stack_m2_cor", "stack_default")) {
    cat("\n==", d, mm, "== pooled RMSE (unclipped) by level; [fail%]\n")
    sub <- m[dgp == d & model == mm]
    tab <- sapply(ests, function(e) { s <- sub[estimator == e][order(-L)]; s <- s[match(c(4,5,8,10,16,20,100,Inf), s$L)]
      paste0(fmt(s$rmse), ifelse(s$fail_pct > 0, paste0(" [", round(s$fail_pct, 2), "%]"), "")) })
    rownames(tab) <- paste0("L=", c(4,5,8,10,16,20,100,Inf))
    print(noquote(tab))
  }
}
cat("\n== baselines (lm / mean) pooled RMSE ==\n")
print(dcast(m[estimator == "none"], dgp + model ~ L, value.var = "rmse"), digits = 3)
cat("\n== boundary-split incidence (% of seeds; training fit, corrected tolerance) ==\n")
print(dcast(splits, dgp + model ~ L, value.var = "any_split_pct"))
cat("\n== % of test rows whose prediction differs: original vs corrected ==\n")
print(dcast(aff, dgp + model ~ L, value.var = "orig_vs_corr"), digits = 3)
