# Multiple Imputation with NNS: Bootstrap Maximum-Order 1-NN versus MICE PMM

## Overview

This example retains the original bootstrapped NNS nearest-neighbor donor configuration and compares it with predictive mean matching (PMM) in `mice`. Both generate 20 completed datasets from the same univariate nonlinear simulation, apply the same downstream linear regression, and use Rubin's rules. It illustrates stochastic donor imputation; it does not establish that bootstrap 1-NN is proper multiple imputation or that its confidence intervals have nominal coverage.

The [comparative study (PDF)](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.pdf) and [reproducible R Markdown](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.Rmd) evaluate prediction, data reconstruction and inference across separate simulations. The original 1-NN procedure is distinct from the stack-plus-cross-fitted-residual predictive-law construction evaluated in that study.

For repeated-sample evidence, the [chained-equations multiple-imputation benchmark](NNS_FCS_MI_vs_MICE_benchmark.md) compares a different NNS procedure with `mice` PMM, CART and random forests over 30 independent datasets with multivariate MAR missingness. The NNS imputer cycles `NNS.reg` and `NNS.stack` fits with local out-of-bag residual draws. The benchmark reports bias, RMSE and Rubin's-rules coverage for two regression coefficients and the mean of the response, plus the CRPS of the imputed values. Its executable source is [NNS_FCS_MI_vs_MICE_benchmark.R](NNS_FCS_MI_vs_MICE_benchmark.R).

## Data-generating process and estimand

Use 100 equally spaced predictors on [0, 10], with response `2 * sin(x) + 0.5 * x + noise` and independent Gaussian noise of standard deviation 0.5. Delete 30 responses completely at random (MCAR). The data seed is 42.

The downstream analysis is deliberately `lm(y ~ x)`. Its estimand is the linear projection slope of the nonlinear response on the predictor, not the structural trend coefficient 0.5. The sine term contributes to the slope: the noise-free projection on this fixed grid is 0.465396, and the complete-data slope in the reported simulated realization is 0.461826. Compare each imputed slope to the latter when assessing recovery of this particular completed dataset.

## Original NNS donor construction

For each completion, resample the observed predictor-response rows together with replacement (sample size equal to the observed row count), then call `NNS.reg(order = "max", n.best = 1, plot = FALSE)` once for all missing rows. Preserve the observed responses in the completed dataset. This uses the original maximum-order nearest-neighbor configuration rather than a smoothed conditional-mean estimate or a separate residual draw.

The duplicated predictor `cbind(x, x)` invokes the multivariate nearest-neighbor path. It adds no information and, with identical coordinate ranges, does not change the ordering of the corresponding one-dimensional blended distances. Ties or grouped regression points may affect the donor interpretation. The [regression vignette](https://ovvo-financial.github.io/NNS/articles/NNSvignette_07_Clustering_and_Regression.html#imputation) retains the original univariate and multivariate donor examples.

Ordinary PMM matches on a fitted linear score, but a scalar score in this univariate example can still provide local matching in x even if the linear mean is misspecified. Nonlinearity by itself does not establish that PMM selects worse donors; the distinction becomes more important in multivariate settings when the score loses relevant geometry.

## Pooling with Rubin's rules

For each completed dataset fit `lm(y ~ x)`, retain its estimated slope and estimated variance, then pool the results:

```
Pooled slope = mean(individual slopes)
W = mean(individual estimated variances)
B = variance(individual slopes)
Total variance = W + (1 + 1/m) * B
Pooled SE = sqrt(Total variance)
```

The original example uses a normal-approximation interval, pooled slope plus or minus 1.96 times the pooled SE. The identical arithmetic is applied to both imputers. Between-imputation variance measures variation across completed-data estimates; it can be too small or too large depending on the imputation law. Smaller B or SE alone is not evidence of more accurate uncertainty calibration. Valid inference depends on the missingness mechanism, estimand and imputation design, and must be evaluated across repeated independent datasets.

## Historical output (one simulated dataset)

The original reported pooled slopes and standard errors are reproduced below for provenance. The final comparison lines have been corrected to use the complete-data linear projection, not the structural trend coefficient. This is not a fresh execution.

```
--- NNS Pooled Results ---
Pooled slope (beta): 0.4521
Pooled SE:           0.0513
95% CI:              0.3515 to 0.5526

Individual slopes:
0.4554 0.4454 0.4536 0.4579 0.4613 0.4181 0.4361 0.4638
0.4511 0.4557 0.4602 0.4849 0.4443 0.4516 0.4536 0.4541
0.4494 0.4535 0.4377 0.4532

--- MICE Pooled Results ---
Pooled slope (beta): 0.4507
Pooled SE:           0.0524
95% CI:              0.3480 to 0.5533

Individual slopes:
0.4384 0.4608 0.4571 0.4559 0.4526 0.4343 0.4284 0.4603
0.4309 0.4337 0.4730 0.4444 0.4404 0.4818 0.4584 0.4307
0.4682 0.4648 0.4379 0.4610

--- Comparison ---
Complete-data linear projection estimate: 0.461826
NNS pooled beta closer to complete-data slope? Yes
NNS pooled SE smaller (descriptive only)? Yes
```

---

## Interpretation and current comparative evidence

| Metric | Original NNS 1-NN bootstrap | Original MICE PMM |
|:--|--:|--:|
| Pooled slope | 0.4521 | 0.4507 |
| Complete-data slope | 0.461826 | 0.461826 |
| Absolute error (from rounded slopes) | 0.0097 | 0.0111 |
| Pooled SE | 0.0513 | 0.0524 |
| Normal-approximation 95% CI | [0.3515, 0.5526] | [0.3480, 0.5533] |

Both intervals include the complete-data slope; this is not a repeated-sample coverage result. The newer PDF's univariate check (Tables 47–48) reports 0.4603 and 0.4643 with SEs of 0.0497 and 0.0537, respectively. Both checks favor NNS in absolute slope error, but the difference in reported estimates has not been reconciled; the newer output should not be labeled an exact numerical reproduction. Re-run the code in a recorded R/package environment and compare masks and individual imputation draws before claiming exact reproducibility.

In the more demanding independent-dataset MAR interaction study (Table 45), bootstrapped NNS 1-NN has coefficient RMSE 0.1137 versus 0.1922 for ordinary PMM and 0.1315 for residual-bootstrap NNS. However, coverage of its nominal 95% interval is 20%, compared with 3.3% for ordinary PMM and 96.7% for complete-case regression with the correctly specified analysis model. These are empirical results in that particular design, not a general inferential superiority claim. For population mean inference in the same study (Table 46), PMM has coverage of 96.7% versus 83.3% for bootstrap 1-NN. For predictive distributions, the stack plus cross-fitted residual sampler is the better-supported NNS candidate: its CRPS is lower than bootstrap 1-NN across all nine independent-dataset conditions.

The appropriate method depends on the objective; the original donor method remains a useful, simple multiple-imputation candidate subject to inferential validation.

---

## Complete Reproducible Code

```r
library(NNS)
library(dplyr)
library(purrr)
library(mice)

# -----------------------------
# 1. Simulate Data
# -----------------------------
set.seed(42)
n <- 100
x <- seq(0, 10, length.out = n)
y_true <- 2 * sin(x) + 0.5 * x + rnorm(n, 0, 0.5)
missing_idx <- sample(n, size = round(0.3 * n))
y <- y_true
y[missing_idx] <- NA

df <- data.frame(x = x, y = y)
complete_cases <- df %>% filter(!is.na(y))
missing_cases  <- df %>% filter(is.na(y))

# -----------------------------
# 2. NNS Bootstrap Multiple Imputation
# -----------------------------
impute_bootstrap <- function(data_complete, data_missing, seed_offset = 0) {
  set.seed(123 + seed_offset)
  boot_idx     <- sample(nrow(data_complete), replace = TRUE)
  boot_complete <- data_complete[boot_idx, ]
  x_boot <- cbind(boot_complete$x, boot_complete$x)
  y_boot <- boot_complete$y
  x_miss <- cbind(data_missing$x, data_missing$x)
  imputed_y <- NNS.reg(
    x         = x_boot,
    y         = y_boot,
    point.est = x_miss,
    order     = "max",
    n.best    = 1,
    plot      = FALSE
  )$Point.est
  imputed_df   <- data_missing
  imputed_df$y <- imputed_y
  return(imputed_df)
}

m <- 20
imputed_lists_nns <- map(1:m, ~ {
  boot_imputed <- impute_bootstrap(complete_cases, missing_cases, seed_offset = .x)
  bind_rows(complete_cases, boot_imputed) %>% arrange(x)
})

analyses_nns <- map(imputed_lists_nns, ~ {
  fit <- lm(y ~ x, data = .x)
  list(beta = coef(fit)["x"], var_beta = vcov(fit)["x", "x"])
})

# Rubin's Rules — NNS
betas_nns       <- map_dbl(analyses_nns, "beta")
var_within_nns  <- mean(map_dbl(analyses_nns, "var_beta"))
var_between_nns <- var(betas_nns)
total_var_nns   <- var_within_nns + (1 + 1/m) * var_between_nns
pooled_beta_nns <- mean(betas_nns)
pooled_se_nns   <- sqrt(total_var_nns)
pooled_ci_nns   <- pooled_beta_nns + c(-1, 1) * 1.96 * pooled_se_nns

# -----------------------------
# 3. MICE Multiple Imputation
# -----------------------------
mice_mid <- mice(df, m = m, method = "pmm", seed = 123, print = FALSE)
imputed_lists_mice <- map(1:m, ~ complete(mice_mid, .x))

analyses_mice <- map(imputed_lists_mice, ~ {
  fit <- lm(y ~ x, data = .x)
  list(beta = coef(fit)["x"], var_beta = vcov(fit)["x", "x"])
})

# Rubin's Rules — MICE
betas_mice       <- map_dbl(analyses_mice, "beta")
var_within_mice  <- mean(map_dbl(analyses_mice, "var_beta"))
var_between_mice <- var(betas_mice)
total_var_mice   <- var_within_mice + (1 + 1/m) * var_between_mice
pooled_beta_mice <- mean(betas_mice)
pooled_se_mice   <- sqrt(total_var_mice)
pooled_ci_mice   <- pooled_beta_mice + c(-1, 1) * 1.96 * pooled_se_mice

# -----------------------------
# 4. Print Comparison
# -----------------------------
cat("--- NNS Pooled Results ---\n")
cat("Pooled slope (beta):", round(pooled_beta_nns, 4), "\n")
cat("Pooled SE:",           round(pooled_se_nns, 4), "\n")
cat("95% CI:", round(pooled_ci_nns[1], 4), "to", round(pooled_ci_nns[2], 4), "\n")
cat("Individual slopes:", paste(round(betas_nns, 4), collapse = " "), "\n\n")

cat("--- MICE Pooled Results ---\n")
cat("Pooled slope (beta):", round(pooled_beta_mice, 4), "\n")
cat("Pooled SE:",           round(pooled_se_mice, 4), "\n")
cat("95% CI:", round(pooled_ci_mice[1], 4), "to", round(pooled_ci_mice[2], 4), "\n")
cat("Individual slopes:", paste(round(betas_mice, 4), collapse = " "), "\n\n")

cat("--- Comparison ---\n")
complete_slope <- unname(coef(lm(y_true ~ x))["x"])
noise_free_projection <- unname(coef(lm(I(2 * sin(x) + 0.5 * x) ~ x))["x"])
cat("Complete-data linear projection estimate:", complete_slope, "\n")
cat("Noise-free linear projection slope on this grid:", noise_free_projection, "\n")
cat("NNS pooled beta closer to complete-data slope?",
    ifelse(abs(pooled_beta_nns - complete_slope) < abs(pooled_beta_mice - complete_slope), "Yes", "No"), "\n")
cat("NNS pooled SE smaller (descriptive only)?",
    ifelse(pooled_se_nns < pooled_se_mice, "Yes", "No"), "\n")
cat("NNS within/between variance:", var_within_nns, var_between_nns, "\n")
cat("PMM within/between variance:", var_within_mice, var_between_mice, "\n")
cat("Both intervals are normal-approximation Rubin intervals.\n")
sessionInfo()
```

---

## Summary

Retain the original maximum-order 1-NN bootstrap for this illustrative comparison. The code keeps the data-generating process, seeds, donor configuration, 20 imputations and original normal-approximation pooling unchanged; the reporting now uses the correct complete-data reference and records package versions. Use the broader [comparative study](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.pdf) to evaluate predictive accuracy, completed-data fidelity and repeated-sample inference separately.

---

## Further Reading

- Viole, F. & Nawrocki, D. (2013). *Nonlinear Nonparametric Statistics: Using Partial Moments.* https://ovvo-financial.github.io/NNS/book/.
- Vinod, H.D. & Viole, F. (2017). Nonparametric regression using clusters. *Computational Economics*, 52(4), 1181–1209.
- Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys.* Wiley.
- van Buuren, S. & Groothuis-Oudshoorn, K. (2011). mice: Multivariate Imputation by Chained Equations in R. *Journal of Statistical Software*, 45(3), 1–67.
- NNS package: https://cran.r-project.org/package=NNS
- NNS vignettes: https://ovvo-financial.github.io/NNS/articles/index.html
