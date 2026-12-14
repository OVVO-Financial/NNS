Multiple imputation with NNS: bootstrap maximum-order 1-NN versus MICE
PMM
================

- [Overview](#overview)
- [Data-generating process and
  estimand](#data-generating-process-and-estimand)
- [Original NNS donor construction](#original-nns-donor-construction)
- [Pooling with Rubin’s rules](#pooling-with-rubins-rules)
- [Results](#results)
- [The archived output](#the-archived-output)
- [Interpretation and current comparative
  evidence](#interpretation-and-current-comparative-evidence)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [Further reading](#further-reading)

## Overview

This example retains the original bootstrapped NNS nearest-neighbor
donor configuration and compares it with predictive mean matching (PMM)
in `mice`. Both generate 20 completed datasets from the same univariate
nonlinear simulation, apply the same downstream linear regression, and
use Rubin’s rules. It illustrates stochastic donor imputation; it does
not establish that bootstrap 1-NN is proper multiple imputation or that
its confidence intervals have nominal coverage.

The [comparative study
(PDF)](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.pdf)
and [reproducible R
Markdown](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.Rmd)
evaluate prediction, data reconstruction and inference across separate
simulations. The original 1-NN procedure is distinct from the
stack-plus-cross-fitted-residual predictive-law construction evaluated
in that study.

For repeated-sample evidence, the [chained-equations multiple-imputation
benchmark](NNS_FCS_MI_vs_MICE_benchmark.md) compares a different NNS
procedure with `mice` PMM, CART and random forests over 30 independent
datasets with multivariate MAR missingness. The NNS imputer cycles
`NNS.reg` and `NNS.stack` fits with local out-of-bag residual draws. The
benchmark reports bias, RMSE and Rubin’s rules coverage for two
regression coefficients and the mean of the response, plus the CRPS of
the imputed values. Its executable source is
[NNS_FCS_MI_vs_MICE_benchmark.R](NNS_FCS_MI_vs_MICE_benchmark.R).

## Data-generating process and estimand

Use 100 equally spaced predictors on $$0, 10$$, with response
`2 * sin(x) + 0.5 * x + noise` and independent Gaussian noise of
standard deviation 0.5. Delete 30 responses completely at random (MCAR).
The data seed is 42.

``` r
library(NNS)
library(dplyr)
library(purrr)
library(mice)

simulate_data <- function() {
  set.seed(42)
  n <- 100
  x <- seq(0, 10, length.out = n)
  y_true <- 2 * sin(x) + 0.5 * x + rnorm(n, 0, 0.5)
  missing_idx <- sample(n, size = round(0.3 * n))
  y <- y_true
  y[missing_idx] <- NA
  list(df = data.frame(x = x, y = y), y_true = y_true)
}

sim <- simulate_data()
df <- sim$df
complete_slope <- unname(coef(lm(sim$y_true ~ df$x))[2])
noise_free_projection <- unname(coef(lm(I(2 * sin(x) + 0.5 * x) ~ x, data = df))["x"])
c(complete_slope = complete_slope, noise_free_projection = noise_free_projection)
#>        complete_slope noise_free_projection 
#>             0.4618261             0.4653960
```

The downstream analysis is deliberately `lm(y ~ x)`. Its estimand is the
linear projection slope of the nonlinear response on the predictor, not
the structural trend coefficient 0.5. The sine term contributes to the
slope: the noise-free projection on this fixed grid is 0.465396, and the
complete-data slope in this simulated realization is 0.461826. Compare
each imputed slope with the latter when assessing recovery of this
particular completed dataset.

## Original NNS donor construction

For each completion, resample the observed predictor-response rows
together with replacement (sample size equal to the observed row count),
then call `NNS.reg(order = "max", n.best = 1, plot = FALSE)` once for
all missing rows. Preserve the observed responses in the completed
dataset. This uses the original maximum-order nearest-neighbor
configuration rather than a smoothed conditional-mean estimate or a
separate residual draw.

The duplicated predictor `cbind(x, x)` invokes the multivariate
nearest-neighbor path. It adds no information and, with identical
coordinate ranges, does not change the ordering of the corresponding
one-dimensional blended distances. Ties or grouped regression points may
affect the donor interpretation. The [regression
vignette](https://ovvo-financial.github.io/NNS/articles/NNSvignette_07_Clustering_and_Regression.html#imputation)
retains the original univariate and multivariate donor examples.

``` r
impute_bootstrap <- function(data_complete, data_missing, seed_offset = 0) {
  set.seed(123 + seed_offset)
  boot_idx <- sample(nrow(data_complete), replace = TRUE)
  boot_complete <- data_complete[boot_idx, ]
  x_boot <- cbind(boot_complete$x, boot_complete$x)
  y_boot <- boot_complete$y
  x_miss <- cbind(data_missing$x, data_missing$x)
  imputed_y <- NNS.reg(x = x_boot, y = y_boot, point.est = x_miss,
                       order = "max", n.best = 1, plot = FALSE)$Point.est
  imputed_df <- data_missing
  imputed_df$y <- imputed_y
  imputed_df
}

impute_nns <- function(df, m) {
  complete_cases <- df %>% filter(!is.na(y))
  missing_cases <- df %>% filter(is.na(y))
  map(1:m, ~ {
    boot_imputed <- impute_bootstrap(complete_cases, missing_cases, seed_offset = .x)
    bind_rows(complete_cases, boot_imputed) %>% arrange(x)
  })
}
```

Ordinary PMM matches on a fitted linear score, but a scalar score in
this univariate example can still provide local matching in x even if
the linear mean is misspecified. Nonlinearity by itself does not
establish that PMM selects worse donors; the distinction becomes more
important in multivariate settings when the score loses relevant
geometry.

``` r
impute_pmm <- function(df, m) {
  mids <- mice(df, m = m, method = "pmm", seed = 123, print = FALSE)
  map(1:m, ~ mice::complete(mids, .x))
}
```

## Pooling with Rubin’s rules

For each completed dataset fit `lm(y ~ x)`, retain its estimated slope
and estimated variance, then pool the results:

    Pooled slope = mean(individual slopes)
    W = mean(individual estimated variances)
    B = variance(individual slopes)
    Total variance = W + (1 + 1/m) * B
    Pooled SE = sqrt(Total variance)

The original example uses a normal-approximation interval, pooled slope
plus or minus 1.96 times the pooled SE. The identical arithmetic is
applied to both imputers. Between-imputation variance measures variation
across completed-data estimates; it can be too small or too large
depending on the imputation law. Smaller B or SE alone is not evidence
of more accurate uncertainty calibration. Valid inference depends on the
missingness mechanism, estimand and imputation design, and must be
evaluated across repeated independent datasets.

``` r
pool_slope <- function(completed) {
  fits <- map(completed, ~ lm(y ~ x, data = .x))
  slopes <- map_dbl(fits, ~ coef(.x)[["x"]])
  W <- mean(map_dbl(fits, ~ vcov(.x)["x", "x"]))
  B <- var(slopes)
  m <- length(slopes)
  se <- sqrt(W + (1 + 1 / m) * B)
  list(beta = mean(slopes), se = se, ci = mean(slopes) + c(-1, 1) * 1.96 * se,
       W = W, B = B, slopes = slopes)
}
```

## Results

``` r
m <- 20
nns <- pool_slope(impute_nns(df, m))
pmm <- pool_slope(impute_pmm(df, m))

summary_table <- data.frame(
  pooled_slope = c(nns$beta, pmm$beta),
  pooled_SE = c(nns$se, pmm$se),
  CI_lower = c(nns$ci[1], pmm$ci[1]),
  CI_upper = c(nns$ci[2], pmm$ci[2]),
  abs_error = abs(c(nns$beta, pmm$beta) - complete_slope),
  row.names = c("NNS bootstrap 1-NN", "MICE PMM"))
round(summary_table, 4)
#>                    pooled_slope pooled_SE CI_lower CI_upper abs_error
#> NNS bootstrap 1-NN       0.4603    0.0497    0.363   0.5576    0.0015
#> MICE PMM                 0.4643    0.0537    0.359   0.5695    0.0024

# Within- and between-imputation variance
signif(rbind(NNS = c(W = nns$W, B = nns$B), PMM = c(W = pmm$W, B = pmm$B)), 3)
#>           W        B
#> NNS 0.00241 0.000052
#> PMM 0.00255 0.000317

# Individual slopes
round(nns$slopes, 4)
#>  [1] 0.4550 0.4518 0.4605 0.4656 0.4691 0.4660 0.4617 0.4533 0.4682 0.4605
#> [11] 0.4650 0.4538 0.4727 0.4669 0.4440 0.4628 0.4564 0.4613 0.4510 0.4610
round(pmm$slopes, 4)
#>  [1] 0.4642 0.5111 0.4552 0.4544 0.4581 0.4710 0.4492 0.4594 0.4435 0.4627
#> [11] 0.4398 0.4766 0.4491 0.4842 0.4555 0.4583 0.4788 0.4932 0.4732 0.4480
```

The NNS pooled slope, 0.4603, is closer to the complete-data slope
0.461826 than the PMM pooled slope, 0.4643, and its pooled SE is smaller
(0.0497 against 0.0537; descriptive only). Both intervals include the
complete-data slope; this is not a repeated-sample coverage result.
These are the values of the univariate check in Tables 46 and 47 of the
comparative study.

## The archived output

This page formerly printed pooled slopes of 0.4521 for NNS and 0.4507
for PMM, which it labelled as historical. They came from R’s sampler
from before version 3.6.0, which `sample()` used by default until then.
Rerun with that sampler, the same code reproduces the archived PMM
results exactly:

``` r
archived <- list(
  nns = c(0.4554, 0.4454, 0.4536, 0.4579, 0.4613, 0.4181, 0.4361, 0.4638, 0.4511, 0.4557,
          0.4602, 0.4849, 0.4443, 0.4516, 0.4536, 0.4541, 0.4494, 0.4535, 0.4377, 0.4532),
  pmm = c(0.4384, 0.4608, 0.4571, 0.4559, 0.4526, 0.4343, 0.4284, 0.4603, 0.4309, 0.4337,
          0.4730, 0.4444, 0.4404, 0.4818, 0.4584, 0.4307, 0.4682, 0.4648, 0.4379, 0.4610))

RNGkind(sample.kind = "Rounding")
df_old <- simulate_data()$df
nns_old <- pool_slope(impute_nns(df_old, m))
pmm_old <- pool_slope(impute_pmm(df_old, m))
RNGkind(sample.kind = "Rejection")

data.frame(
  archived_slope = c(0.4521, 0.4507),
  rerun_slope = round(c(nns_old$beta, pmm_old$beta), 4),
  archived_SE = c(0.0513, 0.0524),
  rerun_SE = round(c(nns_old$se, pmm_old$se), 4),
  slopes_matching = c(sum(round(nns_old$slopes, 4) == archived$nns),
                      sum(round(pmm_old$slopes, 4) == archived$pmm)),
  largest_difference = round(c(max(abs(nns_old$slopes - archived$nns)),
                               max(abs(pmm_old$slopes - archived$pmm))), 4),
  row.names = c("NNS bootstrap 1-NN", "MICE PMM"))
#>                    archived_slope rerun_slope archived_SE rerun_SE
#> NNS bootstrap 1-NN         0.4521      0.4512      0.0513   0.0507
#> MICE PMM                   0.4507      0.4507      0.0524   0.0524
#>                    slopes_matching largest_difference
#> NNS bootstrap 1-NN               2             0.0149
#> MICE PMM                        20             0.0000
```

All 20 PMM slopes match the archived ones to four decimals, and 2 of the
20 NNS slopes do. The bootstrap samples depend only on the seeds and the
sampler, so they are the same as in the archived run; the other NNS
slopes differ because `NNS.reg` has changed since then. The archived
numbers therefore describe the same experiment on an older sampler and
an older `NNS.reg`, and the results above, from the current default
sampler, replace them.

## Interpretation and current comparative evidence

In the more demanding independent-dataset MAR interaction study (Table
44 of the comparative study), bootstrapped NNS 1-NN has coefficient RMSE
0.1137 versus 0.1922 for ordinary PMM and 0.1316 for residual-bootstrap
NNS. However, coverage of its nominal 95% interval is 20%, compared with
3.3% for ordinary PMM and 96.7% for complete-case regression with the
correctly specified analysis model. These are empirical results in that
particular design, not a general inferential superiority claim. For
population mean inference in the same study (Table 45), PMM has coverage
of 96.7% versus 83.3% for bootstrap 1-NN. For predictive distributions,
the stack plus cross-fitted residual sampler is the better-supported NNS
candidate: its CRPS is lower than bootstrap 1-NN across all nine
independent-dataset conditions (Table 31).

The appropriate method depends on the objective; the original donor
method remains a useful, simple multiple-imputation candidate subject to
inferential validation.

## Summary

Retain the original maximum-order 1-NN bootstrap for this illustrative
comparison. The code keeps the original data-generating process, seeds,
donor configuration, 20 imputations and normal-approximation pooling,
and the page is rendered from it, so every number above is current. Use
the broader [comparative
study](https://github.com/OVVO-Financial/NNS/blob/NNS-Beta-Version/examples/NNS_Objective_Dependent_Imputation.pdf)
to evaluate predictive accuracy, completed-data fidelity and
repeated-sample inference separately.

## Reproduce

Build this page from the repository root. It takes under a minute and
needs the `dplyr`, `purrr` and `mice` packages.

``` sh
Rscript examples/build-examples.R NNS_MI_vs_MICE.Rmd
```

``` r
sessionInfo()
#> R version 4.3.3 (2024-02-29)
#> Platform: x86_64-pc-linux-gnu (64-bit)
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8    LC_NUMERIC=C        LC_TIME=C          
#>  [4] LC_COLLATE=C        LC_MONETARY=C       LC_MESSAGES=C      
#>  [7] LC_PAPER=C          LC_NAME=C           LC_ADDRESS=C       
#> [10] LC_TELEPHONE=C      LC_MEASUREMENT=C    LC_IDENTIFICATION=C
#> 
#> time zone: Etc/UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] mice_3.16.0 purrr_1.0.2 dplyr_1.1.4 NNS_14.3.1 
#> 
#> loaded via a namespace (and not attached):
#>  [1] utf8_1.2.4         generics_0.1.3     tidyr_1.3.1        shape_1.4.6       
#>  [5] lattice_0.22-5     lme4_1.1-35.1      digest_0.6.34      magrittr_2.0.3    
#>  [9] mitml_0.4-5        evaluate_1.0.5     grid_4.3.3         iterators_1.0.14  
#> [13] fastmap_1.1.1      foreach_1.5.2      jomo_2.7-6         glmnet_4.1-8      
#> [17] Matrix_1.6-5       nnet_7.3-19        backports_1.4.1    survival_3.5-8    
#> [21] fansi_1.0.5        codetools_0.2-19   cli_3.6.6          rlang_1.3.0       
#> [25] splines_4.3.3      yaml_2.3.8         pan_1.9            tools_4.3.3       
#> [29] nloptr_2.0.3       minqa_1.2.6        boot_1.3-32        broom_1.0.5       
#> [33] vctrs_0.6.5        R6_2.6.1           rpart_4.1.23       lifecycle_1.0.4   
#> [37] MASS_7.3-60.0.1    pkgconfig_2.0.3    RcppParallel_6.2.1 pillar_1.9.0      
#> [41] glue_1.7.0         Rcpp_1.1.2         xfun_0.41          tibble_3.2.1      
#> [45] tidyselect_1.2.0   knitr_1.45         htmltools_0.5.7    nlme_3.1-164      
#> [49] rmarkdown_2.25     compiler_4.3.3
```

## Further reading

- Viole, F. & Nawrocki, D. (2013). *Nonlinear Nonparametric Statistics:
  Using Partial Moments.* <https://ovvo-financial.github.io/NNS/book/>.
- Vinod, H.D. & Viole, F. (2017). Nonparametric regression using
  clusters. *Computational Economics*, 52(4), 1181–1209.
- Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys.*
  Wiley.
- van Buuren, S. & Groothuis-Oudshoorn, K. (2011). mice: Multivariate
  Imputation by Chained Equations in R. *Journal of Statistical
  Software*, 45(3), 1–67.
- NNS package: <https://cran.r-project.org/package=NNS>
- NNS vignettes:
  <https://ovvo-financial.github.io/NNS/articles/index.html>
