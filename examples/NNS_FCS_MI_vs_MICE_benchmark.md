# NNS Chained-Equations Multiple Imputation versus MICE

## Overview

This benchmark compares a chained-equations (fully conditional specification) multiple-imputation procedure built from NNS functions with three `mice` methods: predictive mean matching (PMM), CART and random forests. It runs over 30 independent simulated datasets with nonlinear and interaction effects, heteroscedastic right-skewed noise, irrelevant predictors and non-monotone missingness at random (MAR) in two variables. Every method's completed datasets go through the same regression and are pooled with Rubin's rules. The comparison therefore covers repeated-sample bias, RMSE and confidence-interval coverage, plus the accuracy of the imputed values themselves.

The executable source is [NNS_FCS_MI_vs_MICE_benchmark.R](NNS_FCS_MI_vs_MICE_benchmark.R). The single-dataset [worked example](NNS_MI_vs_MICE.md) covers a different NNS procedure, bootstrapped maximum-order 1-NN donors, and the [comparative study (PDF)](NNS_Objective_Dependent_Imputation.pdf) evaluates further imputation designs.

## Data-generating process

Each dataset has n = 450 rows; dataset r uses seed `2026 + 1000 * r`.

- `x1`, `x2`, `x3`: trivariate normal with unit variances and pairwise correlation 0.35.
- `y = 1 + 0.6*x1 - 0.5*x2 + 0.4*x3 + 0.75*x1*x2 + 0.45*(x3^2 - 1) + e`, where `e = (0.25 + 0.30*abs(x1)) * eta` and `eta` is a chi-square(3) variable standardized to mean 0 and variance 1. The noise is heteroscedastic and right-skewed.
- `aux = 0.6*(y - 1.2625) + 0.5*x2 + N(0, 0.6^2)`: an auxiliary variable that is always observed.
- `z1`, `z2`, `z3`: independent standard normal variables unrelated to the others.

Missingness is non-monotone MAR, in two disjoint blocks:

- `y` is missing with probability `plogis(-1.45 + 0.85*aux - 0.45*x1^2)`, which depends only on the always-observed `aux` and `x1`.
- `x2` is missing only in rows where `y` is observed, with probability `plogis(-1.45 + 0.75*(y - mean(y)) + 0.45*x3)`.

The missingness indicators are redrawn until each block has at least 20 missing cells. Across the 30 datasets, on average 16.5% of `y` values and 18.3% of `x2` values are missing, leaving 65% of rows complete (59% to 69%).

## Estimands and analysis model

Each completed dataset is analysed with `lm(y ~ x1 + x2 + x3 + I(x3^2) + x1:x2)` and HC2 heteroscedasticity-consistent variances. The analysis model contains the true mean function, so the targets are:

| Estimand | True value |
|:--|--:|
| Interaction coefficient (`x1:x2`) | 0.75 |
| Quadratic coefficient (`x3^2`) | 0.45 |
| Mean of `y` | 1 + 0.75 × 0.35 = 1.2625 |

The variance of the mean of `y` is `var(y) / n` in each completed dataset. Estimates are pooled with Rubin's rules, using Barnard–Rubin degrees of freedom for nominal 95% t intervals.

## Methods

| Method | Description |
|:--|:--|
| Complete data | The analysis model on the data before deletion: a reference for what any method could achieve. |
| Complete cases | The analysis model on the rows with no missing value. |
| MICE PMM, MICE CART, MICE RF | `mice::mice()` with `m = 10`, `maxit = 5` and `method = "pmm"`, `"cart"` or `"rf"`. The default predictor matrix uses every other variable, including `z1` to `z3`, to impute each incomplete one. |
| NNS FCS-MI | The chained-equations imputer `nns_fcs_mi()` defined in the script, with m = 10. |

NNS FCS-MI imputes each completed dataset as follows:

1. **Predictor screening.** For each incomplete variable, compute `NNS.dep` with every other variable on pairwise-complete rows. Keep the variables whose dependence exceeds the 90th percentile of 12 permutation-null `NNS.dep` values, and always at least two. Each kept variable is weighted by the square root of its dependence.
2. **Initialization.** Fill each missing cell with a random draw from the observed values of its variable, as `mice` does.
3. **Three sweeps.** Each sweep imputes `x2` and then `y`. Each step fits on a random 63.2% subsample, drawn without replacement, of the rows where the variable is observed. The other observed rows are out-of-bag (OOB) and supply residuals. The first two sweeps fit `NNS.reg`; the final sweep fits `NNS.stack` (methods 1 and 2, `dim.red.method = "NNS.dep"`, 5 folds).
4. **Residual draws.** Each missing cell receives its fitted value plus one residual from its 15 nearest OOB rows, under a weighted, range-scaled distance on the screened predictors. The residual is drawn by inverting the empirical distribution of those 15 residuals, the degree-0 lower partial moment ratio, with `LPM.ratio` and `LPM.VaR`.

## Metrics

- **Bias** and **RelBiasPct**: the mean of (pooled estimate − truth) over the 30 datasets, and that bias as a percentage of the truth.
- **RMSE**: the root mean squared error of the pooled estimate.
- **Cov95**: the share of the 30 nominal 95% intervals that contain the truth.
- **CI_Width**: the mean interval width.
- **CRPS**: for each dataset, the fair ensemble CRPS of the m imputed values of each missing `y` against its deleted true value, averaged over the missing cells. It rewards imputations that are both accurate and appropriately dispersed; lower is better. `NNS_minus_Comp` is the mean paired difference across datasets (NNS FCS-MI minus the comparator) with a 95% t half-width.

## Results

Output of the full configuration (30 datasets, m = 10):

```
==============================================================================
MULTIPLE IMPUTATION RESULTS (30 independent datasets, nominal 95% CI)
==============================================================================

--- Estimand: Interaction (x1:x2) (true = 0.7500) ---
         Method    Bias RelBiasPct   RMSE Cov95 CI_Width
  Complete data -0.0032       -0.4 0.0398 0.867   0.1378
 Complete cases -0.0421       -5.6 0.0598 0.767   0.1575
       MICE PMM -0.1574      -21.0 0.1648 0.333   0.2706
      MICE CART -0.0891      -11.9 0.1096 0.833   0.2779
        MICE RF -0.1515      -20.2 0.1603 0.767   0.3972
     NNS FCS-MI -0.0755      -10.1 0.0931 0.767   0.2408

--- Estimand: Quadratic (x3^2) (true = 0.4500) ---
         Method    Bias RelBiasPct   RMSE Cov95 CI_Width
  Complete data -0.0015       -0.3 0.0194 0.967   0.0828
 Complete cases -0.0120       -2.7 0.0305 0.867   0.1019
       MICE PMM -0.0621      -13.8 0.0726 0.733   0.1638
      MICE CART -0.0470      -10.5 0.0707 0.800   0.1920
        MICE RF -0.0557      -12.4 0.0740 0.867   0.2375
     NNS FCS-MI -0.0509      -11.3 0.0625 0.867   0.1780

--- Estimand: Mean of Y (true = 1.2625) ---
         Method    Bias RelBiasPct   RMSE Cov95 CI_Width
  Complete data  0.0082        0.7 0.0650 0.967   0.2616
 Complete cases -0.3946      -31.3 0.4007 0.000   0.2541
       MICE PMM -0.0034       -0.3 0.0721 0.967   0.2628
      MICE CART  0.0084        0.7 0.0778 0.933   0.2655
        MICE RF -0.0122       -1.0 0.0711 0.900   0.2701
     NNS FCS-MI -0.0108       -0.9 0.0667 0.933   0.2607

--- Missing-Y Predictive Distribution CRPS (lower is better) ---
     Method Mean_CRPS     NNS_minus_Comp
   MICE PMM    0.4911 -0.1134 +/- 0.0158
  MICE CART    0.4933 -0.1156 +/- 0.0203
    MICE RF    0.4470 -0.0693 +/- 0.0129
 NNS FCS-MI    0.3777             0.0000
```

A rerun of the script reproduces these tables exactly with NNS 14.3 from the `NNS-Beta-Version` branch, R 4.5.0, `mice` 3.16.0, `ranger` 0.16.0, `MASS` 7.3-66 and `rpart` 4.1.27 (x86_64 Linux, reference BLAS). It took about 3 minutes.

## Interpretation

**Mean of `y`.** Complete-case analysis fails here: its bias is −0.3946 (−31%), and none of its 30 intervals contains the truth, because `y` is more often missing when `aux`, and so `y`, is high. All four imputation methods remove that bias, each to within one Monte Carlo standard error of zero, with coverage between 0.900 and 0.967. NNS FCS-MI has the lowest RMSE of the imputation methods (0.0667, against 0.0711 to 0.0778 for `mice` and 0.0650 for complete data) and the narrowest interval.

**Interaction (`x1:x2`).** Every imputation method attenuates the interaction, by 10% to 21%. These biases are 7 to 17 Monte Carlo standard errors from zero, so the attenuation is systematic. NNS FCS-MI and MICE CART are the least biased (−0.0755 and −0.0891), and NNS FCS-MI has the lowest RMSE (0.0931, against 0.1096 for CART), but the bias gap between them is about one Monte Carlo standard error. Coverage is below nominal for every imputation method: 0.833 for CART, 0.767 for NNS FCS-MI and RF, and 0.333 for PMM; the NNS interval is 13% narrower than CART's. Even the complete-data fit covers only 0.867 here. Complete-case analysis is less biased (−0.0421) and has lower RMSE (0.0598) than any imputation method.

**Quadratic (`x3^2`).** The imputation methods attenuate the curvature by 10% to 14%. NNS FCS-MI has the lowest RMSE (0.0625, against 0.0707 to 0.0740), and MICE CART the smallest bias (−0.0470, against −0.0509 for NNS FCS-MI), a gap well within Monte Carlo error. NNS FCS-MI and MICE RF have the highest coverage of the imputation methods (0.867), and the NNS interval is 25% narrower than RF's. Complete-case analysis again has a lower RMSE (0.0305) than any imputation method.

**Imputed values of `y`.** NNS FCS-MI has the lowest CRPS for the missing responses: 0.3777, against 0.4470 for MICE RF, 0.4911 for PMM and 0.4933 for CART, which is 15% to 23% lower. The paired 95% intervals for the difference exclude zero against all three: −0.1134 ± 0.0158 for PMM, −0.1156 ± 0.0203 for CART and −0.0693 ± 0.0129 for RF.

**Overall.** In this design NNS FCS-MI produces the most accurate imputed responses, and the lowest RMSE of the four imputation methods for all three estimands. Like the `mice` methods, it attenuates the interaction and the curvature, and its interaction coverage is below nominal. Imputation pays off for the mean of `y`, where complete-case analysis is badly biased. For the two regression coefficients, complete-case analysis is more accurate than any of the imputation methods in this design.

## Limits of this evidence

- The results come from one data-generating process, sample size and missingness design. The `mice` methods run with their defaults apart from `m`, `maxit = 5` and the seed; NNS FCS-MI uses the settings fixed in the script.
- With 30 datasets, coverage moves in steps of 0.033. Its Monte Carlo standard error is about 0.04 at a true coverage of 0.95 and about 0.08 at 0.77.
- Monte Carlo standard errors of the biases, derived from the Bias and RMSE columns, are 0.004 to 0.014.
- The CRPS scores the imputed values of `y` against the deleted values, a different target from the coefficient tables, so a method can rank differently on the two.

## Reproducing the results

The script needs NNS, `mice`, `ranger`, `MASS` and `rpart`, and reads no files:

```bash
Rscript examples/NNS_FCS_MI_vs_MICE_benchmark.R
```

Set `FAST_TEST <- TRUE` at the top of the script for a 5-dataset smoke test with m = 5, which takes about 20 seconds.

`K_RES <- 20L` and `CV_FOLDS <- 5L` in the configuration block are not used by the code. The residual neighbourhood is the `nns_fcs_mi()` default, `k_res = 15L`, and `stack_fit()` sets the 5 `NNS.stack` folds itself. The results above use those values.

## Further reading

- [Worked example: bootstrapped NNS 1-NN versus MICE PMM](NNS_MI_vs_MICE.md)
- [Objective-dependent imputation study (PDF)](NNS_Objective_Dependent_Imputation.pdf) and its [R Markdown source](NNS_Objective_Dependent_Imputation.Rmd)
- Rubin, D.B. (1987). *Multiple Imputation for Nonresponse in Surveys.* Wiley.
- Barnard, J. & Rubin, D.B. (1999). Small-sample degrees of freedom with multiple imputation. *Biometrika*, 86(4), 948–955.
- MacKinnon, J.G. & White, H. (1985). Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties. *Journal of Econometrics*, 29(3), 305–325.
- Ferro, C.A.T. (2014). Fair scores for ensemble forecasts. *Quarterly Journal of the Royal Meteorological Society*, 140(683), 1917–1923.
- van Buuren, S. & Groothuis-Oudshoorn, K. (2011). mice: Multivariate Imputation by Chained Equations in R. *Journal of Statistical Software*, 45(3), 1–67.
