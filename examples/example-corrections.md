# Example corrections and reproducibility

These corrections accompany the November 2026 implementation and book review.
The numbered R vignettes remain the canonical curriculum. Positive-degree
partial moments retain their directional severity meaning; event probabilities,
uncertainty, and predictive performance require their corresponding definitions
and evidence.

## Corrections to applied examples

| Topic | Correct interpretation or revised procedure |
|---|---|
| Multivariate fitted contrasts | Describe conditional associations and heterogeneity. Resample sampling units and refit the model to include fitting uncertainty; do not compare a fixed-fit contrast bootstrap to an OLS coefficient interval as if they had the same target. The editable [workflow](Multivariate%20NNS%20Inference.md) now refits. |
| Time-series interval comparison | Tune on past data and score an explicit future horizon. Match forecast origins and available lags. The invalid historical ranking is withdrawn; the [corrected report](nns_arma_conformal_benchmark_report.md) links executable source. Three interval summary points do not identify a native predictive density. |
| MNIST and machine-learning claims | The supplied PDF's NNS score is one reported run; it does not include a matched kNN fit establishing a 75% error reduction. Those comparative and general dimensionality claims are withdrawn pending common splits, preprocessing, tuning, metrics, and repeated runs. |
| Five-way ranking | Normalized degree-one UPMs are shares of above-target deviation severity. They are not probabilities of winning a race. Sampling winners using those same shares merely reproduces the supplied weights; it does not validate their event-frequency interpretation. |
| Partitional estimation | For `rnorm(n) + runif(n)`, mean noise is 0.5. The conditional mean is `f(x) + 0.5`, or use `runif(n) - 0.5` to target `f(x)`. Compare all fitted methods on a common held-out set; random-forest OOB error and NNS training error are different assessments. |
| Dependence permutation output | Shuffled-statistic quantiles are a null reference distribution under exchangeability, not a confidence interval for population dependence. Specify dependence-preserving resampling for serial or clustered data. |
| Independent 3-D copula output | Page 9 of `Nonlinear_Correlation_and_Dependence_Using_NNS.pdf`, since removed, printed `0.09571785` for `set.seed(123); x <- rnorm(1000); y <- rnorm(1000); z <- rnorm(1000); NNS.copula(cbind(x,y,z))`. The reviewed implementation returns `0.197845241162`; the revised companion recomputes it. This descriptive finite-sample score is not a p-value or an independence threshold. The population event mass `2 * (1/2)^3` at independent marginal medians is a different quantity. |
| Copula sampling | Degree-zero marginal transforms or an explicitly randomized probability transform at atoms target frequency. Positive-degree inverses change the marginal law; their directional geometry does not imply preservation of the original marginal distribution. |
| Iris classification | Rows 141:150 are all virginica. Vignette08 now uses a seeded stratified split, removes historical perfect-accuracy output, and makes class decoding explicit. |
| Derivative summaries | Quantiles across fitted derivatives describe heterogeneity over evaluation locations. Sampling uncertainty requires resampling and refitting with a design appropriate to the observations. Smoothness and admissible local steps still matter. |
| Normalization | Positive constant multiplication of columns preserves Pearson correlation; a negative multiplier reverses its sign. Changing portfolio weights is a separate operation. Check scaling-factor signs before interpreting transformed associations. |
| Forecast period selection | Periods selected using a test window make that window validation. Vignette09 now selects periods within the training prefix, reserves the final observations for testing, and computes current outputs rather than printing stale values. |
| Noisy differentiation | Adding frozen real noise to a complex-valued evaluation leaves the imaginary part unchanged. Tiny complex-step error in that construction is not evidence of generic noise robustness. A reproducible noise generator, complex-input contract, and repeated evaluation protocol are required. |

## Historical HTML output regeneration

Issue #72 tracks the 19 archived HTML pages below. Each has been rebuilt,
refreshed or retired. A rebuilt or refreshed page has an R Markdown source,
rendered to Markdown by `Rscript examples/build-examples.R`; the site renders
that Markdown to HTML at the page's original address. The documentation
workflow does not rerun the analyses. A retired page's address redirects to
the vignette that replaces it.

Rebuilt:

- [x] [Datasaurus Dozen](DatasaurusDozen.md): the archived mutual information passed the stacked coordinates `rbind(x, y)` as joint counts, so it measured how the ratio of x to y varies between points. The rebuild estimates it from a joint histogram, shows how its verdicts move with the bin count, and compares every measure with its permutation distribution. The archived NNS dependence, distance correlation and ξ values reproduce to the printed digits. Source: [R Markdown](DatasaurusDozen.Rmd); data: [DatasaurusDozen.tsv](data/DatasaurusDozen.tsv).
- [x] [Macroeconomic causal analysis](Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.md): rebuilt in December 2026 without the retired `NNS.nowcast`. `NNS.VAR` aligns a dated FRED snapshot, and `NNS.caus` indices at stated lags are compared with dummy regressors that make each Fed variable's monthly moves in random order. Source: [R Markdown](Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.Rmd).
- [x] [Penn World Table](PWT.md): the archived page read a third element from `NNS.caus`, which returns two named directions, so every country's direction was missing. The rebuild reads both directions by name, uses PWT 10.01 growth rates, tests each country with the circular-shift test against the count chance would give, and takes capital coordinates from the `maps` package. Source: [R Markdown](PWT.Rmd).
- [x] [Bias and confidence intervals](Bias_and_CI.md): the archived page took `LPM.ratio(1, mean(x), x) = 0.5` as evidence of no bias, but it holds in every sample by the definition of the mean, and it set the upper limit with a tail of 0.25. The rebuild shows that degree 0 is the empirical distribution function, averages it over 10,000 samples, and checks interval coverage on the law school data: percentile and BCa intervals cover the population correlation in about 95% of samples, degree-1 limits in about 83%. Source: [R Markdown](Bias_and_CI.Rmd).
- [x] [Regression residuals](Regression_Residuals.md): the archived page passed the training rows as test rows and overwrote the stacked predictions with fitted values. The rebuild shows fitted residuals beside leave-one-out predictions. Source: [R Markdown](Regression_Residuals.Rmd).
- [x] [VAR alternative](VAR_example.md): the archived page called arguments that no longer exist, read undated files and ranked methods on one 12-quarter window. The rebuild reads a dated FRED snapshot, chooses `NNS.VAR`'s lag on earlier forecast origins, and scores `NNS.VAR`, a linear VAR, ARIMA and a no-change forecast on 37 later origins. Source: [R Markdown](VAR_example.Rmd).
- [x] [NNS vs. XGBoost](xgboost_example.md): the archived page passed parameter names that XGBoost does not use, computed AUC from rounded predictions, compared splits with an unpaired test and stopped XGBoost after two rounds on the mushroom data. The rebuild fits `NNS.boost`, cross-validated XGBoost, logistic regression and the majority class on the same 50 splits of the German credit data and compares paired differences with the Nadeau–Bengio correction; on the mushroom data both methods classify every test mushroom correctly. Source: [R Markdown](xgboost_example.Rmd).
- [x] [Six-class time series](Time_Series_Classification.md): the archived accuracies, 98.33% on one split and 98.62% over 100, are exactly those of a nearest-neighbour classifier with Euclidean distance on the raw series; the current `NNS.reg` rescales each time point and gives 97.5% with the same call. The rebuild uses `type = "CLASS"`, reads the data from the `rucrdtw` package, reproduces the archived splits with R's sampler from before version 3.6.0, and scores three `NNS.reg` settings and two nearest-neighbour classifiers on the same 100 splits. Source: [R Markdown](Time_Series_Classification.Rmd).
- [x] [Tides](tides.md): the archived page read `tides.RDS`, which is not in the repository. The rebuild uses the six-minute water levels on the data branch, saved with a preparation script that checks them: the levels are in feet, and the file's `dt` column is US Eastern local time without a zone, so readings are dated from its GMT columns. Every choice is made on the readings before 15 July 2019. The same `NNS.ARMA.optim` search again gives a squared correlation of 0.953 on the 17 test days; the page adds RMSE and MAE, a harmonic regression on the theoretical tidal frequencies, NOAA's published prediction and the coverage of the prediction intervals. Source: [R Markdown](tides.Rmd); data: [tides_6min.csv.gz](data/tides_6min.csv.gz), [provenance](data/tides_provenance.txt).
- [x] [Sunspots](Sunspots_example.md): the archived page trained NNS on every month before each window, while the LSTM it compared with trained on the 600 months before it. The rebuild forecasts the same eleven 120-month windows both ways, with periods and model chosen on the last 120 of each window's training months, and adds three forecasts that need no tuning. NNS averages an RMSE of 31.8 with all earlier months (32.1 on the archived page) and 48.5 with the LSTM's 600 months, against 34.4 reported for the LSTM, which is not rerun. Source: [R Markdown](Sunspots_example.Rmd).
- [x] [Logistic regression](Logistic_Comparison.md): the archived page's RetailMart data, from the book *Data Smart*, are not in the repository, and the page showed no code creating its training objects. The rebuild uses the Pima diabetes training and test sets in `MASS`, takes predictors and outcomes from the same rows, and compares `NNS.stack` (with its defaults and with the archived settings), logistic regression, a random forest and the majority class on the same 332 test women, with McNemar and DeLong tests. Logistic regression is the most accurate here: 80.1%, against 76.8% for `NNS.stack` with its defaults. Source: [R Markdown](Logistic_Comparison.Rmd).
- [x] [Prophet comparison](prophet_NNS_comparison.md): the archived page scored its second and third S&P 500 years against the 252 trading days before each forecast origin rather than the year forecast, chose the NNS period for the Peyton Manning page views by its error on the test year, and gave prophet the time stamps 1, 2, 3, … instead of dates. The rebuild reads saved retail sales (FRED) and SPY prices (Yahoo Finance) for the archived page's dates and R's `lynx` data, and leaves out the Peyton Manning series. Both methods tune on the same validation window, and prophet may add the periods `NNS.seas` finds. Tuned, NNS has the lower RMSE in 4 of the 5 test windows, one of them by 0.7%; the archived NNS settings beat prophet's defaults in all 5; repeating the last price beats both tuned forecasts in one of the three SPY years. Source: [R Markdown](prophet_NNS_comparison.Rmd); data: [fetch script](data/fetch_prophet_comparison.R).

Refreshed (same examples, current output):

- [x] [Boston Housing](Boston_Housing.md): same seeded split. The stacked RMSE is now 3.66 (2.96 on the archived page); the random forest reproduces its 2.37, and a linear regression (4.00) is added for reference. Source: [R Markdown](Boston_Housing.Rmd).
- [x] [Curve fitting](Curve_Fitting.md): the sine example's code is unchanged, with its source saved and the figure redrawn. Source: [R Markdown](Curve_Fitting.Rmd).
- [x] [S&P 500 matching](Time_Series_Classification_Expanded.md) and [Nasdaq matching](Time_Series_Classification_Expanded--Nasdaq-.md): both read dated Yahoo Finance snapshots through 11 December 2026 ([fetch script](data/fetch_yahoo_indices.R)) and share one source for the analysis ([similar_periods_child.Rmd](similar_periods_child.Rmd)). The self-match is shown separately, every candidate has a complete follow-up window that ends before the current year, and the figures put both paths on one scale. Sources: [S&P 500](Time_Series_Classification_Expanded.Rmd), [Nasdaq](Time_Series_Classification_Expanded--Nasdaq-.Rmd).
- [x] [Seven econometric reasons](7_Econometric_Reasons.md): every simulation sets its seed and every value and figure is reprinted from NNS 14.3.1. The dimension-reduction threshold is now 0.0963 (0.36 on the archived page); at it the equation keeps all five signal variables and the one noise variable whose correlation equals the threshold. Source: [R Markdown](7_Econometric_Reasons.Rmd).

Retired:

- [x] Archived overview (`NNSvignette_Overview.html`): retired in favor of [Vignette 01](https://ovvo-financial.github.io/NNS/articles/NNSvignette_01_Overview.html). The old address redirects there.
- [x] Archived correlation and dependence examples (`NNS_correlation_and_dependence.html`): retired in favor of [Vignette 03](https://ovvo-financial.github.io/NNS/articles/NNSvignette_03_Correlation_and_Dependence.html), which now includes the gallery of shapes. The old address redirects there.

Each rebuilt or refreshed page states its data provenance, prints its package
versions and gives its build command. The book text corrections, the
independent three-variable copula erratum and the current executable vignette
sources are addressed separately.

## Current studies

- [x] [Chained-equations MI benchmark](NNS_FCS_MI_vs_MICE_benchmark.md): kept as published. An independent full run of its 30 datasets with 10 imputations reproduced its tables, including the mean NNS CRPS of 0.3766.
- [x] [Worked imputation example](NNS_MI_vs_MICE.md): now rendered from [R Markdown](NNS_MI_vs_MICE.Rmd). With NNS 14.3.1 the pooled slopes are 0.4603 for NNS and 0.4643 for predictive mean matching, against 0.4618 with no data missing. The page reruns the archived example with R's sampler from before version 3.6.0: all 20 PMM slopes then match the archive, whose pooled slope was 0.4507, while NNS pools 0.4512 against the archived 0.4521 because `NNS.reg` has changed since.
- [x] [Objective-dependent imputation](NNS_Objective_Dependent_Imputation.pdf): the PDF is rebuilt from its [R Markdown source](NNS_Objective_Dependent_Imputation.Rmd) at its original settings, 50 masks and 30 independent datasets, with NNS 14.3.1 in place of 14.2; the simulations raise no warnings. The NNS fits differ slightly between the two versions, so most tables change in their later digits, and four comparisons change. In the fixed-dataset design, the paired CRPS intervals now favor NNS residual sampling over PMM in the linear scenario as well, and the lowest point-prediction RMSE in the quadratic scenario now belongs to the stack plus local mean residual rather than the CV+ law mean. Across independent datasets, NNS residual sampling's CRPS is now significantly lower than random-forest imputation's in every condition, and no longer significantly lower than PMM's in the quadratic condition with s = 0.25. The worked example's table references now match the PDF.
- [x] [Partial moment equivalences](Partial%20Moments%20Equivalences.md): now rendered from [R Markdown](Partial%20Moments%20Equivalences.Rmd), with PerformanceAnalytics in the install line; its skewness and kurtosis equal the partial-moment formulas. Two printed values changed. `NNS.moments(x, population = FALSE)` now gives the adjusted Fisher–Pearson skewness, 0.0614; the archived page's 0.0624 used the population standard deviation in that formula. `NNS.mode(x)` gives −0.355 (−0.413 on the archived page).
- [x] [NNS vs. N-HiTS](NNS.ARMA%20vs%20N-Hits.md): kept as an NNS example, with its figure linked from this folder. Its table quotes the neural models' scores from separate sources; ranking them needs every model fitted on the same data.
- [ ] [Prediction-interval benchmark](nns_arma_conformal_benchmark_report.md): the corrected design is kept. The report now gives the measured cost of the full run, about 8.5 CPU-hours a seed, and reports no ranking until that run is made.
- [x] The [differentiation](NNS_diff.md), [multivariate inference](Multivariate%20NNS%20Inference.md), [discrete and continuous Bayes](discrete_and_continuous_bayes.md), [directional spectral decomposition](nns-directional-spectral-decomposition.md) and [directional Markov regimes](directional-markov-regimes-pca.md) examples are linked from the [index](index.md).

## Published PDF source status

Twelve PDFs were published here without their editable sources, which were not
present in the audited repository. In December 2026 the seven whose material a
package vignette or book chapter now covers were removed; they remain in the
repository's history. The other five are kept as historical documents.
[revised-companions.Rmd](revised-companions.Rmd) is an explicitly revised,
executable companion, **not a reconstruction of the original authors' source**.
It provides corrected demonstrations and clear limits for all twelve.

Kept:

| Historical PDF | Revised companion section |
|---|---|
| `5_way_rank_probabilities_using_R.pdf` | Severity shares and winner frequencies |
| `NNS vs KNN MNIST dataset.pdf` | A reproducible MNIST comparison contract |
| `Spiral Matching Example.pdf` | Geometric matching |
| `Nonlinear_FWL.pdf` | Residualization and conditional targets |
| `Causal_Inference_with_NNS_stack.pdf` | Predictive contrasts and identification |

No vignette or book chapter covers the five-way ranking. The book's
[Distribution Comparison](https://ovvo-financial.github.io/NNS/book/distribution-comparison.html)
chapter gives the pairwise exceedance probability P(X > Y), not rank
probabilities across several variables.

Removed:

| Former PDF | Now covered by | Revised companion section |
|---|---|---|
| `Bayes' Theorem From Partial Moments.pdf` | Book: [Bayes' Theorem from Partial Moments](https://ovvo-financial.github.io/NNS/book/conditional-probability-and-bayes-theorem.html#bayes-theorem-from-partial-moments); a [paper of the same title](https://doi.org/10.2139/ssrn.3457377) is on SSRN | Conditional event probabilities |
| `Continuous_CDFs_and_ANOVA_with_NNS.pdf` | Vignettes [02](https://ovvo-financial.github.io/NNS/articles/NNSvignette_02_Partial_Moments.html) and [06](https://ovvo-financial.github.io/NNS/articles/NNSvignette_06_Comparing_Distributions.html); book: [Distribution Theory from Partial Moments](https://ovvo-financial.github.io/NNS/book/distribution-theory-from-partial-moments.html), [Distribution Comparison](https://ovvo-financial.github.io/NNS/book/distribution-comparison.html) | Frequency, severity, and comparison targets |
| `Nonlinear_Correlation_and_Dependence_Using_NNS.pdf` | Vignette [03](https://ovvo-financial.github.io/NNS/articles/NNSvignette_03_Correlation_and_Dependence.html); book: [Why Correlation Fails](https://ovvo-financial.github.io/NNS/book/why-correlation-fails.html), [Directional Dependence](https://ovvo-financial.github.io/NNS/book/directional-dependence.html), [Copula Interpretation](https://ovvo-financial.github.io/NNS/book/copula-interpretation.html) | Directional dependence and null calibration |
| `Normalization.pdf` | Vignette [04](https://ovvo-financial.github.io/NNS/articles/NNSvignette_04_Normalization_and_Rescaling.html) | Positive scaling and association |
| `Partitional_Estimation_Using_Partial_Moments.pdf` | Book: [Recursive Mean-Split Estimation](https://ovvo-financial.github.io/NNS/book/recursive-mean-split-estimation.html), [Nonparametric Regression](https://ovvo-financial.github.io/NNS/book/nonparametric-regression.html); a [paper of the same title](https://ssrn.com/abstract=3592491) is on SSRN | A correctly centered regression target |
| `Machine_Learning.pdf` | Vignettes [07](https://ovvo-financial.github.io/NNS/articles/NNSvignette_07_Clustering_and_Regression.html) and [08](https://ovvo-financial.github.io/NNS/articles/NNSvignette_08_Classification.html); book: [Clustering](https://ovvo-financial.github.io/NNS/book/clustering.html), [Nonparametric Regression](https://ovvo-financial.github.io/NNS/book/nonparametric-regression.html), [Classification](https://ovvo-financial.github.io/NNS/book/classification.html) | Held-out classification |
| `NNS ARMA.pdf` | Vignette [09](https://ovvo-financial.github.io/NNS/articles/NNSvignette_09_Forecasting.html); book: [Nonparametric Time Series Models](https://ovvo-financial.github.io/NNS/book/nonparametric-time-series-models.html) | Training, validation, and test chronology |

The [rendered companion](https://ovvo-financial.github.io/NNS/examples/revised-companions.html) is rebuilt by the documentation workflow. Build it locally with:

```sh
Rscript examples/build-revised-companions.R
```

The build records `sessionInfo()` and the NNS version. Original source recovery
remains a provenance task: when those sources are available, add them with their
assets and build instructions rather than representing revised material as an
exact source restoration. Historical numerical tables are not carried forward
as current validation results.
