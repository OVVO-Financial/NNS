<img src="https://github.com/OVVO-Financial/NNS/raw/NNS-Beta-Version/vignettes/images/NNS_hex_sticker.png" width="150" style="border: none; outline: none; margin: 0; padding: 0; display: block;"/>

# NNS examples

The numbered package vignettes are the **canonical NNS example curriculum**.
They define the statistical narrative, section order, datasets, and intended
interpretation for companion implementations. The Python package follows this
sequence and treats R as the source of truth.

## Canonical package vignettes

| # | Topic | R vignette | Python companion |
|---|---|---|---|
| 01 | Overview | [Overview](https://ovvo-financial.github.io/NNS/articles/NNSvignette_01_Overview.html) | [`01_overview.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/01_overview.py) |
| 02 | Partial Moments | [Partial Moments](https://ovvo-financial.github.io/NNS/articles/NNSvignette_02_Partial_Moments.html) | [`02_partial_moments.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/02_partial_moments.py) |
| 03 | Correlation and Dependence | [Correlation and Dependence](https://ovvo-financial.github.io/NNS/articles/NNSvignette_03_Correlation_and_Dependence.html) | [`03_correlation_and_dependence.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/03_correlation_and_dependence.py) |
| 04 | Normalization and Rescaling | [Normalization and Rescaling](https://ovvo-financial.github.io/NNS/articles/NNSvignette_04_Normalization_and_Rescaling.html) | [`04_normalization_and_rescaling.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/04_normalization_and_rescaling.py) |
| 05 | Sampling and Simulation | [Sampling and Simulation](https://ovvo-financial.github.io/NNS/articles/NNSvignette_05_Sampling.html) | [`05_sampling_and_simulation.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/05_sampling_and_simulation.py) |
| 06 | Comparing Distributions | [Comparing Distributions](https://ovvo-financial.github.io/NNS/articles/NNSvignette_06_Comparing_Distributions.html) | [`06_comparing_distributions.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/06_comparing_distributions.py) |
| 07 | Clustering and Regression | [Clustering and Regression](https://ovvo-financial.github.io/NNS/articles/NNSvignette_07_Clustering_and_Regression.html) | [`07_clustering_and_regression.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/07_clustering_and_regression.py) |
| 08 | Classification | [Classification](https://ovvo-financial.github.io/NNS/articles/NNSvignette_08_Classification.html) | [`08_classification.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/08_classification.py) |
| 09 | Forecasting | [Forecasting](https://ovvo-financial.github.io/NNS/articles/NNSvignette_09_Forecasting.html) | [`09_forecasting.py`](https://github.com/OVVO-Financial/NNS-python/blob/main/examples/vignettes/09_forecasting.py) |

Canonical changes should be made in the R vignette first. A companion port may
use language-appropriate syntax and containers, but should preserve the same
statistical demonstration and interpretation.

## Corrections and current evidence

Read [example corrections and reproducibility](example-corrections.md) before
using the historical applied studies. It lists the five historical PDFs kept
here and the seven removed because a vignette or book chapter now covers their
material, and it links their revised executable companion and
source-provenance notes. The earlier interval-benchmark ranking and unsupported
comparative accuracy claims have been withdrawn. Current results must be
regenerated under the stated validation protocol.

## Applied studies and extended examples

The following material applies NNS to specific problems, comparisons, and
research questions. These examples are useful applications, but they do not
replace the numbered package curriculum.

### Basic statistics

1. [Partial Moment Equivalences](Partial%20Moments%20Equivalences.md) ([R Markdown source](Partial%20Moments%20Equivalences.Rmd))
2. Bayes' Theorem: [book section](https://ovvo-financial.github.io/NNS/book/conditional-probability-and-bayes-theorem.html#bayes-theorem-from-partial-moments), [paper](https://doi.org/10.2139/ssrn.3457377)
3. [Discrete and Continuous Bayes](discrete_and_continuous_bayes.md)
4. CDFs and ANOVA: vignettes [02](https://ovvo-financial.github.io/NNS/articles/NNSvignette_02_Partial_Moments.html) and [06](https://ovvo-financial.github.io/NNS/articles/NNSvignette_06_Comparing_Distributions.html); book chapters [Distribution Theory from Partial Moments](https://ovvo-financial.github.io/NNS/book/distribution-theory-from-partial-moments.html) and [Distribution Comparison](https://ovvo-financial.github.io/NNS/book/distribution-comparison.html)
5. [Bias and Confidence Intervals](Bias_and_CI.md) ([R Markdown source](Bias_and_CI.Rmd))
6. [Partial Moments Estimation Error](https://github.com/OVVO-Financial/Finance/blob/main/Data/Estimation_Error_Replication.md)
7. [Numerical Differentiation](NNS_diff.md)

### Regression

1. [Overview](https://ssrn.com/abstract=3389938)
2. [Curve Fitting](Curve_Fitting.md) ([R Markdown source](Curve_Fitting.Rmd))
3. [Nonparametric Regression Using Clusters](http://rdcu.be/tz0J)
4. [Clustering and Curve Fitting By Line Segments](https://ssrn.com/abstract=2861339)
5. [Regression Residuals: Fitted and Held Out](Regression_Residuals.md) ([R Markdown source](Regression_Residuals.Rmd))
6. Imputation: [worked example](NNS_MI_vs_MICE.md) ([R Markdown source](NNS_MI_vs_MICE.Rmd)), [comparative study (PDF)](NNS_Objective_Dependent_Imputation.pdf), [R Markdown source](NNS_Objective_Dependent_Imputation.Rmd), [chained-equations MI benchmark](NNS_FCS_MI_vs_MICE_benchmark.md)
7. [Classification Against Logistic Regression on a Held-Out Test Set](Logistic_Comparison.md) ([R Markdown source](Logistic_Comparison.Rmd))
8. [Boston Housing](Boston_Housing.md) ([R Markdown source](Boston_Housing.Rmd))

### Dependence and principal components

1. [The Datasaurus Dozen: Dependence That Correlation Misses](DatasaurusDozen.md) ([R Markdown source](DatasaurusDozen.Rmd))
2. [Directional Spectral Decomposition](nns-directional-spectral-decomposition.md)
3. [Directional Markov Regimes and PCA](directional-markov-regimes-pca.md)

### Machine learning

1. [Partitional Estimation Using Partial Moments](https://ssrn.com/abstract=3592491)
2. NNS regression in machine learning: vignettes [07](https://ovvo-financial.github.io/NNS/articles/NNSvignette_07_Clustering_and_Regression.html) and [08](https://ovvo-financial.github.io/NNS/articles/NNSvignette_08_Classification.html); book chapters [Clustering](https://ovvo-financial.github.io/NNS/book/clustering.html), [Nonparametric Regression](https://ovvo-financial.github.io/NNS/book/nonparametric-regression.html) and [Classification](https://ovvo-financial.github.io/NNS/book/classification.html)
3. [Classification Using NNS Clustering Analysis](https://ssrn.com/abstract=2864711)
4. [NNS.boost and XGBoost on the Same Splits](xgboost_example.md) ([R Markdown source](xgboost_example.Rmd))
5. [Time-Series Classification: Six Types of Control Chart](Time_Series_Classification.md) ([R Markdown source](Time_Series_Classification.Rmd))
6. Time-Series Classification II, most similar periods: [S&P 500](Time_Series_Classification_Expanded.md) ([R Markdown source](Time_Series_Classification_Expanded.Rmd)), [Nasdaq](Time_Series_Classification_Expanded--Nasdaq-.md) ([R Markdown source](Time_Series_Classification_Expanded--Nasdaq-.Rmd))
7. [Spiral Matching Example](Spiral%20Matching%20Example.pdf)
8. [MNIST](NNS%20vs%20KNN%20MNIST%20dataset.pdf)

### Time-series forecasting

1. [Overview](https://ssrn.com/abstract=3382300)
2. [Sunspots: NNS.ARMA on the Windows of a Keras LSTM Study](Sunspots_example.md) ([R Markdown source](Sunspots_example.Rmd))
3. [NNS.ARMA and prophet on the Same Forecast Windows](prophet_NNS_comparison.md) ([R Markdown source](prophet_NNS_comparison.Rmd))
4. [Tide Prediction](tides.md) ([R Markdown source](tides.Rmd))
5. [NNS vs. N-HiTS](NNS.ARMA%20vs%20N-Hits.md)
6. [NNS Time-Series Prediction Interval Benchmark](nns_arma_conformal_benchmark_report.md)

### Econometrics

1. [Econometrics Critiques and Solutions](7_Econometric_Reasons.md) ([R Markdown source](7_Econometric_Reasons.Rmd))
2. [NNS.VAR Against a Linear VAR](VAR_example.md) ([R Markdown source](VAR_example.Rmd))
3. Nowcasting: [book section](https://ovvo-financial.github.io/NNS/book/multivariate-forecasting.html#nowcasting-with-nns.var), [paper](https://ssrn.com/abstract=3589816)
4. [Penn World Table: Lagged Direction, Country by Country](PWT.md) ([R Markdown source](PWT.Rmd))
5. [Federal Reserve Causal Identification with Dummy Noise Regressors](Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.md) ([R Markdown source](Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.Rmd), [data](https://github.com/OVVO-Financial/NNS/tree/NNS-Beta-Version/examples/data))
6. [Causal Inference](Causal_Inference_with_NNS_stack.pdf)
7. [Multivariate Fitted Contrasts](Multivariate%20NNS%20Inference.md)

## References

The applied examples are demonstrations rather than exhaustive proofs. See the
[book](https://ovvo-financial.github.io/NNS/book/) and the
[research papers](https://papers.ssrn.com/sol3/cf_dev/AbsByAuth.cfm?per_id=1421356)
for the underlying arguments.
