The 7 Reasons Most Econometric Investments Fail: NNS Contributions
Towards Solutions
================

- [Introduction](#introduction)
- [Pitfall \#1: Structured data](#pitfall-1-structured-data)
- [Pitfall \#2: Correlations and
  betas](#pitfall-2-correlations-and-betas)
- [Pitfall \#3: Variance adjudication and the causality
  fallacy](#pitfall-3-variance-adjudication-and-the-causality-fallacy)
- [Pitfall \#4: Specification and interaction
  search](#pitfall-4-specification-and-interaction-search)
- [Pitfall \#5: p-values](#pitfall-5-p-values)
- [Pitfall \#6: Training-set
  overfitting](#pitfall-6-training-set-overfitting)
- [Pitfall \#7: Test-set overfitting](#pitfall-7-test-set-overfitting)
- [Summary](#summary)
- [Reproduce](#reproduce)

This page refreshes an archived note with NNS 14.3.1. Every simulation
sets its own seed, and the printed values and figures below come from
this build; several differ from the archived page, which was produced
with earlier versions of NNS.

## Introduction

Marcos López de Prado shared a presentation titled *The 7 Reasons Most
Econometric Investments Fail*. It is a wholesale identification of the
misuse of traditional statistical methods in quantitative finance. The
report is at <https://ssrn.com/abstract=3373116>, and a video of the
presentation at <https://www.youtube.com/watch?v=BRUlSm4gdQ4>.

This note is not an argument against any of the points Marcos raises. It
illustrates how NNS, and research with David Nawrocki and Hrishikesh
Vinod, address these issues, using his examples for each pitfall.

## Pitfall \#1: Structured data

NNS does not use standard transformations to achieve stationarity. It is
based on a hierarchical and partitional clustering method that preserves
the original covariance matrix. Unstructured, categorical and other
non-numeric data are encoded for analysis.

### NNS clustering

Below is an example of the partitioning method based on partial moment
quadrants. Each observation is labelled sequentially by the quadrant it
resides in. A useful analogy is a leaf, labelled from the trunk of the
tree through the successively smaller branches that lead to it.

``` r
set.seed(123)
x <- rnorm(100)
y <- rnorm(100)
partition <- NNS.part(x, y, Voronoi = TRUE)
```

<img src="7_Econometric_Reasons_files/figure-gfm/partition-1.png" style="display: block; margin: auto;" />

``` r
partition$order
#> [1] 2
head(partition$dt, 10)
#>              x           y quadrant prior.quadrant
#> 1  -0.56047565 -0.71040656      q42             q4
#> 2  -0.23017749  0.25688371      q23             q2
#> 3   1.55870831 -0.24669188      q31             q3
#> 4   0.07050839 -0.34754260      q41             q4
#> 5   0.12928774 -0.95161857      q34             q3
#> 6   1.71506499 -0.04502772      q13             q1
#> 7   0.46091621 -0.78490447      q34             q3
#> 8  -1.26506123 -1.66794194      q44             q4
#> 9  -0.68685285 -0.38022652      q42             q4
#> 10 -0.44566197  0.91899661      q21             q2
partition$regression.points
#>   quadrant          x          y
#> 1       q1  0.6555979  0.3291771
#> 2       q2 -0.4719042  0.7260251
#> 3       q3  0.8449383 -0.7614798
#> 4       q4 -0.5374083 -0.7495580
```

The output lists the order of partitioning, each observation with its
quadrant label (the first ten of 100 are shown), and the regression
point of each quadrant.

### NNS covariance

Next is the covariance matrix from the partial moment quadrants:

- co-upper partial moment, CUPM (upper right);
- co-lower partial moment, CLPM (lower left);
- divergent lower partial moment, DLPM (lower right);
- divergent upper partial moment, DUPM (upper left).

Adding the CLPM and CUPM off-diagonals and subtracting the DLPM and DUPM
off-diagonals gives the covariance of $x$ and $y$. This matters because
it permits different objective functions for each part, rather than only
manipulating the entire covariance matrix. For more on partial moments
as the elements of variance, and further equivalences with traditional
measures, see [Elements of
Variance](https://www.linkedin.com/pulse/elements-variance-fred-viole/).

``` r
A <- cbind(x, y)
pm <- PM.matrix(LPM_degree = 1, UPM_degree = 1, target = "mean",
                variable = A, pop_adj = TRUE)
pm
#> $cupm
#>           x         y
#> x 0.4299250 0.1033601
#> y 0.1033601 0.5411626
#> 
#> $dupm
#>           x         y
#> x 0.0000000 0.1469182
#> y 0.1560924 0.0000000
#> 
#> $dlpm
#>           x         y
#> x 0.0000000 0.1560924
#> y 0.1469182 0.0000000
#> 
#> $clpm
#>           x         y
#> x 0.4033078 0.1559295
#> y 0.1559295 0.3939005
#> 
#> $cov.matrix
#>             x           y
#> x  0.83323283 -0.04372107
#> y -0.04372107  0.93506310
cov(A)
#>             x           y
#> x  0.83323283 -0.04372107
#> y -0.04372107  0.93506310
all.equal(pm$cov.matrix, cov(A), check.attributes = FALSE)
#> [1] TRUE
```

## Pitfall \#2: Correlations and betas

NNS determines nonlinear relationships between variables. See [Nonlinear
Correlation and Dependence Using NNS](https://ssrn.com/abstract=3010414)
for a full demonstration. NNS regressions are not dominated by outliers
and estimate partial derivatives in the presence of noise; see
[Nonparametric Regression Using Clusters](http://rdcu.be/tz0J).

Below are Marcos’ two examples, a linear and a nonlinear relationship,
with the NNS correlation and dependence of each.

``` r
set.seed(123)
x <- rnorm(1000)
y <- rnorm(1000)
e <- rnorm(1000)
y <- 100 * x + e
linear <- NNS.dep(x, y, print.map = TRUE)
```

<img src="7_Econometric_Reasons_files/figure-gfm/linear-1.png" style="display: block; margin: auto;" />

``` r
linear
#> $Correlation
#> [1] 0.9989741
#> 
#> $Dependence
#> [1] 0.9989741
```

``` r
y <- 100 * abs(x) + e
absolute <- NNS.dep(x, y, print.map = TRUE)
```

<img src="7_Econometric_Reasons_files/figure-gfm/absolute-1.png" style="display: block; margin: auto;" />

``` r
absolute
#> $Correlation
#> [1] 0.01409923
#> 
#> $Dependence
#> [1] 0.9936648
```

For the linear relationship, correlation and dependence are both 0.999.
For $y = 100|x| + e$, the correlation is 0.014, near zero, while the
dependence is 0.994.

## Pitfall \#3: Variance adjudication and the causality fallacy

Regression is not the wrong tool per se; what is regressed, and how,
matters more. NNS regression is meant for extrapolation as well as
interpolation; see [Nonparametric Regression Using
Clusters](http://rdcu.be/tz0J). The [NNS forecasting
presentation](https://ssrn.com/abstract=3382300) uses NNS regressions
for forecasting, and the [sunspots
example](https://ovvo-financial.github.io/NNS/examples/Sunspots_example.html)
compares NNS with a Keras LSTM.

## Pitfall \#4: Specification and interaction search

NNS can also consider missing interaction effects. The clustering in
`NNS.part` is the basis for `NNS.reg`, which bridges the supervised and
unsupervised learning branches in the image below.

<figure>
<img src="7_Econometric_Reasons_ml_map.png"
alt="Machine learning branches with the NNS function that covers each" />
<figcaption aria-hidden="true">Machine learning branches with the NNS
function that covers each</figcaption>
</figure>

### NNS machine learning

For comparisons with other machine learning methods on classical problem
sets, see [Classification Using NNS Clustering
Analysis](https://ssrn.com/abstract=2864711). For a comparison of
`NNS.stack`, also built on the NNS clustering and regression methods,
with other inference methods, see [Partitional Estimation Using Partial
Moments](https://papers.ssrn.com/abstract=3592491).

Below is Marcos’ example of a missing interaction term. `NNS.stack` is
fit on 1,000 observations of two regressors without the interaction
term, and its estimates on 1,000 new observations are compared with the
noise-free values.

``` r
set.seed(123)
x_1 <- rnorm(1000)
x_2 <- rnorm(1000)
e <- rnorm(1000)
y <- 100 * x_1 + 100 * x_2 + 100 * (x_1 * x_2) + e

# New test data
set.seed(321)
test.x_1 <- rnorm(1000)
test.x_2 <- rnorm(1000)

nns.estimates <- NNS.stack(cbind(x_1, x_2), y,
                           IVs.test = cbind(test.x_1, test.x_2),
                           status = FALSE)$stack
actual.values <- 100 * test.x_1 + 100 * test.x_2 + 100 * (test.x_1 * test.x_2)

op <- par(mar = c(4, 4, 1, 1), mgp = c(2.4, 0.6, 0), col.axis = muted,
          col.lab = muted, fg = rule, las = 1, tcl = -0.25)
plot(nns.estimates, actual.values, pch = 16, cex = 0.5, col = blue,
     xlab = "NNS.stack estimate", ylab = "Actual value")
```

<img src="7_Econometric_Reasons_files/figure-gfm/interaction-1.png" style="display: block; margin: auto;" />

``` r
par(op)
cor(nns.estimates, actual.values)
#> [1] 0.9764261
```

The correlation between the estimates and the actual values on the new
data is 0.976.

## Pitfall \#5: p-values

We identify a problem with p-values: the power of the test is ignored.
NNS proposes a solution based on degree-1 lower partial moment CDFs. The
image below, from the paper, shows a decreasing $\beta$, that is,
increasing power (blue), and p-values (red) that fall to significant
levels almost immediately. The full paper is [Continuous CDFs and ANOVA
with NNS](https://ssrn.com/abstract=3007373).

<figure>
<img src="7_Econometric_Reasons_pvalue_power.png"
alt="Power, NNS certainty and p-values against the difference in means, from the paper" />
<figcaption aria-hidden="true">Power, NNS certainty and p-values against
the difference in means, from the paper</figcaption>
</figure>

### NNS feature importance

In the example below, the NNS dimension reduction regression separates
the regressors that carry the signal from 45 noisy regressors.
`NNS.stack` finds the correlation threshold that separates them.

``` r
# Noisy regressor example from
# http://www.win-vector.com/blog/2016/05/pcr_part1_xonly/
# Even and odd variables bring in noisy images of two different signals.
mkData <- function(n) {
  for (group in 1:10) {
    # y is the sum of two effects yA and yB
    yA <- rnorm(n)
    yB <- rnorm(n)
    if (group == 1) {
      d <- data.frame(y = yA + yB + rnorm(n))
      code <- "x"
    } else {
      code <- paste0("noise", group - 1)
    }
    yS <- list(yA, yB)
    # These variables are correlated with y in group 1,
    # but only with each other (and not y) in the other groups.
    for (i in 1:5) {
      vi <- yS[[1 + (i %% 2)]] + rnorm(nrow(d))
      d[[paste(code, formatC(i, width = 2, flag = 0), sep = ".")]] <- ncol(d) * vi
    }
  }
  d
}

set.seed(12345)
dTrain <- mkData(1000)
dTest <- mkData(1000)

# Find the threshold and store it
optimal.threshold <- NNS.stack(dTrain[, -1], dTrain[, 1], method = 2,
                               dim.red.method = "cor",
                               status = FALSE)$NNS.dim.red.threshold
optimal.threshold
#> [1] 0.0963202
```

``` r
# Synthetic regressor equation at the threshold; only nonzero rows printed
synthetic <- NNS.reg(dTrain[, -1], dTrain[, 1], dim.red.method = "cor",
                     threshold = optimal.threshold, plot = TRUE,
                     smooth = TRUE)$equation
```

<img src="7_Econometric_Reasons_files/figure-gfm/synthetic-1.png" style="display: block; margin: auto;" />

``` r
synthetic <- as.data.frame(synthetic)
synthetic[synthetic$Coefficient != 0, ]
#>       Variable Coefficient
#> 1         x.01   0.4064923
#> 2         x.02   0.3623050
#> 3         x.03   0.4342246
#> 4         x.04   0.3943531
#> 5         x.05   0.4009567
#> 18   noise3.03  -0.0963202
#> 51 DENOMINATOR   6.0000000
```

The coefficients are Spearman correlations with y, set to zero when they
are smaller in size than the threshold. At a threshold of 0.0963, the
equation keeps all five signal variables and 1 of the 45 noise variables
(`noise3.03`). The noise variable’s coefficient, -0.0963, is exactly the
threshold in size, so the threshold sits on its correlation.

## Pitfall \#6: Training-set overfitting

NNS has the ability to fit any training set perfectly. However, its
ability to determine signal-to-noise ratios allows NNS to avoid
overfitting; the regression paper [Nonparametric Regression Using
Clusters](http://rdcu.be/tz0J) discusses this in detail.

## Pitfall \#7: Test-set overfitting

The use of *expected* partial moments goes a long way towards addressing
this issue in finance. See [Expected Partial
Moments](https://www.linkedin.com/pulse/expected-partial-moments-fred-viole/)
for the method and its rationale, borrowed from information theory, and
a link to the paper.

## Summary

NNS addresses many of the pressing issues Marcos raises. Questions and
comments are welcome at <ovvo.financial.systems@gmail.com>.

## Reproduce

Build this page from the repository root. It takes under a minute.

``` sh
Rscript examples/build-examples.R 7_Econometric_Reasons.Rmd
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
#> [1] NNS_14.3.1
#> 
#> loaded via a namespace (and not attached):
#>  [1] compiler_4.3.3     fastmap_1.1.1      cli_3.6.6          tools_4.3.3       
#>  [5] htmltools_0.5.7    yaml_2.3.8         Rcpp_1.1.2         rmarkdown_2.25    
#>  [9] highr_0.10         knitr_1.45         xfun_0.41          digest_0.6.34     
#> [13] RcppParallel_6.2.1 rlang_1.3.0        evaluate_1.0.5
```
