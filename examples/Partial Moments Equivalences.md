Partial Moments Equivalences
================

- [Installation](#installation)
- [Setup](#setup)
- [Mean](#mean)
- [Variance](#variance)
- [Standard Deviation](#standard-deviation)
- [First 4 Moments](#first-4-moments)
- [Statistical Mode of a Continuous
  Distribution](#statistical-mode-of-a-continuous-distribution)
- [Covariance](#covariance)
- [Covariance Elements and Covariance
  Matrix](#covariance-elements-and-covariance-matrix)
- [Pearson Correlation](#pearson-correlation)
- [Skewness](#skewness)
- [UPM / LPM Ratio](#upm--lpm-ratio)
- [Kurtosis](#kurtosis)
- [CDFs (Discrete and Continuous)](#cdfs-discrete-and-continuous)
- [Copulas](#copulas)
- [Numerical Integration](#numerical-integration)
- [Bayes’ Theorem](#bayes-theorem)
- [Reproduce](#reproduce)
- [References](#references)

Why is it necessary to parse variance with partial moments? The
additional information generated from partial moments permits a level of
analysis simply not possible with traditional summary statistics.

Below are some basic equivalences demonstrating partial moments’ role as
the elements of variance.

## Installation

The skewness and kurtosis comparisons use the `PerformanceAnalytics`
package.

``` r
install.packages(c("NNS", "PerformanceAnalytics"))
```

## Setup

``` r
library(NNS)
set.seed(123)
x <- rnorm(100)
y <- rnorm(100)
```

## Mean

A difference between the upside area and the downside area of `f(x)`.

``` r
mean(x)
## [1] 0.09040591

UPM(1, 0, x) - LPM(1, 0, x)
## [1] 0.09040591
```

## Variance

``` r
# Sample Variance (base R):
var(x)
## [1] 0.8332328

# Sample Variance from partial moments:
(UPM(2, mean(x), x) + LPM(2, mean(x), x)) * (length(x) / (length(x) - 1))
## [1] 0.8332328

# Population Adjustment of Sample Variance (base R):
var(x) * ((length(x) - 1) / length(x))
## [1] 0.8249005

# Population Variance:
UPM(2, mean(x), x) + LPM(2, mean(x), x)
## [1] 0.8249005

# Variance is also the covariance of itself:
(Co.LPM(1, x, x, mean(x), mean(x)) +
  Co.UPM(1, x, x, mean(x), mean(x)) -
  D.LPM(1, 1, x, x, mean(x), mean(x)) -
  D.UPM(1, 1, x, x, mean(x), mean(x)))
## [1] 0.8249005
```

## Standard Deviation

``` r
sd(x)
## [1] 0.9128159

((UPM(2, mean(x), x) + LPM(2, mean(x), x)) * (length(x) / (length(x) - 1))) ^ .5
## [1] 0.9128159

sqrt(NNS.moments(x, population = FALSE)$variance)
## [1] 0.9128159
```

## First 4 Moments

The first four moments are returned with `NNS.moments()`. For sample
statistics, set `population = FALSE`.

``` r
NNS.moments(x)
## $mean
## [1] 0.09040591
## 
## $variance
## [1] 0.8249005
## 
## $skewness
## [1] 0.06049948
## 
## $kurtosis
## [1] -0.161053

NNS.moments(x, population = FALSE)
## $mean
## [1] 0.09040591
## 
## $variance
## [1] 0.8332328
## 
## $skewness
## [1] 0.06142471
## 
## $kurtosis
## [1] -0.1069186
```

## Statistical Mode of a Continuous Distribution

`NNS.mode` offers support for discrete valued distributions as well as
recognizing multiple modes.

``` r
# Continuous
NNS.mode(x)
## [1] -0.3545662

# Discrete and multiple modes
NNS.mode(c(1, 2, 2, 3, 3, 4, 4, 5), discrete = TRUE, multi = TRUE)
## [1] 2 3 4
```

## Covariance

``` r
cov(x, y)
## [1] -0.04372107

(Co.LPM(1, x, y, mean(x), mean(y)) +
  Co.UPM(1, x, y, mean(x), mean(y)) -
  D.LPM(1, 1, x, y, mean(x), mean(y)) -
  D.UPM(1, 1, x, y, mean(x), mean(y))) *
  (length(x) / (length(x) - 1))
## [1] -0.04372107
```

## Covariance Elements and Covariance Matrix

The covariance matrix $(\Sigma)$ is equal to the sum of the co-partial
moments matrices less the divergent partial moments matrices.

$$\Sigma = CLPM + CUPM - DLPM - DUPM$$

``` r
cov.mtx <- PM.matrix(
  LPM_degree = 1,
  UPM_degree = 1,
  target = "mean",
  variable = cbind(x, y),
  pop_adj = TRUE
)

cov.mtx
## $cupm
##           x         y
## x 0.4299250 0.1033601
## y 0.1033601 0.5411626
## 
## $dupm
##           x         y
## x 0.0000000 0.1469182
## y 0.1560924 0.0000000
## 
## $dlpm
##           x         y
## x 0.0000000 0.1560924
## y 0.1469182 0.0000000
## 
## $clpm
##           x         y
## x 0.4033078 0.1559295
## y 0.1559295 0.3939005
## 
## $cov.matrix
##             x           y
## x  0.83323283 -0.04372107
## y -0.04372107  0.93506310

# Reassembled Covariance Matrix
cov.mtx$clpm + cov.mtx$cupm - cov.mtx$dlpm - cov.mtx$dupm
##             x           y
## x  0.83323283 -0.04372107
## y -0.04372107  0.93506310

# Standard Covariance Matrix
cov(cbind(x, y))
##             x           y
## x  0.83323283 -0.04372107
## y -0.04372107  0.93506310
```

## Pearson Correlation

``` r
cor(x, y)
## [1] -0.04953215

cov.xy <- (Co.LPM(1, x, y, mean(x), mean(y)) +
  Co.UPM(1, x, y, mean(x), mean(y)) -
  D.LPM(1, 1, x, y, mean(x), mean(y)) -
  D.UPM(1, 1, x, y, mean(x), mean(y))) *
  (length(x) / (length(x) - 1))

sd.x <- ((UPM(2, mean(x), x) + LPM(2, mean(x), x)) *
  (length(x) / (length(x) - 1))) ^ .5

sd.y <- ((UPM(2, mean(y), y) + LPM(2, mean(y), y)) *
  (length(y) / (length(y) - 1))) ^ .5

cov.xy / (sd.x * sd.y)
## [1] -0.04953215
```

## Skewness

A normalized difference between upside area and downside area.
`PerformanceAnalytics::skewness` and `NNS.moments` both return the
population skewness by default.

``` r
PerformanceAnalytics::skewness(x)
## [1] 0.06049948

(UPM(3, mean(x), x) - LPM(3, mean(x), x)) /
  (UPM(2, mean(x), x) + LPM(2, mean(x), x)) ^ (3 / 2)
## [1] 0.06049948

NNS.moments(x)$skewness
## [1] 0.06049948
```

## UPM / LPM Ratio

A more intuitive skewness measure: upside area divided by downside area.

``` r
UPM(2, mean(x), x) / LPM(2, mean(x), x)
## [1] 1.065997
```

## Kurtosis

A normalized sum of upside area and downside area.
`PerformanceAnalytics::kurtosis` and `NNS.moments` both return the
population excess kurtosis by default.

``` r
PerformanceAnalytics::kurtosis(x)
## [1] -0.161053

((UPM(4, mean(x), x) + LPM(4, mean(x), x)) /
  (UPM(2, mean(x), x) + LPM(2, mean(x), x)) ^ 2) - 3
## [1] -0.161053

NNS.moments(x)$kurtosis
## [1] -0.161053
```

## CDFs (Discrete and Continuous)

``` r
P <- ecdf(x)
P(0) ; P(1)
## [1] 0.48
## [1] 0.83

LPM(0, 0, x) ; LPM(0, 1, x)
## [1] 0.48
## [1] 0.83

# Vectorized targets:
LPM(0, c(0, 1), x)
## [1] 0.48 0.83
```

``` r
# Plot CDF vs LPM:
plot(ecdf(x), main = "", col = "#191919", xlab = "x", ylab = "Cumulative probability")
points(sort(x), LPM(0, sort(x), x), col = "#257de0", pch = 19, cex = 0.6)
legend("left", legend = c("ecdf", "LPM(0, x, x)"), col = c("#191919", "#257de0"),
       lty = c(1, NA), pch = c(NA, 19), bty = "n")
```

<div class="figure" style="text-align: center">

<img src="Partial_Moments_Equivalences_files/figure-gfm/cdf-figure-1.png" alt="The empirical CDF of x and the degree-0 lower partial moment at each observation."  />
<p class="caption">
The empirical CDF of x and the degree-0 lower partial moment at each
observation.
</p>

</div>

``` r
# Joint CDF:
Co.LPM(0, x, y, 0, 0)
## [1] 0.28

# Vectorized targets:
Co.LPM(0, x, y, c(0, 1), c(0, 1))
## [1] 0.28 0.73
```

`NNS.CDF` plots the CDF of degree 1 and returns it as a table, which is
not printed here.

``` r
# Continuous CDF:
NNS.CDF(x, 1)
```

<img src="Partial_Moments_Equivalences_files/figure-gfm/continuous-cdf-1.png" style="display: block; margin: auto;" />

``` r
# CDF with target, and its value at the target:
NNS.CDF(x, 1, target = mean(x))$target.value
```

<img src="Partial_Moments_Equivalences_files/figure-gfm/cdf-target-1.png" style="display: block; margin: auto;" />

    ## [1] 0.5

``` r
# Survival Function:
NNS.CDF(x, 1, type = "survival")
```

<img src="Partial_Moments_Equivalences_files/figure-gfm/survival-1.png" style="display: block; margin: auto;" />

## Copulas

``` r
# Transform x and y to uniform marginals
u_x <- LPM.ratio(0, x, x)
u_y <- LPM.ratio(0, y, y)

# Value of copula at c(0.5, 0.5)
Co.LPM(0, u_x, u_y, 0.5, 0.5)
## [1] 0.28
```

## Numerical Integration

Partial moments are asymptotic area approximations of `f(x)` akin to the
familiar Trapezoidal and Simpson’s rules. More observations, more
accuracy.

$$[UPM(1,0,f(x)) - LPM(1,0,f(x))] \asymp \frac{F(b)-F(a)}{b-a}$$
$$[UPM(1,0,f(x)) - LPM(1,0,f(x))] \cdot (b-a) \asymp F(b)-F(a)$$

``` r
x <- seq(0, 1, .001)
y <- x ^ 2

(UPM(1, 0, y) - LPM(1, 0, y)) * (1 - 0)
## [1] 0.3335
```

$$0.3333 \cdot [1-0] = \int_{0}^{1} x^2 \, dx$$

For the total area, not just the definite integral, sum the partial
moments and multiply by $(b - a)$:

$$[UPM(1,0,f(x)) + LPM(1,0,f(x))] \cdot (b-a) \asymp \left|\int_a^b f(x)dx\right|$$

## Bayes’ Theorem

For example, when ascertaining the probability of an increase in $A$
given an increase in $B$, the
`Co.UPM(degree_upm, x, y, target_x, target_y)` target parameters are set
to `target_x = 0` and `target_y = 0` and the
`UPM(degree, target, variable)` target parameter is also set to
`target = 0`.

$$P(A|B)=\frac{Co.UPM(0,A,B,0,0)}{UPM(0,0,B)}$$

## Reproduce

Build this page from the repository root. It takes a few seconds and
needs the `PerformanceAnalytics` package.

``` sh
Rscript examples/build-examples.R "Partial Moments Equivalences.Rmd"
```

``` r
sessionInfo()
## R version 4.3.3 (2024-02-29)
## Platform: x86_64-pc-linux-gnu (64-bit)
## Running under: Ubuntu 24.04.5 LTS
## 
## Matrix products: default
## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
## 
## locale:
##  [1] LC_CTYPE=C.UTF-8    LC_NUMERIC=C        LC_TIME=C          
##  [4] LC_COLLATE=C        LC_MONETARY=C       LC_MESSAGES=C      
##  [7] LC_PAPER=C          LC_NAME=C           LC_ADDRESS=C       
## [10] LC_TELEPHONE=C      LC_MEASUREMENT=C    LC_IDENTIFICATION=C
## 
## time zone: Etc/UTC
## tzcode source: system (glibc)
## 
## attached base packages:
## [1] stats     graphics  grDevices utils     datasets  methods   base     
## 
## other attached packages:
## [1] NNS_14.3.1
## 
## loaded via a namespace (and not attached):
##  [1] digest_0.6.34              PerformanceAnalytics_2.1.0
##  [3] xts_0.13.2                 fastmap_1.1.1             
##  [5] xfun_0.41                  lattice_0.22-5            
##  [7] zoo_1.8-12                 knitr_1.45                
##  [9] htmltools_0.5.7            RcppParallel_6.2.1        
## [11] rmarkdown_2.25             cli_3.6.6                 
## [13] grid_4.3.3                 compiler_4.3.3            
## [15] highr_0.10                 tools_4.3.3               
## [17] evaluate_1.0.5             Rcpp_1.1.2                
## [19] yaml_2.3.8                 quadprog_1.5-8            
## [21] rlang_1.3.0
```

## References

- [Partial Moments as a Unifying Primitive: Distributional Structure,
  Benchmark-Relative Utility, Adaptive Estimation, and Learned Neural
  Nonlinearities](https://doi.org/10.2139/ssrn.6249658)
- [Nonlinear Nonparametric Statistics: Using Partial
  Moments](https://ovvo-financial.github.io/NNS/book/)
- [Cumulative Distribution Functions and UPM/LPM
  Analysis](https://doi.org/10.2139/ssrn.2148482)
- [Continuous CDFs and ANOVA with
  NNS](https://doi.org/10.2139/ssrn.3007373)
- [f(Newton)](https://doi.org/10.2139/ssrn.2186471)
- [Bayes’ Theorem From Partial
  Moments](https://doi.org/10.2139/ssrn.3457377)
