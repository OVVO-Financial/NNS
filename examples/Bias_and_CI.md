Partial-moment ratios: bias and interval coverage
================

- [Degree 0 is the empirical distribution
  function](#degree-0-is-the-empirical-distribution-function)
- [Degree 1 at the mean is 0.5 by
  definition](#degree-1-at-the-mean-is-05-by-definition)
- [Intervals for the law school
  correlation](#intervals-for-the-law-school-correlation)
- [How often does each interval cover the
  truth?](#how-often-does-each-interval-cover-the-truth)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

`LPM.ratio(0, b, x)` is the empirical distribution function: the share
of observations at or below `b`. `LPM.ratio(1, b, x)` is the share of
first-degree deviations from `b` that lie below it. This page checks two
claims an archived page made about the second: that it removes the bias
of the first, and that its tail points give better confidence intervals.

The archived page:

- found `LPM.ratio(1, mean(x), x)` equal to 0.5 in every sample and took
  that as evidence of no bias. The equality holds by the definition of
  the mean, so it says nothing about bias;
- read a sample in which 44% of observations lay below the mean as bias
  in the empirical distribution function. It was sampling variation;
- proposed degree-1 tail points as confidence limits without checking
  how often they cover the true value, and computed the upper limit with
  a tail of 0.25 instead of 0.025.

Below, each claim is checked against a known answer.

## Degree 0 is the empirical distribution function

``` r
set.seed(12345)
x <- rnorm(100, mean = 5, sd = 1)
all.equal(LPM.ratio(0, sort(x), x), ecdf(x)(sort(x)))
#> [1] TRUE
c(ecdf = ecdf(x)(mean(x)), degree_0 = LPM.ratio(0, mean(x), x),
  degree_1 = LPM.ratio(1, mean(x), x))
#>     ecdf degree_0 degree_1 
#>     0.44     0.44     0.50
```

In this sample 44% of the observations lie at or below the sample mean.

## Degree 1 at the mean is 0.5 by definition

Below the mean, the first-degree deviations sum to
$\sum_i \max(0, \bar{x} - x_i)$; above it, to
$\sum_i \max(0, x_i - \bar{x})$. Their difference is
$\sum_i (\bar{x} - x_i) = n\bar{x} - \sum_i x_i = 0$. So
`LPM.ratio(1, mean(x), x)` is exactly 0.5 for every sample from every
distribution, whatever share of the observations lies below the mean. It
cannot be evidence about bias.

What would show bias is the average over many samples. The simulation
below draws 10,000 samples of 100 from a normal distribution, where half
the population lies below the mean, and from an exponential
distribution, where $1 - e^{-1} \approx 0.632$ does.

``` r
set.seed(1)
at_mean <- function(x) c(degree_0 = LPM.ratio(0, mean(x), x),
                         degree_1 = LPM.ratio(1, mean(x), x))
samples <- 10000
normal <- t(replicate(samples, at_mean(rnorm(100))))
exponential <- t(replicate(samples, at_mean(rexp(100))))
rbind(normal = c(population = 0.5, colMeans(normal)),
      exponential = c(population = 1 - exp(-1), colMeans(exponential)))
#>             population degree_0 degree_1
#> normal       0.5000000 0.499949      0.5
#> exponential  0.6321206 0.630753      0.5
```

For normal samples the share of observations below the sample mean
averages 0.500, with a standard deviation of 0.030 from sample to
sample. The archived page’s 44% was one such draw. For exponential
samples it averages 0.631, close to the population’s 0.632. The degree-1
ratio is 0.5 in every sample of both. It measures how the deviations are
split around the mean, not the probability of falling below it.

## Intervals for the law school correlation

Efron and Tibshirani (1993) bootstrap the correlation between average
LSAT scores and undergraduate grades in a sample of 15 American law
schools. We resample the schools 2,000 times.

``` r
data(law, law82, package = "bootstrap")
rho <- cor(law82$LSAT, law82$GPA)  # all 82 schools
correlation <- function(d, i) cor(d$LSAT[i], d$GPA[i])
set.seed(12345)
boot_law <- boot(law, correlation, R = 2000)
boot_law$t0
#> [1] 0.7763745
r_star <- boot_law$t[, 1]
ci <- boot.ci(boot_law, type = c("perc", "bca"))
intervals <- rbind(
  percentile = ci$percent[4:5],
  BCa = ci$bca[4:5],
  "degree 0" = c(LPM.VaR(0.025, 0, r_star), UPM.VaR(0.025, 0, r_star)),
  "degree 1" = c(LPM.VaR(0.025, 1, r_star), UPM.VaR(0.025, 1, r_star)))
colnames(intervals) <- c("lower", "upper")
round(intervals, 3)
#>            lower upper
#> percentile 0.445 0.964
#> BCa        0.335 0.943
#> degree 0   0.445 0.964
#> degree 1   0.545 0.914
```

The degree-0 limits are the 2.5% and 97.5% sample quantiles of the
bootstrap correlations, the percentile interval up to the interpolation
rule. The degree-1 limits are narrower. The archived page computed its
upper degree-1 limit with a tail of 0.25, which here gives 0.824.

<div class="figure" style="text-align: center">

<img src="Bias_and_CI_files/figure-gfm/law-figure-1.png" alt="Bootstrap correlations for the 15 law schools, with the percentile interval (black) and the degree-1 interval (blue). The dashed line is the correlation in all 82 schools."  />
<p class="caption">
Bootstrap correlations for the 15 law schools, with the percentile
interval (black) and the degree-1 interval (blue). The dashed line is
the correlation in all 82 schools.
</p>

</div>

## How often does each interval cover the truth?

A 95% interval should contain the true value in 95% of samples. The law
data make that checkable: the 15 schools were drawn from 82, whose
correlation is 0.760. We draw 1,000 new samples of 15 from the 82,
bootstrap each 1,000 times, and count how often each interval contains
0.760.

``` r
population <- law82[, c("LSAT", "GPA")]
covers <- function(lower, upper) lower <= rho & rho <= upper
one_sample <- function() {
  d <- population[sample(nrow(population), 15), ]
  b <- boot(d, correlation, R = 1000)
  ci <- boot.ci(b, type = c("perc", "bca"))
  t <- b$t[is.finite(b$t[, 1]), 1]
  degree_1 <- c(LPM.VaR(0.025, 1, t), UPM.VaR(0.025, 1, t))
  c(percentile = covers(ci$percent[4], ci$percent[5]),
    BCa = covers(ci$bca[4], ci$bca[5]),
    "degree 1" = covers(degree_1[1], degree_1[2]),
    percentile_width = ci$percent[5] - ci$percent[4],
    degree_1_width = diff(degree_1))
}
set.seed(2026)
coverage <- t(replicate(1000, one_sample()))
round(colMeans(coverage), 3)
#>       percentile              BCa         degree 1 percentile_width 
#>            0.945            0.946            0.833            0.488 
#>   degree_1_width 
#>            0.354
```

The percentile and BCa intervals contain the population correlation in
94.5% and 94.6% of samples, within Monte Carlo error of 95% (one
standard error is 0.7%). The degree-1 interval contains it in 83.3%. It
is narrower, about 0.35 wide on average against 0.49, because its limits
cut off 2.5% of the deviations rather than 2.5% of the resamples.

## Summary

- `LPM.ratio(0, b, x)` is the empirical distribution function, a
  frequency.
- `LPM.ratio(1, mean(x), x)` is 0.5 by the definition of the mean. It is
  not an estimate of the probability of falling below the mean, and its
  constancy is not evidence of unbiasedness.
- For a confidence interval with a stated coverage, take frequency
  quantiles of the bootstrap distribution: degree 0, or the percentile
  or BCa interval. Degree-1 tail points describe deviation shares; used
  as 95% limits for the law school correlation, they covered the true
  value in about 83% of samples.

## Reproduce

Build this page from the repository root. It takes about a minute and
needs the `bootstrap` package for the law school data.

``` sh
Rscript examples/build-examples.R Bias_and_CI.Rmd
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
#> [1] boot_1.3-32 NNS_14.3.1 
#> 
#> loaded via a namespace (and not attached):
#>  [1] compiler_4.3.3     fastmap_1.1.1      cli_3.6.6          tools_4.3.3       
#>  [5] htmltools_0.5.7    yaml_2.3.8         Rcpp_1.1.2         rmarkdown_2.25    
#>  [9] highr_0.10         knitr_1.45         xfun_0.41          digest_0.6.34     
#> [13] RcppParallel_6.2.1 rlang_1.3.0        evaluate_1.0.5
```

## References

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. Chapman & Hall. The law school data are in the `bootstrap`
package.

Viole, F. and Nawrocki, D. *Nonlinear Nonparametric Statistics: Using
Partial Moments*, second edition.
<https://ovvo-financial.github.io/NNS/book/>
