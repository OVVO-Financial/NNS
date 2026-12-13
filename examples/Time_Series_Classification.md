Classifying control-chart time series with NNS
================

- [Data](#data)
- [One split](#one-split)
- [100 splits](#100-splits)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

This page classifies 600 synthetic control charts into six types with
`NNS.reg`, and compares it with nearest-neighbour classifiers scored on
the same held-out series. It replaces an archived page:

- the archived page rounded numeric regression estimates of a class
  number; `NNS.reg(..., type = "CLASS")` now returns classes directly;
- its accuracies, 98.33% on one split and 98.62% on average over 100
  splits, are exactly those of a one-nearest-neighbour classifier with
  Euclidean distance on the raw series. The same call to the current
  `NNS.reg` measures distance on rescaled coordinates and gives
  different results, shown below;
- R 3.6.0 changed how `sample()` draws, so `set.seed(123)` no longer
  selects the archived test series. `RNGkind(sample.kind = "Rounding")`
  restores the earlier sampler, and this page uses it only to reproduce
  the archived numbers;
- it downloaded the data from the UCI KDD archive when it ran. This page
  reads the copy in the `rucrdtw` package on CRAN (Boersch-Supan 2016),
  so it builds without a download.

## Data

Alcock and Manolopoulos (1999) generated 100 series of 60 observations
for each of six types of control chart: normal, cyclic, increasing
trend, decreasing trend, upward shift and downward shift. Rows 1 to 100
are normal, 101 to 200 cyclic, and so on.

``` r
data(synthetic_control, package = "rucrdtw")
X <- unname(as.matrix(synthetic_control))
classes <- c("normal", "cyclic", "increasing trend", "decreasing trend",
             "upward shift", "downward shift")
short <- c("normal", "cyclic", "up trend", "down trend", "up shift", "down shift")
y <- rep(1:6, each = 100)
dim(X)
#> [1] 600  60
```

<div class="figure" style="text-align: center">

<img src="Time_Series_Classification_files/figure-gfm/classes-figure-1.png" alt="The first ten series of each type."  />
<p class="caption">
The first ten series of each type.
</p>

</div>

## One split

The archived page held out 120 of the 600 series, chosen with
`set.seed(123)` under the sampler R used before version 3.6.0.

``` r
RNGkind(sample.kind = "Rounding")   # R's sampler before 3.6.0
set.seed(123)
test <- sample(1:600, 120, replace = FALSE)
RNGkind(sample.kind = "Rejection")  # the current default
train <- setdiff(1:600, test)
head(test)
#> [1] 173 473 245 528 561  28
```

With `order = "max"` and `n.best = 1`, `NNS.reg` keeps every training
series as a regression point and assigns each test series the class of
the nearest one.

``` r
classify <- function(train, test, ...)
  NNS.reg(X[train, ], y[train], point.est = X[test, ], type = "CLASS",
          plot = FALSE, residual.plot = FALSE, ...)$Point.est

predicted <- classify(train, test, order = "max", n.best = 1)
mean(predicted == y[test])
#> [1] 0.975
table(actual = factor(short[y[test]], short),
      predicted = factor(short[predicted], short))
#>             predicted
#> actual       normal cyclic up trend down trend up shift down shift
#>   normal         19      0        0          0        0          0
#>   cyclic          0     18        0          0        0          0
#>   up trend        0      0       21          0        0          0
#>   down trend      0      0        0         19        0          0
#>   up shift        1      0        2          0       15          0
#>   down shift      0      0        0          0        0         25
```

It misclassified 3 of the 120 series: upward shift as increasing trend
(2); upward shift as normal.

### Why the archived numbers differ

A one-nearest-neighbour classifier with Euclidean distance on the raw
series reproduces the archived accuracy on this split:

``` r
nearest <- function(D, train, test)
  y[train][apply(D[test, train, drop = FALSE], 1, which.min)]
D_euclid <- as.matrix(dist(X))
mean(nearest(D_euclid, train, test) == y[test])
#> [1] 0.9833333
```

and on the archived page’s 100 further splits, seeds 124 to 223, its
mean and standard deviation are the archived page’s to every printed
digit (0.9861667 and 0.00999579):

``` r
RNGkind(sample.kind = "Rounding")
archived_splits <- lapply(1:100, function(i) {
  set.seed(123 + i)
  sample(1:600, 120, replace = FALSE)
})
RNGkind(sample.kind = "Rejection")
nn_archived <- sapply(archived_splits, function(test)
  mean(nearest(D_euclid, setdiff(1:600, test), test) == y[test]))
mean(nn_archived); sd(nn_archived)
#> [1] 0.9861667
#> [1] 0.00999579
```

The current `NNS.reg` first rescales each predictor, here each of the 60
time points, to the range of the training series. By default it then
adds absolute and squared differences, $\sum (|z| + z^2)$; `dist = "L1"`
uses absolute differences and `dist = "L2"` Euclidean distance. With
`dist = "L2"`, `NNS.reg` agrees with a nearest-neighbour classifier on
the rescaled series:

``` r
lo <- apply(X[train, ], 2, min)
width <- apply(X[train, ], 2, function(v) diff(range(v)))
rescaled <- sweep(sweep(X, 2, lo), 2, width, "/")
c(rescaled_euclidean = mean(nearest(as.matrix(dist(rescaled)), train, test) == y[test]),
  NNS_L2 = mean(classify(train, test, order = "max", n.best = 1, dist = "L2") == y[test]),
  NNS_L1 = mean(classify(train, test, order = "max", n.best = 1, dist = "L1") == y[test]))
#> rescaled_euclidean             NNS_L2             NNS_L1 
#>          0.9583333          0.9583333          0.9833333
```

All 60 time points share one scale, so rescaling them is not needed
here. It changes their weights: a time point where the training series
happen to span a narrow range counts for more.

## 100 splits

The archived page then repeated the split with seeds 124 to 223. This
section uses the same seeds with R’s current sampler and scores five
classifiers on the same 120 held-out series in each split:

- **NNS.reg, defaults**: `type = "CLASS"` and nothing else, so `NNS.reg`
  chooses the order and the number of nearest regression points;
- **NNS.reg, nearest point**: `order = "max", n.best = 1`, as on the
  archived page;
- **NNS.reg, nearest point, L1**: the same with `dist = "L1"`;
- **1-NN, Euclidean**: the nearest training series by Euclidean distance
  on the raw series, which is what the archived page computed;
- **1-NN, DTW**: the nearest training series by dynamic time warping
  distance (Sakoe and Chiba 1978), from the `dtw` package (Giorgino
  2009). It aligns two series by stretching their time axes, so a shift
  or a cycle that starts a few observations later still matches.

``` r
library(dtw)   # registers the "DTW" method with proxy::dist
D_dtw <- as.matrix(proxy::dist(X, method = "DTW"))
splits <- lapply(1:100, function(i) {
  set.seed(123 + i)
  sample(1:600, 120, replace = FALSE)
})

one_split <- function(test) {
  train <- setdiff(1:600, test)
  predictions <- list(
    "NNS.reg, defaults" = classify(train, test),
    "NNS.reg, nearest point" = classify(train, test, order = "max", n.best = 1),
    "NNS.reg, nearest point, L1" = classify(train, test, order = "max", n.best = 1,
                                            dist = "L1"),
    "1-NN, Euclidean" = nearest(D_euclid, train, test),
    "1-NN, DTW" = nearest(D_dtw, train, test))
  list(accuracy = sapply(predictions, function(p) mean(p == y[test])),
       confusion = table(factor(y[test], 1:6), factor(predictions[[1]], 1:6)))
}

results <- lapply(splits, one_split)
accuracy <- t(sapply(results, `[[`, "accuracy"))
round(rbind(mean = colMeans(accuracy), sd = apply(accuracy, 2, sd),
            lowest = apply(accuracy, 2, min)), 4)
#>        NNS.reg, defaults NNS.reg, nearest point NNS.reg, nearest point, L1
#> mean              0.9800                 0.9754                     0.9782
#> sd                0.0108                 0.0127                     0.0106
#> lowest            0.9583                 0.9333                     0.9500
#>        1-NN, Euclidean 1-NN, DTW
#> mean            0.9851    0.9949
#> sd              0.0114    0.0064
#> lowest          0.9500    0.9750
```

<div class="figure" style="text-align: center">

<img src="Time_Series_Classification_files/figure-gfm/accuracy-figure-1.png" alt="Test accuracy of each classifier on the 100 splits. Each point is one split; the black mark is the mean."  />
<p class="caption">
Test accuracy of each classifier on the 100 splits. Each point is one
split; the black mark is the mean.
</p>

</div>

### Paired differences

Each split scores every classifier on the same series, so the comparison
is of paired differences. The training sets of different splits overlap,
so the standard error uses the correction of Nadeau and Bengio (2003):
the variance of the differences is multiplied by
$1/J + n_\text{test}/n_\text{train}$, with $J = 100$ splits, 120 test
series and 480 training series, instead of $1/J$.

``` r
paired <- function(a, b) {
  d <- accuracy[, a] - accuracy[, b]
  se <- sqrt((1 / length(d) + 120 / 480) * var(d))
  c(mean = mean(d), corrected_se = se,
    p = 2 * pt(-abs(mean(d) / se), df = length(d) - 1),
    share_higher = mean(d > 0), share_lower = mean(d < 0))
}
comparisons <- rbind(
  "NNS defaults - NNS nearest point" = paired("NNS.reg, defaults", "NNS.reg, nearest point"),
  "NNS defaults - 1-NN Euclidean" = paired("NNS.reg, defaults", "1-NN, Euclidean"),
  "NNS nearest point, L1 - 1-NN Euclidean" = paired("NNS.reg, nearest point, L1",
                                                    "1-NN, Euclidean"),
  "1-NN DTW - 1-NN Euclidean" = paired("1-NN, DTW", "1-NN, Euclidean"))
round(comparisons, 3)
#>                                          mean corrected_se     p share_higher
#> NNS defaults - NNS nearest point        0.005        0.005 0.361         0.48
#> NNS defaults - 1-NN Euclidean          -0.005        0.007 0.462         0.25
#> NNS nearest point, L1 - 1-NN Euclidean -0.007        0.006 0.268         0.17
#> 1-NN DTW - 1-NN Euclidean               0.010        0.006 0.106         0.69
#>                                        share_lower
#> NNS defaults - NNS nearest point              0.17
#> NNS defaults - 1-NN Euclidean                 0.52
#> NNS nearest point, L1 - 1-NN Euclidean        0.59
#> 1-NN DTW - 1-NN Euclidean                     0.10
```

### Which types are confused

Summed over the 100 splits, most of the default `NNS.reg`’s errors
confuse a trend with a shift in the same direction, and the rest
classify a shift as normal:

``` r
confusion <- Reduce(`+`, lapply(results, `[[`, "confusion"))
dimnames(confusion) <- list(actual = short, predicted = short)
confusion
#>             predicted
#> actual       normal cyclic up trend down trend up shift down shift
#>   normal       1979      0        0          0        0          0
#>   cyclic          0   1989        0          0        0          0
#>   up trend        0      0     2056          0        5          0
#>   down trend      0      0        0       1929        0         46
#>   up shift       20      0       72          0     1858          0
#>   down shift      3      0        0         94        0       1949
```

## Summary

- On the same 100 splits, `NNS.reg` with its default classification
  settings averaged 98.0% accuracy, 0.5 points more than the
  nearest-point setting of the archived page (97.5%, p = 0.36).
- A nearest-neighbour classifier on the raw series averaged 98.5%, 0.5
  points above the `NNS.reg` defaults; with the corrected standard error
  the difference is within the variation between splits (p = 0.46). With
  `dist = "L1"` the nearest-point setting averaged 97.8%.
- Dynamic time warping, which allows for series that are shifted in
  time, had the highest mean, 99.5% (p = 0.11 against Euclidean
  distance).
- Of the default `NNS.reg`’s 240 errors over the 100 splits, 217
  confused a trend with a shift in the same direction and 23 classified
  a shift as normal.
- The archived page’s accuracies, 98.33% and 98.62%, are reproduced
  exactly by a nearest-neighbour classifier with Euclidean distance on
  the archived splits.

## Reproduce

Build this page from the repository root. It takes about three minutes,
most of it computing the dynamic time warping distances, and needs the
`rucrdtw` and `dtw` packages.

``` sh
Rscript examples/build-examples.R Time_Series_Classification.Rmd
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
#> [1] dtw_1.23-3   proxy_0.4-27 NNS_14.3.1  
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.34      fastmap_1.1.1      xfun_0.41          knitr_1.45        
#>  [5] htmltools_0.5.7    RcppParallel_6.2.1 rmarkdown_2.25     cli_3.6.6         
#>  [9] compiler_4.3.3     highr_0.10         tools_4.3.3        evaluate_1.0.5    
#> [13] Rcpp_1.1.2         yaml_2.3.8         rlang_1.3.0
```

## References

Alcock, R. J. and Manolopoulos, Y. (1999). Time-series similarity
queries employing a feature-based approach. *7th Hellenic Conference on
Informatics*, Ioannina, Greece.

Boersch-Supan, P. H. (2016). rucrdtw: fast time series subsequence
search in R. *Journal of Open Source Software*, 1(7), 100.
<https://doi.org/10.21105/joss.00100>

Giorgino, T. (2009). Computing and visualizing dynamic time warping
alignments in R: the dtw package. *Journal of Statistical Software*,
31(7), 1–24. <https://doi.org/10.18637/jss.v031.i07>

Nadeau, C. and Bengio, Y. (2003). Inference for the generalization
error. *Machine Learning*, 52(3), 239–281.
<https://doi.org/10.1023/A:1024068626366>

Sakoe, H. and Chiba, S. (1978). Dynamic programming algorithm
optimization for spoken word recognition. *IEEE Transactions on
Acoustics, Speech, and Signal Processing*, 26(1), 43–49.
<https://doi.org/10.1109/TASSP.1978.1163055>
