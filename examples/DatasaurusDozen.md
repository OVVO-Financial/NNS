The Datasaurus Dozen: dependence that correlation misses
================

- [Same statistics, different shapes](#same-statistics-different-shapes)
- [Five measures](#five-measures)
- [The archived mutual information](#the-archived-mutual-information)
- [Which measures tell the shapes from
  noise?](#which-measures-tell-the-shapes-from-noise)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

The Datasaurus Dozen (Matejka and Fitzmaurice 2017) are 13 sets of 142
points. Their means and standard deviations agree to within 0.01 and
their Pearson correlations all lie between −0.07 and −0.06, yet one set
draws a dinosaur, another a star, another a circle. A measure of
dependence should tell these shapes from independent noise even though
correlation cannot.

This page replaces an archived one that printed five measures for each
set: Pearson correlation, NNS dependence, mutual information, distance
correlation and Chatterjee’s ξ. This version:

- estimates mutual information from a joint histogram of the paired
  observations. The archived page passed the stacked coordinates
  `rbind(x, y)` to an estimator that expects a table of joint counts, so
  its column did not measure the dependence between x and y;
- compares each measure with its own permutation distribution. The
  measures have different scales, and a value such as 0.26 means little
  until we know what the same measure gives when there is no dependence;
- keeps the data beside the page instead of downloading them at build
  time.

## Same statistics, different shapes

``` r
dozen <- read.delim("data/DatasaurusDozen.tsv")
cat(readLines("data/DatasaurusDozen_provenance.txt"), sep = "\n")
#> Datasaurus Dozen: 13 data sets of 142 points each (columns dataset, x, y).
#> Source: Matejka, J. and Fitzmaurice, G. (2017). Same Stats, Different Graphs:
#> Generating Datasets with Varied Appearance and Identical Statistics through
#> Simulated Annealing. Proceedings of the 2017 CHI Conference on Human Factors
#> in Computing Systems, 1290-1294. https://doi.org/10.1145/3025453.3025912
#> Copied unchanged from Datasets/DatasaurusDozen.tsv on this repository's
#> Data-and-Simulation-Routines branch (commit 13b3e2a), the file the archived
#> example page read.
sets <- split(dozen[, c("x", "y")],
              factor(dozen$dataset, levels = unique(dozen$dataset)))
statistics <- t(sapply(sets, function(s) c(
  n = nrow(s), mean_x = mean(s$x), mean_y = mean(s$y),
  sd_x = sd(s$x), sd_y = sd(s$y), pearson = cor(s$x, s$y))))
round(statistics, 2)
#>              n mean_x mean_y  sd_x  sd_y pearson
#> dino       142  54.26  47.83 16.77 26.94   -0.06
#> away       142  54.27  47.83 16.77 26.94   -0.06
#> h_lines    142  54.26  47.83 16.77 26.94   -0.06
#> v_lines    142  54.27  47.84 16.77 26.94   -0.07
#> x_shape    142  54.26  47.84 16.77 26.93   -0.07
#> star       142  54.27  47.84 16.77 26.93   -0.06
#> high_lines 142  54.27  47.84 16.77 26.94   -0.07
#> dots       142  54.26  47.84 16.77 26.93   -0.06
#> circle     142  54.27  47.84 16.76 26.93   -0.07
#> bullseye   142  54.27  47.83 16.77 26.94   -0.07
#> slant_up   142  54.27  47.83 16.77 26.94   -0.07
#> slant_down 142  54.27  47.84 16.77 26.94   -0.07
#> wide_lines 142  54.27  47.83 16.77 26.94   -0.07
```

<div class="figure" style="text-align: center">

<img src="DatasaurusDozen_files/figure-gfm/shapes-1.png" alt="The 13 sets on common axes: x from 15 to 100 and y from 0 to 100. Each has 142 points."  />
<p class="caption">
The 13 sets on common axes: x from 15 to 100 and y from 0 to 100. Each
has 142 points.
</p>

</div>

## Five measures

Pearson correlation enters as its absolute value, so that, like the
other four, larger means stronger dependence. NNS dependence is
`NNS.dep(x, y)$Dependence`. Mutual information is the plug-in estimate,
in nats, from a joint histogram with five equal-frequency bins on each
axis, close to the cube root of 142, a common rule for the number of
bins. Distance correlation and ξ are computed from their definitions
(Székely, Rizzo and Bakirov 2007; Chatterjee 2021).

``` r
# Plug-in mutual information, in nats, of a table of counts.
plugin_mi <- function(counts) {
  p <- counts / sum(counts)
  expected <- outer(rowSums(p), colSums(p))
  keep <- p > 0
  sum(p[keep] * log(p[keep] / expected[keep]))
}
# Equal-frequency bins; tied values go to bins in order of appearance.
bins <- function(v, k) ceiling(k * rank(v, ties.method = "first") / length(v))
mutual_information <- function(x, y, k = 5) plugin_mi(table(bins(x, k), bins(y, k)))

distance_correlation <- function(x, y) {
  centre <- function(v) {
    d <- as.matrix(dist(v))
    d - outer(rowMeans(d), colMeans(d), "+") + mean(d)
  }
  a <- centre(x)
  b <- centre(y)
  sqrt(mean(a * b) / sqrt(mean(a * a) * mean(b * b)))
}

# Chatterjee's xi: how far y is a function of x. Ties in x are broken at random.
xi <- function(x, y) {
  n <- length(x)
  o <- order(x, runif(n))
  r <- rank(y[o], ties.method = "max")
  l <- n + 1 - rank(y[o], ties.method = "min")
  1 - n * sum(abs(diff(r))) / (2 * sum(l * (n - l)))
}

measures <- function(x, y) c(
  "|Pearson|" = abs(cor(x, y)),
  "NNS dependence" = NNS.dep(x, y)$Dependence,
  "mutual information" = mutual_information(x, y),
  "distance correlation" = distance_correlation(x, y),
  "xi" = xi(x, y))
```

## The archived mutual information

Read as a table of counts, `rbind(x, y)` has a row for each coordinate
and a column for each point. Its mutual information is zero when every
point has the same ratio of x to y, so it measures how that ratio varies
from point to point, not whether y depends on x. The archived values,
0.055 to 0.066, are exactly that computation. Its other three columns
agree with this page’s values to the digits it printed. Only ξ for
`dino` differs, because 42 of that set’s x values are repeats and ties
are broken at random.

``` r
archived <- data.frame(
  row.names = names(sets),
  nns = c(0.2556714, 0.1619701, 0.2758169, 0.3421318, 0.8177784, 0.7897023,
          0.2449850, 0.5663406, 0.9235998, 0.5635288, 0.5493032, 0.5947358,
          0.2877356),
  mi = c(0.05978909, 0.06574303, 0.06073171, 0.05999734, 0.05485806,
         0.05736233, 0.05637955, 0.05866376, 0.05936746, 0.06194994,
         0.05948561, 0.06298173, 0.06057316),
  dcor = c(0.1644964, 0.1325545, 0.1548844, 0.1607657, 0.1975610, 0.3670063,
           0.1478144, 0.1265552, 0.2291754, 0.1760960, 0.1931624, 0.1621157,
           0.1160836),
  xi = c(0.05744604, 0.06993007, -0.07498884, -0.05192680, 0.20294599,
         0.55482815, 0.17899122, 0.27242970, 0.32703467, 0.08748698,
         0.09596786, 0.15042404, 0.09150424))
set.seed(1)
now <- t(sapply(sets, function(s) c(
  nns = NNS.dep(s$x, s$y)$Dependence,
  stacked_mi = plugin_mi(rbind(s$x, s$y)),
  dcor = distance_correlation(s$x, s$y),
  xi = xi(s$x, s$y))))
untied <- names(sets) != "dino"
signif(c(nns = max(abs(now[, "nns"] - archived$nns)),
         stacked_mi = max(abs(now[, "stacked_mi"] - archived$mi)),
         dcor = max(abs(now[, "dcor"] - archived$dcor)),
         xi_untied = max(abs(now[untied, "xi"] - archived$xi[untied]))), 2)
#>        nns stacked_mi       dcor  xi_untied 
#>    5.0e-08    4.3e-09    5.0e-08    4.0e-09
sum(duplicated(sets$dino$x))
#> [1] 42
```

## Which measures tell the shapes from noise?

Shuffling y within a set keeps both coordinates’ distributions and
breaks any dependence between them. We compute each measure on 999
shuffles of each set. A set’s p-value is the share of the 1,000 values,
the observed one included, that are at least as large as the observed
value, so the smallest possible is 0.001.

``` r
set.seed(2026)
shuffles <- 999
permutation <- lapply(sets, function(s) {
  observed <- measures(s$x, s$y)
  null <- replicate(shuffles, measures(s$x, sample(s$y)))
  list(observed = observed,
       p = (1 + rowSums(null >= observed)) / (shuffles + 1),
       mean = rowMeans(null),
       q95 = apply(null, 1, quantile, 0.95))
})
observed <- t(sapply(permutation, `[[`, "observed"))
p_values <- t(sapply(permutation, `[[`, "p"))
null_mean <- t(sapply(permutation, `[[`, "mean"))
null_q95 <- t(sapply(permutation, `[[`, "q95"))
round(observed, 3)
#>            |Pearson| NNS dependence mutual information distance correlation
#> dino           0.064          0.256              0.149                0.164
#> away           0.064          0.162              0.151                0.133
#> h_lines        0.062          0.276              0.137                0.155
#> v_lines        0.069          0.342              0.104                0.161
#> x_shape        0.066          0.818              0.536                0.198
#> star           0.063          0.790              0.522                0.367
#> high_lines     0.069          0.245              0.087                0.148
#> dots           0.060          0.566              0.348                0.127
#> circle         0.068          0.924              0.531                0.229
#> bullseye       0.069          0.564              0.200                0.176
#> slant_up       0.069          0.549              0.262                0.193
#> slant_down     0.069          0.595              0.207                0.162
#> wide_lines     0.067          0.288              0.147                0.116
#>                xi
#> dino        0.044
#> away        0.070
#> h_lines    -0.075
#> v_lines    -0.052
#> x_shape     0.203
#> star        0.555
#> high_lines  0.179
#> dots        0.272
#> circle      0.327
#> bullseye    0.087
#> slant_up    0.096
#> slant_down  0.150
#> wide_lines  0.092
round(p_values, 3)
#>            |Pearson| NNS dependence mutual information distance correlation
#> dino           0.446          0.010              0.003                0.184
#> away           0.441          0.155              0.001                0.320
#> h_lines        0.465          0.005              0.001                0.187
#> v_lines        0.407          0.001              0.037                0.126
#> x_shape        0.420          0.001              0.001                0.031
#> star           0.452          0.001              0.001                0.001
#> high_lines     0.426          0.013              0.105                0.187
#> dots           0.496          0.001              0.001                0.275
#> circle         0.425          0.001              0.001                0.013
#> bullseye       0.447          0.001              0.001                0.093
#> slant_up       0.407          0.001              0.001                0.061
#> slant_down     0.421          0.001              0.001                0.196
#> wide_lines     0.426          0.003              0.001                0.378
#>               xi
#> dino       0.232
#> away       0.097
#> h_lines    0.927
#> v_lines    0.833
#> x_shape    0.001
#> star       0.001
#> high_lines 0.001
#> dots       0.001
#> circle     0.001
#> bullseye   0.048
#> slant_up   0.025
#> slant_down 0.004
#> wide_lines 0.049
colSums(p_values < 0.05)
#>            |Pearson|       NNS dependence   mutual information 
#>                    0                   12                   12 
#> distance correlation                   xi 
#>                    3                    9
```

- **Pearson correlation** is between 0.06 and 0.07 in absolute value in
  every set, and its p-values run from 0.41 to 0.50: no set’s
  correlation is unusual for shuffled data.
- **NNS dependence** has a p-value below 0.05 in 12 of 13 sets; it
  misses `away`. On shuffled data it averages 0.11, and its 95th
  percentile runs from 0.20 to 0.22. So `dino`’s 0.26, low on a scale of
  0 to 1, is still above what independence gives (p = 0.010).
- **Mutual information** has a p-value below 0.05 in 12 of 13 sets; it
  misses `high_lines`. The bin count matters; see below.
- **Distance correlation** has a p-value below 0.05 in 3 of 13 sets:
  `x_shape`, `star` and `circle`. It detects any form of dependence as
  the sample grows, but with 142 points it has little power against most
  of these shapes.
- **ξ** has a p-value below 0.05 in 9 of 13 sets; it misses `dino`,
  `away`, `h_lines` and `v_lines`. It estimates how far y is a function
  of x. In `h_lines` and `v_lines` it is not: at a given x, y takes
  values on several horizontal lines or anywhere along a vertical one,
  and ξ is near zero (-0.075 and -0.052).

Mutual information depends on the histogram. The same test with four,
six or eight bins on each axis, beside the five-bin p-values above:

``` r
set.seed(2027)
mi_test <- function(k) sapply(sets, function(s) {
  observed <- mutual_information(s$x, s$y, k)
  null <- replicate(shuffles, mutual_information(s$x, sample(s$y), k))
  (1 + sum(null >= observed)) / (shuffles + 1)
})
mi_p <- cbind("4 bins" = mi_test(4), "5 bins" = p_values[, "mutual information"],
              "6 bins" = mi_test(6), "8 bins" = mi_test(8))
round(mi_p, 3)
#>            4 bins 5 bins 6 bins 8 bins
#> dino        0.018  0.003  0.003  0.026
#> away        0.488  0.001  0.839  0.007
#> h_lines     0.002  0.001  0.080  0.017
#> v_lines     0.017  0.037  0.036  0.744
#> x_shape     0.001  0.001  0.001  0.001
#> star        0.001  0.001  0.001  0.001
#> high_lines  0.043  0.105  0.306  0.004
#> dots        0.001  0.001  0.001  0.001
#> circle      0.001  0.001  0.001  0.001
#> bullseye    0.014  0.001  0.001  0.001
#> slant_up    0.020  0.001  0.001  0.001
#> slant_down  0.001  0.001  0.001  0.001
#> wide_lines  0.006  0.001  0.016  0.044
```

`away`, `h_lines`, `v_lines` and `high_lines` fall on different sides of
0.05 for different bin counts. Of the other sets, nine are detected with
all four bin counts.

## Summary

- The 13 sets share their means, standard deviations and Pearson
  correlation, and no set’s correlation differs from that of shuffled
  data.
- NNS dependence separates 12 of the 13 sets from shuffled data; mutual
  information with five bins 12, ξ 9 and distance correlation 3.
- A dependence value needs a reference. With 142 points, shuffled data
  give NNS dependence up to about 0.2, so `away`’s 0.16 is consistent
  with no dependence while `dino`’s 0.26 is not.
- The archived mutual information column measured how the ratio of x to
  y varies between points. Estimated from the joint histogram, mutual
  information detects most of the shapes, but which ones depends on the
  bin count.

## Reproduce

Build this page from the repository root. It takes about a minute.

``` sh
Rscript examples/build-examples.R DatasaurusDozen.Rmd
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

## References

Chatterjee, S. (2021). A new coefficient of correlation. *Journal of the
American Statistical Association*, 116(536), 2009–2022.
<https://doi.org/10.1080/01621459.2020.1758115>

Matejka, J. and Fitzmaurice, G. (2017). Same stats, different graphs:
generating datasets with varied appearance and identical statistics
through simulated annealing. *Proceedings of the 2017 CHI Conference on
Human Factors in Computing Systems*, 1290–1294.
<https://doi.org/10.1145/3025453.3025912>

Székely, G. J., Rizzo, M. L. and Bakirov, N. K. (2007). Measuring and
testing dependence by correlation of distances. *The Annals of
Statistics*, 35(6), 2769–2794.
<https://doi.org/10.1214/009053607000000505>

Viole, F. and Nawrocki, D. *Nonlinear Nonparametric Statistics: Using
Partial Moments*, second edition.
<https://ovvo-financial.github.io/NNS/book/>
