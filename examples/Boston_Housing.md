Boston Housing Example
================

- [Introduction](#introduction)
- [NNS.stack](#nnsstack)
- [Random forest and linear
  regression](#random-forest-and-linear-regression)
- [Comments](#comments)
- [Reproduce](#reproduce)

This page refreshes an archived example with NNS 14.3.1. The seeded
split is unchanged. The NNS values below come from this build and differ
from the archived page’s; the random forest result is unchanged.

## Introduction

The Boston housing data were taken from the StatLib library, maintained
at Carnegie Mellon University, and are available from the UCI Machine
Learning Repository. They hold 506 observations of 14 attributes, the
median value of owner-occupied homes in \$1000s and 13 predictors:

- CRIM: per capita crime rate by town
- ZN: proportion of residential land zoned for lots over 25,000 sq. ft.
- INDUS: proportion of non-retail business acres per town
- CHAS: Charles River dummy variable (1 if the tract bounds the river,
  else 0)
- NOX: nitric oxides concentration (parts per 10 million)
- RM: average number of rooms per dwelling
- AGE: proportion of owner-occupied units built before 1940
- DIS: weighted distances to five Boston employment centres
- RAD: index of accessibility to radial highways
- TAX: full-value property-tax rate per \$10,000
- PTRATIO: pupil-teacher ratio by town
- B: $1000(B_k - 0.63)^2$, where $B_k$ is the proportion of Black
  residents by town. The original authors built this variable on an
  assumption about racial composition and house prices; it is kept here
  only to reproduce the archived comparison.
- LSTAT: percentage of lower-status population
- MEDV: median value of owner-occupied homes in \$1000s (the response)

``` r
library(mlbench)
data("BostonHousing")
str(BostonHousing)
#> 'data.frame':    506 obs. of  14 variables:
#>  $ crim   : num  0.00632 0.02731 0.02729 0.03237 0.06905 ...
#>  $ zn     : num  18 0 0 0 0 0 12.5 12.5 12.5 12.5 ...
#>  $ indus  : num  2.31 7.07 7.07 2.18 2.18 2.18 7.87 7.87 7.87 7.87 ...
#>  $ chas   : Factor w/ 2 levels "0","1": 1 1 1 1 1 1 1 1 1 1 ...
#>  $ nox    : num  0.538 0.469 0.469 0.458 0.458 0.458 0.524 0.524 0.524 0.524 ...
#>  $ rm     : num  6.58 6.42 7.18 7 7.15 ...
#>  $ age    : num  65.2 78.9 61.1 45.8 54.2 58.7 66.6 96.1 100 85.9 ...
#>  $ dis    : num  4.09 4.97 4.97 6.06 6.06 ...
#>  $ rad    : num  1 2 2 3 3 3 5 5 5 5 ...
#>  $ tax    : num  296 242 242 222 222 222 311 311 311 311 ...
#>  $ ptratio: num  15.3 17.8 17.8 18.7 18.7 18.7 15.2 15.2 15.2 15.2 ...
#>  $ b      : num  397 397 393 395 397 ...
#>  $ lstat  : num  4.98 9.14 4.03 2.94 5.33 ...
#>  $ medv   : num  24 21.6 34.7 33.4 36.2 28.7 22.9 27.1 16.5 18.9 ...
```

## NNS.stack

`NNS.reg` is the nonparametric regression most of NNS is built on.
`NNS.stack` tests the number of clusters, the `n.best` parameter of
`NNS.reg`, and the correlation threshold of the `NNS.reg` dimension
reduction regression, then combines the two. It accepts continuous and
categorical variables without preprocessing or transformations.

``` r
library(caret)
set.seed(12345)

# Data partitioning
inTrain <- createDataPartition(y = BostonHousing$medv, p = 0.70, list = FALSE)
training <- BostonHousing[inTrain, ]
testing <- BostonHousing[-inTrain, ]

nns_reg_estimates <- NNS.stack(training[, -14], training[, 14],
                               IVs.test = testing[, -14],
                               obj.fn = expression(sqrt(mean((predicted - actual)^2))),
                               objective = "min", status = FALSE)

rmse <- function(predicted) sqrt(mean((predicted - testing$medv)^2))

# RMSE of the NNS regression
rmse(nns_reg_estimates$reg)
#> [1] 3.584866
# RMSE of the NNS dimension reduction regression
rmse(nns_reg_estimates$dim.red)
#> [1] 3.977011
# RMSE of the combination
stack_rmse <- rmse(nns_reg_estimates$stack)
stack_rmse
#> [1] 3.655872
```

The archived page reported an RMSE of 2.96 for the combination. On the
same split the current package gives 3.66.

## Random forest and linear regression

The random forest uses the same split and seed as the archived page. A
linear regression on all predictors is added for reference.

``` r
library(randomForest)
set.seed(12345)
fit.rf <- randomForest(formula = medv ~ ., data = training)
pred.rf <- predict(fit.rf, testing)
forest_rmse <- rmse(pred.rf)
forest_rmse
#> [1] 2.371259

linear_rmse <- rmse(predict(lm(medv ~ ., data = training), testing))
linear_rmse
#> [1] 4.002019
```

<div class="figure" style="text-align: center">

<img src="Boston_Housing_files/figure-gfm/predictions-figure-1.png" alt="Predicted against actual median values for the 150 test tracts. Points on the dashed line are predicted exactly."  />
<p class="caption">
Predicted against actual median values for the 150 test tracts. Points
on the dashed line are predicted exactly.
</p>

</div>

On this split the random forest has the lowest test RMSE, 2.37, against
3.66 for `NNS.stack` and 4.00 for linear regression.

## Comments

This single-seed example shows the NNS multivariate regression on a
standard problem; one split cannot rank methods, and numerous seeds are
required for a more robust comparison, as in the [NNS
vs. XGBoost](xgboost_example.md) example. Whether the goal is
classification or interpolation and extrapolation of continuous
variables, `NNS.reg` can be applied without preprocessing.

`NNS.reg` is not a black-box method: NNS dynamically partitions the
regressors and finds conditional outputs from those partitions. Unlike
tree-based methods, it can extrapolate beyond the range of the observed
regressors. For further applications, see:

- [Classification Using NNS Clustering
  Analysis](https://ssrn.com/abstract=2864711)
- [NNS Forecasting Presentation](https://ssrn.com/abstract=3382300)
- [The 7 Reasons Most Econometric Investments Fail: NNS Contributions
  Towards Solutions](7_Econometric_Reasons.md)

The example follows <https://rpubs.com/chocka314/251613>.

## Reproduce

Build this page from the repository root. It takes under a minute and
needs the `mlbench`, `caret` and `randomForest` packages.

``` sh
Rscript examples/build-examples.R Boston_Housing.Rmd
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
#> [1] randomForest_4.7-1.1 caret_6.0-94         lattice_0.22-5      
#> [4] ggplot2_3.4.4        mlbench_2.1-3.1      NNS_14.3.1          
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.4         xfun_0.41            recipes_1.0.9       
#>  [4] vctrs_0.6.5          tools_4.3.3          generics_0.1.3      
#>  [7] stats4_4.3.3         parallel_4.3.3       tibble_3.2.1        
#> [10] fansi_1.0.5          highr_0.10           pkgconfig_2.0.3     
#> [13] ModelMetrics_1.2.2.2 Matrix_1.6-5         data.table_1.14.10  
#> [16] RcppParallel_6.2.1   lifecycle_1.0.4      compiler_4.3.3      
#> [19] stringr_1.5.1        munsell_0.5.0        codetools_0.2-19    
#> [22] htmltools_0.5.7      class_7.3-22         yaml_2.3.8          
#> [25] prodlim_2023.08.28   pillar_1.9.0         MASS_7.3-60.0.1     
#> [28] gower_1.0.1          iterators_1.0.14     rpart_4.1.23        
#> [31] foreach_1.5.2        nlme_3.1-164         parallelly_1.37.1   
#> [34] lava_1.7.3           tidyselect_1.2.0     digest_0.6.34       
#> [37] stringi_1.8.3        future_1.33.1        dplyr_1.1.4         
#> [40] reshape2_1.4.4       purrr_1.0.2          listenv_0.9.1       
#> [43] splines_4.3.3        fastmap_1.1.1        grid_4.3.3          
#> [46] colorspace_2.1-0     cli_3.6.6            magrittr_2.0.3      
#> [49] survival_3.5-8       utf8_1.2.4           future.apply_1.11.1 
#> [52] withr_3.0.3          scales_1.3.0         lubridate_1.9.3     
#> [55] timechange_0.3.0     rmarkdown_2.25       globals_0.16.2      
#> [58] nnet_7.3-19          timeDate_4032.109    evaluate_1.0.5      
#> [61] knitr_1.45           hardhat_1.3.1        rlang_1.3.0         
#> [64] Rcpp_1.1.2           glue_1.7.0           pROC_1.18.5         
#> [67] ipred_0.9-14         R6_2.6.1             plyr_1.8.9
```
