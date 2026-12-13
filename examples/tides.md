Tide prediction with NNS
================

- [Data](#data)
- [NNS](#nns)
- [Harmonic regression](#harmonic-regression)
- [Results](#results)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

John Mount’s post [Lord Kelvin, Data
Scientist](http://www.win-vector.com/blog/2019/08/lord-kelvin-data-scientist/)
predicts tides from the frequencies that tidal theory supplies and
compares them with frequencies found in the data. This page forecasts
the same kind of six-minute water levels with `NNS.ARMA.optim`, which
finds its periods in the data, and compares it with a regression on the
theoretical frequencies and with NOAA’s published prediction. It
replaces an archived page:

- the archived page read `tides.RDS`, a file that is not in this
  repository. This page uses the six-minute water levels on the
  repository’s data branch, checked and saved as
  `examples/data/tides_6min.csv.gz` by
  [`prepare_tides.R`](data/prepare_tides.R);
- the levels are in feet. The file has the columns of a NOAA water-level
  download but does not record the station or the datum;
- the file’s `dt` column is not GMT. It is the same instant written as
  US Eastern local time without a time zone, four or five hours earlier.
  This page dates each reading from the file’s GMT date and time columns
  ([provenance](data/tides_provenance.txt));
- the archived page measured accuracy by the squared correlation between
  forecast and actual, which ignores a forecast’s level and scale. This
  page also reports the root mean squared error (RMSE) and the mean
  absolute error (MAE) in feet;
- the archived page also took the median forecast of generic models
  (ETS, ARIMA and complex exponential smoothing; its theta forecast
  failed), which had a squared correlation of 0.0000002 with the actual
  tides. This page compares NNS with tide-specific predictions instead.

## Data

``` r
tides <- read.csv("data/tides_6min.csv.gz")
tides$time_gmt <- as.POSIXct(tides$time_gmt, format = "%Y-%m-%d %H:%M", tz = "UTC")
str(tides)
#> 'data.frame':    226080 obs. of  3 variables:
#>  $ time_gmt         : POSIXct, format: "2017-01-01 00:00:00" "2017-01-01 00:06:00" ...
#>  $ observed_ft      : num  2.12 1.97 1.88 1.78 1.66 1.5 1.41 1.26 1.14 1 ...
#>  $ noaa_predicted_ft: num  1.85 1.7 1.54 1.39 1.25 ...

cut <- as.POSIXct("2019-07-15 00:00", tz = "UTC")
train <- tides[tides$time_gmt < cut, ]
test <- tides[tides$time_gmt >= cut, ]
c(train = nrow(train), test = nrow(test))
#>  train   test 
#> 222000   4080
range(test$time_gmt)
#> [1] "2019-07-15 00:00:00 UTC" "2019-07-31 23:54:00 UTC"
```

As on the archived page, the forecasts cover the readings from 15 July
2019, 17 days of 240 readings, and every choice is made on the 222,000
earlier readings, from 1 January 2017.

## NNS

`NNS.seas` finds the periods, in readings, at which the training series
repeats. `modulo = 240` adds, for each period found, the multiples of
240 readings (whole days) on either side of it, and `mod.only = FALSE`
keeps the periods found as well.

``` r
seasonality <- NNS.seas(train$observed_ft, modulo = 240, mod.only = FALSE,
                        plot = FALSE)
length(seasonality$periods)
#> [1] 10872
head(seasonality$periods)
#> [1] 42603 42602 39249 42604 39248 42601
```

As on the archived page, `NNS.ARMA.optim` then searches the first 200
periods shorter than 44,000 readings (about 306 days). It scores each
combination on the last 4,080 training readings, 17 days, after fitting
on the readings before them, and forecasts the 4,080 test readings from
the full training series with the best one.

``` r
candidates <- seasonality$periods[seasonality$periods < 44000][1:200]
nns <- NNS.ARMA.optim(train$observed_ft, h = nrow(test),
                      training.set = nrow(train) - nrow(test),
                      seasonal.factor = candidates, print.trace = FALSE)
nns$periods
#> [1] 39246 22980
nns$periods / 240   # in days
#> [1] 163.525  95.750
nns$method
#> [1] "lin"
```

Each chosen period is a lag at which the training series nearly repeats
itself:

``` r
lag_correlation <- function(k, y = train$observed_ft)
  cor(y[-(1:k)], y[1:(length(y) - k)])
sapply(nns$periods, lag_correlation)
#> [1] 0.9550558 0.7882863
```

## Harmonic regression

Tide tables are computed from constituents whose frequencies follow from
the motions of the moon and the sun. The speeds below, in degrees per
hour, are those of the constituents NOAA uses (Parker 2007). A linear
regression on the cosine and sine of each speed, fitted to the training
readings only, estimates every constituent’s amplitude and phase, as
Kelvin’s tide-predicting machine did mechanically.

``` r
speeds <- c(M2 = 28.9841042, S2 = 30, N2 = 28.4397295, K2 = 30.0821373,
            K1 = 15.0410686, O1 = 13.9430356, P1 = 14.9589314, Q1 = 13.3986609,
            M4 = 57.9682084, MS4 = 58.9841042, MN4 = 57.4238337, M6 = 86.9523127,
            Mf = 1.0980331, Mm = 0.5443747, Ssa = 0.0821373, Sa = 0.0410686,
            `2N2` = 27.8953548, MU2 = 27.9682084, NU2 = 28.5125831, L2 = 29.5284789,
            T2 = 29.9589333, J1 = 15.5854433, OO1 = 16.1391017, M3 = 43.4761563,
            `2Q1` = 12.8542862, RHO1 = 13.4715145, LAM2 = 29.4556253, M1 = 14.4966939,
            `2SM2` = 31.0158958, MK3 = 44.0251729, `2MK3` = 42.9271398, S4 = 60,
            S6 = 90, M8 = 115.9364166, S1 = 15)
hours <- function(t) as.numeric(difftime(t, as.POSIXct("2017-01-01", tz = "UTC"),
                                         units = "hours"))
waves <- function(t) {
  angle <- outer(hours(t), speeds * pi / 180)
  cbind(cos(angle), sin(angle))
}
harmonic_fit <- lm(train$observed_ft ~ waves(train$time_gmt))
harmonic <- drop(cbind(1, waves(test$time_gmt)) %*% coef(harmonic_fit))
length(speeds)
#> [1] 35
```

## Results

``` r
score <- function(forecast, actual = test$observed_ft)
  c(RMSE = sqrt(mean((forecast - actual)^2)),
    MAE = mean(abs(forecast - actual)),
    squared_correlation = cor(forecast, actual)^2)
results <- rbind("NNS.ARMA.optim" = score(nns$results),
                 "harmonic regression" = score(harmonic),
                 "NOAA prediction" = score(test$noaa_predicted_ft),
                 "training mean" = c(score(rep(mean(train$observed_ft), nrow(test)))[1:2],
                                     squared_correlation = NA))
round(results, 3)
#>                      RMSE   MAE squared_correlation
#> NNS.ARMA.optim      0.441 0.355               0.953
#> harmonic regression 0.153 0.125               0.994
#> NOAA prediction     0.191 0.161               0.995
#> training mean       1.751 1.404                  NA
```

<div class="figure" style="text-align: center">

<img src="tides_files/figure-gfm/forecast-figure-1.png" alt="Observed water level and the NNS.ARMA.optim forecast over the 17 test days."  />
<p class="caption">
Observed water level and the NNS.ARMA.optim forecast over the 17 test
days.
</p>

</div>

<div class="figure" style="text-align: center">

<img src="tides_files/figure-gfm/error-figure-1.png" alt="Forecast error (forecast minus observed) over the 17 test days."  />
<p class="caption">
Forecast error (forecast minus observed) over the 17 test days.
</p>

</div>

### Prediction intervals

`NNS.ARMA.optim` also returns 95% prediction intervals, built from its
errors on the 17 validation days.

``` r
inside <- test$observed_ft >= nns$lower.pred.int & test$observed_ft <= nns$upper.pred.int
c(coverage = mean(inside),
  mean_width = mean(nns$upper.pred.int - nns$lower.pred.int))
#>   coverage mean_width 
#>  0.6980392  0.9096248
```

## Summary

- With every choice made on readings before 15 July 2019, the
  `NNS.ARMA.optim` forecast of the next 17 days had an RMSE of 0.44 feet
  and a squared correlation of 0.953 with the observed levels, against
  1.75 feet for the training mean. The archived page, on its own copy of
  the data, reported a squared correlation of 0.953 from the same
  search.
- A regression on the 35 theoretical tidal frequencies, fitted to the
  same training readings, had an RMSE of 0.15 feet and NOAA’s published
  prediction 0.19 feet. With the frequencies known in advance, the
  regression’s RMSE was 65% below that of `NNS.ARMA.optim`.
- `NNS.ARMA.optim` found its periods in the data alone: lags of 163.5
  and 95.8 days, at which the training series nearly repeats itself,
  rather than the hours-long cycles of individual constituents.
- The 95% prediction intervals, built from 17 validation days, covered
  only 69.8% of the observed levels in the 17 test days.

## Reproduce

Build this page from the repository root. It takes about two minutes.

``` sh
Rscript examples/build-examples.R tides.Rmd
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
#> [1] forecast_8.21.1 NNS_14.3.1     
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.4       dplyr_1.1.4        compiler_4.3.3     highr_0.10        
#>  [5] tidyselect_1.2.0   Rcpp_1.1.2         parallel_4.3.3     scales_1.3.0      
#>  [9] yaml_2.3.8         fastmap_1.1.1      lattice_0.22-5     ggplot2_3.4.4     
#> [13] R6_2.6.1           generics_0.1.3     curl_5.2.0         lmtest_0.9-40     
#> [17] knitr_1.45         tibble_3.2.1       munsell_0.5.0      nnet_7.3-19       
#> [21] timeDate_4032.109  pillar_1.9.0       rlang_1.3.0        quantmod_0.4.26   
#> [25] utf8_1.2.4         urca_1.3-3         xfun_0.41          quadprog_1.5-8    
#> [29] RcppParallel_6.2.1 cli_3.6.6          magrittr_2.0.3     xts_0.13.2        
#> [33] digest_0.6.34      grid_4.3.3         nlme_3.1-164       lifecycle_1.0.4   
#> [37] fracdiff_1.5-3     vctrs_0.6.5        evaluate_1.0.5     glue_1.7.0        
#> [41] tseries_0.10-55    zoo_1.8-12         fansi_1.0.5        colorspace_2.1-0  
#> [45] TTR_0.24.4         rmarkdown_2.25     tools_4.3.3        pkgconfig_2.0.3   
#> [49] htmltools_0.5.7
```

## References

Mount, J. (2019). Lord Kelvin, data scientist. *Win-Vector Blog*, August
2019.
<http://www.win-vector.com/blog/2019/08/lord-kelvin-data-scientist/>

Parker, B. B. (2007). *Tidal Analysis and Prediction*. NOAA Special
Publication NOS CO-OPS 3. National Oceanic and Atmospheric
Administration, Silver Spring, MD.
