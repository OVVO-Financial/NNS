Sunspots: NNS.ARMA forecasts on the windows of a Keras LSTM study
================

- [Data and windows](#data-and-windows)
- [NNS on each window](#nns-on-each-window)
- [Forecasts that need no tuning](#forecasts-that-need-no-tuning)
- [Results](#results)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

Matt Dancho’s [Keras LSTM sunspots
example](https://www.business-science.io/timeseries-analysis/2018/04/18/keras-lstm-sunspots-time-series-prediction.html)
(2018) forecast eleven 120-month windows of R’s monthly sunspot numbers
with a stateful LSTM. This page forecasts the same eleven windows with
`NNS.ARMA.optim`. It replaces an archived page:

- the archived page trained NNS on every month before each window, while
  the LSTM trained on the 600 months before it. This page reports both;
- the LSTM’s errors are those the archived page copied from the blog
  post. Keras is not run here, so they are not reproduced;
- this page adds three forecasts that need no tuning, scored on the same
  windows: the values of one 11-year solar cycle earlier, an automatic
  ARIMA model and the training mean.

## Data and windows

`sunspot.month` holds the mean monthly sunspot number from January 1749
to September 2013. It is the series before the 2015 recalibration by
SILSO, the same version the blog post and the archived page used.

The LSTM study cut the series with a rolling origin: 600 months of
training, the next 120 months to forecast, and each window starting 241
months after the one before. The last month of each window matches the
archived page’s list, from December 1808 to October 2009.

``` r
x <- as.numeric(sunspot.month)
month <- function(i) format(as.Date(paste(1749 + (i - 1) %/% 12, (i - 1) %% 12 + 1, 1,
                                          sep = "-")), "%b %Y")
first_test <- 600 + 241 * (0:10) + 1
data.frame(window = 1:11, training_from = month(first_test - 600),
           test_from = month(first_test), test_to = month(first_test + 119))
#>    window training_from test_from  test_to
#> 1       1      Jan 1749  Jan 1799 Dec 1808
#> 2       2      Feb 1769  Feb 1819 Jan 1829
#> 3       3      Mar 1789  Mar 1839 Feb 1849
#> 4       4      Apr 1809  Apr 1859 Mar 1869
#> 5       5      May 1829  May 1879 Apr 1889
#> 6       6      Jun 1849  Jun 1899 May 1909
#> 7       7      Jul 1869  Jul 1919 Jun 1929
#> 8       8      Aug 1889  Aug 1939 Jul 1949
#> 9       9      Sep 1909  Sep 1959 Aug 1969
#> 10     10      Oct 1929  Oct 1979 Sep 1989
#> 11     11      Nov 1949  Nov 1999 Oct 2009
```

<div class="figure" style="text-align: center">

<img src="Sunspots_example_files/figure-gfm/series-figure-1.png" alt="Monthly sunspot numbers. The shaded bands are the eleven 120-month test windows."  />
<p class="caption">
Monthly sunspot numbers. The shaded bands are the eleven 120-month test
windows.
</p>

</div>

## NNS on each window

For each window, the periods and the model are chosen from the training
months alone. `NNS.seas` finds the periods at which they repeat, rounded
to whole years (`modulo = 12`), and `NNS.ARMA.optim` searches
combinations of them, scoring each by its root mean squared error (RMSE)
on the last 120 training months after fitting on the months before. It
then forecasts the 120 test months from all the training months.

``` r
nns_forecast <- function(training) {
  periods <- NNS.seas(training, modulo = 12, plot = FALSE)$periods
  fit <- NNS.ARMA.optim(training, h = 120, seasonal.factor = periods,
                        obj.fn = expression(sqrt(mean((predicted - actual)^2))),
                        objective = "min", print.trace = FALSE, ncores = 1)
  list(forecast = fit$results, periods = fit$periods, method = fit$method)
}
rmse <- function(forecast, actual) sqrt(mean((forecast - actual)^2))

nns_all <- lapply(first_test, function(s) nns_forecast(x[1:(s - 1)]))
nns_600 <- lapply(first_test, function(s) nns_forecast(x[(s - 600):(s - 1)]))
```

## Forecasts that need no tuning

- **11 years earlier**: each test month takes the value 132 months
  before it, one mean solar cycle;
- **ARIMA**: `forecast::auto.arima` (Hyndman and Khandakar 2008) fitted
  to the 600 training months;
- **training mean**: the mean of the 600 training months.

``` r
library(forecast)
baselines <- t(sapply(first_test, function(s) {
  test <- x[s:(s + 119)]
  training <- x[(s - 600):(s - 1)]
  arima <- forecast(auto.arima(ts(training, frequency = 12)), h = 120)$mean
  c("11 years earlier" = rmse(x[(s - 132):(s - 13)], test),
    "ARIMA" = rmse(arima, test),
    "training mean" = rmse(rep(mean(training), 120), test))
}))
```

## Results

``` r
lstm <- c(48.2, 17.4, 41, 26.6, 22.2, 49, 18.1, 54.9, 28, 38.4, 34.2)
archived_nns <- c(23.20313, 26.36671, 31.80686, 30.10533, 34.32120, 24.93657,
                  26.22320, 67.10959, 26.13460, 29.38657, 33.57341)
test_rmse <- function(fits) sapply(seq_along(first_test), function(i)
  rmse(fits[[i]]$forecast, x[first_test[i]:(first_test[i] + 119)]))
rmse_table <- cbind(
  "LSTM, 600 months (reported)" = lstm,
  "NNS, all earlier months" = test_rmse(nns_all),
  "NNS, 600 months" = test_rmse(nns_600),
  baselines,
  "NNS, archived page" = archived_nns)
rownames(rmse_table) <- month(first_test)
round(rbind(rmse_table, mean = colMeans(rmse_table), sd = apply(rmse_table, 2, sd)), 1)
#>          LSTM, 600 months (reported) NNS, all earlier months NNS, 600 months
#> Jan 1799                        48.2                    40.1            40.1
#> Feb 1819                        17.4                    19.1            34.1
#> Mar 1839                        41.0                    44.2            81.4
#> Apr 1859                        26.6                    22.5            26.7
#> May 1879                        22.2                    30.5            64.6
#> Jun 1899                        49.0                    21.5            45.1
#> Jul 1919                        18.1                    18.1            27.6
#> Aug 1939                        54.9                    68.8            30.5
#> Sep 1959                        28.0                    32.4            72.2
#> Oct 1979                        38.4                    39.0            60.5
#> Nov 1999                        34.2                    23.2            50.2
#> mean                            34.4                    32.7            48.5
#> sd                              13.0                    15.0            18.9
#>          11 years earlier ARIMA training mean NNS, archived page
#> Jan 1799             56.5  20.5          32.5               23.2
#> Feb 1819             15.7  22.3          32.7               26.4
#> Mar 1839             32.7  46.9          46.8               31.8
#> Apr 1859             20.8  41.5          31.9               30.1
#> May 1879             41.0  29.4          30.8               34.3
#> Jun 1899             30.6  21.2          29.3               24.9
#> Jul 1919             23.3  52.9          27.4               26.2
#> Aug 1939             39.3  60.3          59.9               67.1
#> Sep 1959             46.3 127.3          41.3               26.1
#> Oct 1979             46.9  59.4          61.1               29.4
#> Nov 1999             38.7  14.0          51.1               33.6
#> mean                 35.6  45.1          40.4               32.1
#> sd                   12.4  31.9          12.4               12.2
```

<div class="figure" style="text-align: center">

<img src="Sunspots_example_files/figure-gfm/rmse-figure-1.png" alt="RMSE of each window's 120-month forecast, by the first month of the window. The LSTM values are those reported in the blog post."  />
<p class="caption">
RMSE of each window’s 120-month forecast, by the first month of the
window. The LSTM values are those reported in the blog post.
</p>

</div>

``` r
c(all_months_beats_lstm = sum(rmse_table[, "NNS, all earlier months"] < lstm),
  `600_months_beats_lstm` = sum(rmse_table[, "NNS, 600 months"] < lstm))
#> all_months_beats_lstm 600_months_beats_lstm 
#>                     5                     3
```

The periods `NNS.ARMA.optim` chose, in months, for each window:

``` r
data.frame(window = month(first_test),
           all_months = sapply(nns_all, function(f) paste(f$periods, collapse = " ")),
           months_600 = sapply(nns_600, function(f) paste(f$periods, collapse = " ")))
#>      window                     all_months months_600
#> 1  Jan 1799                         120 96     120 96
#> 2  Feb 1819                    168 132 144         96
#> 3  Mar 1839                            144         12
#> 4  Apr 1859                    144 252 132        120
#> 5  May 1879                            132        120
#> 6  Jun 1899                        132 276        120
#> 7  Jul 1919 276 108 96 144 132 288 384 408         12
#> 8  Aug 1939                108 408 276 264        120
#> 9  Sep 1959                        132 384    120 108
#> 10 Oct 1979                    516 264 384        120
#> 11 Nov 1999                            384    120 108
```

## Summary

- Trained on every earlier month, as on the archived page,
  `NNS.ARMA.optim` averaged an RMSE of 32.7 over the eleven windows
  (32.1 on the archived page), against 34.4 reported for the LSTM, and
  had the lower error in 5 of the 11 windows.
- Trained on the same 600 months as the LSTM, it averaged 48.5 and had
  the lower error in 3. Fifty years hold about four and a half solar
  cycles, and `NNS.ARMA.optim` holds the last ten years back for
  validation.
- Repeating the cycle of 11 years earlier averaged 35.6, ARIMA 45.1 and
  the training mean 40.4.
- Eleven windows are few, and each method’s error varies widely from
  window to window, so no ranking here should be read as settled.

## Reproduce

Build this page from the repository root. It takes about a minute and
needs the `forecast` package.

``` sh
Rscript examples/build-examples.R Sunspots_example.Rmd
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

Dancho, M. (2018). Time series deep learning: forecasting sunspots with
Keras stateful LSTM in R. *Business Science*, 18 April 2018.
<https://www.business-science.io/timeseries-analysis/2018/04/18/keras-lstm-sunspots-time-series-prediction.html>

Hyndman, R. J. and Khandakar, Y. (2008). Automatic time series
forecasting: the forecast package for R. *Journal of Statistical
Software*, 27(3), 1–22. <https://doi.org/10.18637/jss.v027.i03>
