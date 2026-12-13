NNS.ARMA and prophet on the same forecast windows
================

- [Data](#data)
- [How each method is tuned](#how-each-method-is-tuned)
- [Results](#results)
- [Summary](#summary)
- [Reproduce](#reproduce)
- [References](#references)

This page forecasts three series with `NNS.ARMA` and with prophet, the
forecasting package released by Facebook (Taylor and Letham 2018), and
scores both on the same held-out observations. It replaces an archived
page, run in November 2017 with NNS 3.7, which counted NNS ahead in six
of seven comparisons. That page:

- scored the forecasts for its second and third S&P 500 years against
  the 252 trading days before each forecast origin,
  `tail(SPY[1:l], 252)`, rather than the year being forecast;
- chose the NNS period for the Peyton Manning page views by its error on
  the test year;
- gave prophet the time stamps 1, 2, 3, … for the lynx and S&P 500
  series, so that its yearly and weekly terms did not follow the
  calendar, and scored 35 lynx forecasts against 34 observations;
- ran prophet with its defaults against NNS settings chosen by hand, and
  downloaded its data each time it was built.

Here every series has its dates, the data are saved in this repository,
and both methods tune their settings on the same validation window. The
untuned forecasts of the archived page are kept for comparison. The
Peyton Manning series is left out: its file belongs to the prophet
project’s examples and is not saved here.

## Data

``` r
library(prophet)

retail <- read.csv("data/retail_sales_monthly.csv")
spy <- read.csv("data/spy_daily.csv")
series <- list(
  retail = data.frame(ds = as.Date(retail$date), y = retail$sales),
  lynx = data.frame(ds = as.Date(sprintf("%d-01-01", 1821:1934)),
                    y = as.numeric(lynx)),
  spy = data.frame(ds = as.Date(spy$date), y = spy$adjusted))
sapply(series, nrow)
#> retail   lynx    spy 
#>    293    114   2728
```

- **Retail sales**: US retail and food services sales, in millions of
  dollars and not seasonally adjusted, for the 293 months from January
  1992 to May 2016. These are the months of the retail sales file among
  prophet’s examples, which the archived page downloaded. This copy is
  the Census Bureau series as FRED publishes it now (series RSAFSNA).
  Its values differ somewhat from that file’s: the archived page’s
  figure starts near 146,000, this series at 142,051. As on the archived
  page, the last 50 months are forecast.
- **Lynx**: R’s `lynx` data, the number of lynx trapped in Canada each
  year from 1821 to 1934 (Campbell and Walker 1977), which rises and
  falls in a cycle of about ten years. As on the archived page, the
  first 80 years train the models and the last 34 test them.
- **SPY**: daily closing prices of the SPDR S&P 500 ETF from Yahoo
  Finance, adjusted for dividends, for the range the archived page
  downloaded, 3 January 2007 to 31 October 2017. Each of the last three
  years of 252 trading days is forecast from all the days before it.
  Yahoo rescales past adjusted prices after each dividend, so these
  prices are a constant multiple of those the archived page used.

[`data/fetch_prophet_comparison.R`](data/fetch_prophet_comparison.R)
downloads both files again, and
[`data/prophet_comparison_provenance.txt`](data/prophet_comparison_provenance.txt)
records when they were downloaded.

``` r
windows <- data.frame(
  window = c("Retail sales", "Lynx", "SPY to Oct 2015", "SPY to Oct 2016",
             "SPY to Oct 2017"),
  series = c("retail", "lynx", "spy", "spy", "spy"),
  h = c(50, 34, 252, 252, 252))
windows$n_train <- c(nrow(series$retail) - 50, 80, nrow(series$spy) - c(3, 2, 1) * 252)

span <- function(i, rows) {
  ds <- series[[windows$series[i]]]$ds[rows]
  paste(format(min(ds)), "to", format(max(ds)))
}
data.frame(window = windows$window, h = windows$h,
           validation = sapply(seq_len(nrow(windows)), function(i)
             span(i, windows$n_train[i] - windows$h[i] + seq_len(windows$h[i]))),
           test = sapply(seq_len(nrow(windows)), function(i)
             span(i, windows$n_train[i] + seq_len(windows$h[i]))))
#>            window   h               validation                     test
#> 1    Retail sales  50 2008-02-01 to 2012-03-01 2012-04-01 to 2016-05-01
#> 2            Lynx  34 1867-01-01 to 1900-01-01 1901-01-01 to 1934-01-01
#> 3 SPY to Oct 2015 252 2013-10-31 to 2014-10-30 2014-10-31 to 2015-10-30
#> 4 SPY to Oct 2016 252 2014-10-31 to 2015-10-30 2015-11-02 to 2016-10-31
#> 5 SPY to Oct 2017 252 2015-11-02 to 2016-10-31 2016-11-01 to 2017-10-31
```

## How each method is tuned

Each method may tune its settings on the same validation window: the
last `h` training observations, as many as the test window holds. It
fits each candidate setting to the training observations before that
window, forecasts the window, and keeps the setting with the lowest root
mean squared error (RMSE). Refit with that setting to all the training
observations, it then forecasts the test window.

- **NNS**: `NNS.seas` finds the periods at which the training series
  repeats, rounded to whole years for the monthly retail series
  (`modulo = 12`). `NNS.ARMA.optim` chooses among combinations of those
  periods and among its linear and nonlinear methods.
- **prophet**: a grid of at most 40 settings. Five values of
  `changepoint.prior.scale`, which sets how freely the trend may bend
  (the default is 0.05), are crossed with additive or multiplicative
  seasonality and with an optional extra cycle. The extra cycle, added
  with `add_seasonality`, is one of the three strongest periods of four
  or more observations that `NNS.seas` found and prophet does not
  already model, so prophet can use the same candidate periods as NNS.
  prophet’s own seasonal terms follow each series’ frequency: yearly for
  the monthly retail series, yearly and weekly for the daily SPY prices,
  and none for the annual lynx counts.

Three forecasts are not tuned:

- **prophet, defaults**: prophet with its default settings, as on the
  archived page;
- **NNS, archived settings**: the settings the archived page chose by
  hand: a period of 12 months with the linear method for the retail
  series, the two strongest periods with the linear method for the lynx,
  and periods of 1, 5, 21, 63, 126 and 252 trading days with the
  nonlinear method for SPY;
- **naive**: the last training value, or for the retail series the same
  month of the last training year.

``` r
settings <- list(
  retail = list(days = 365.25 / 12, seasonalities = "yearly", built_in = 12,
                modulo = 12, archived = list(seasonal.factor = 12, method = "lin")),
  lynx = list(days = 365.25, seasonalities = character(0), built_in = numeric(0),
              modulo = NULL,
              archived = list(seasonal.factor = FALSE, best.periods = 2, method = "lin")),
  spy = list(days = 365.25 / 252, seasonalities = c("yearly", "weekly"),
             built_in = c(5, 252), modulo = NULL,
             archived = list(seasonal.factor = c(1, 5, 21, 63, 126, 252),
                             method = "nonlin")))
```

`days` converts a period in observations to the calendar days prophet
expects. prophet’s optimizer sometimes stops early; prophet then refits
the model with Newton’s method, and the code below counts those refits.

``` r
rmse <- function(forecast, actual) sqrt(mean((forecast - actual)^2))

prophet_fits <- 0
newton_refits <- 0
fit_counted <- function(expr) {
  prophet_fits <<- prophet_fits + 1
  withCallingHandlers(expr, message = function(m) {
    if (grepl("Falling back to Newton", conditionMessage(m))) newton_refits <<- newton_refits + 1
    invokeRestart("muffleMessage")
  })
}

# One prophet forecast. uncertainty.samples = 0 skips the simulated
# intervals, which the point forecasts do not use.
prophet_forecast <- function(history, future, s, cps, mode, period) {
  m <- prophet(changepoint.prior.scale = cps, seasonality.mode = mode,
               yearly.seasonality = "yearly" %in% s$seasonalities,
               weekly.seasonality = "weekly" %in% s$seasonalities,
               daily.seasonality = FALSE, uncertainty.samples = 0, fit = FALSE)
  if (!is.na(period)) m <- add_seasonality(m, name = "cycle", period = period * s$days,
                                           fourier.order = min(5, floor(period / 2)))
  m <- fit_counted(fit.prophet(m, history))
  predict(m, future["ds"])$yhat
}

run_window <- function(i) {
  w <- windows[i, ]
  s <- settings[[w$series]]
  d <- series[[w$series]]
  train <- d[seq_len(w$n_train), ]
  test <- d[w$n_train + seq_len(w$h), ]
  before <- seq_len(w$n_train - w$h)          # fitted during validation
  validation <- w$n_train - w$h + seq_len(w$h)

  periods <- NNS.seas(train$y, modulo = s$modulo, plot = FALSE)$periods
  nns <- NNS.ARMA.optim(train$y, h = w$h, training.set = w$n_train - w$h,
                        seasonal.factor = periods,
                        obj.fn = expression(sqrt(mean((predicted - actual)^2))),
                        objective = "min", print.trace = FALSE, ncores = 1)
  nns_archived <- do.call(NNS.ARMA, c(list(variable = train$y, h = w$h, plot = FALSE),
                                      s$archived))

  extra <- head(setdiff(periods[periods >= 4], s$built_in), 3)
  grid <- expand.grid(cps = c(0.001, 0.01, 0.05, 0.1, 0.5),
                      mode = c("additive", "multiplicative"),
                      period = c(NA, extra), stringsAsFactors = FALSE)
  grid$validation_rmse <- sapply(seq_len(nrow(grid)), function(k)
    rmse(prophet_forecast(train[before, ], train[validation, ], s,
                          grid$cps[k], grid$mode[k], grid$period[k]),
         train$y[validation]))
  best <- grid[which.min(grid$validation_rmse), ]
  prophet_tuned <- prophet_forecast(train, test, s, best$cps, best$mode, best$period)
  prophet_default <- predict(fit_counted(prophet(train, uncertainty.samples = 0)),
                             test["ds"])$yhat

  naive <- if (w$series == "retail") rep(tail(train$y, 12), length.out = w$h) else
    rep(tail(train$y, 1), w$h)

  list(test = test,
       forecasts = cbind(naive = naive, "prophet, defaults" = prophet_default,
                         "prophet, tuned" = prophet_tuned,
                         "NNS, archived settings" = nns_archived,
                         "NNS, tuned" = nns$results),
       nns = nns, prophet = best, grid = grid)
}

results <- lapply(seq_len(nrow(windows)), run_window)
names(results) <- windows$window
c(prophet_fits = prophet_fits, newton_refits = newton_refits)
#>  prophet_fits newton_refits 
#>           110             8
```

Newton’s method refit 8 of the 110 prophet fits.

## Results

RMSE on each test window, in the series’ own units: millions of dollars,
lynx and dollars per share.

``` r
rmse_table <- t(sapply(results, function(r) apply(r$forecasts, 2, rmse, actual = r$test$y)))
digits <- ifelse(windows$series == "spy", 1, 0)
shown <- t(sapply(seq_len(nrow(rmse_table)), function(i) fmt(rmse_table[i, ], digits[i])))
dimnames(shown) <- dimnames(rmse_table)
noquote(shown)
#>                 naive  prophet, defaults prophet, tuned NNS, archived settings
#> Retail sales    43,955 49,029            10,886         7,648                 
#> Lynx            2,339  1,966             1,980          1,433                 
#> SPY to Oct 2015 8.3    12.4              11.9           7.2                   
#> SPY to Oct 2016 8.1    11.7              12.5           9.4                   
#> SPY to Oct 2017 25.9   24.4              9.4            16.9                  
#>                 NNS, tuned
#> Retail sales    10,814    
#> Lynx            1,679     
#> SPY to Oct 2015 8.0       
#> SPY to Oct 2016 8.9       
#> SPY to Oct 2017 18.2
```

The same errors as a ratio to the naive forecast’s, so that the windows
can be compared (below 1 beats the naive forecast):

``` r
round(rmse_table / rmse_table[, "naive"], 2)
#>                 naive prophet, defaults prophet, tuned NNS, archived settings
#> Retail sales        1              1.12           0.25                   0.17
#> Lynx                1              0.84           0.85                   0.61
#> SPY to Oct 2015     1              1.50           1.44                   0.86
#> SPY to Oct 2016     1              1.44           1.54                   1.15
#> SPY to Oct 2017     1              0.94           0.36                   0.65
#>                 NNS, tuned
#> Retail sales          0.25
#> Lynx                  0.72
#> SPY to Oct 2015       0.97
#> SPY to Oct 2016       1.09
#> SPY to Oct 2017       0.70
```

The settings each method chose on the validation window, and how many
settings prophet tried:

``` r
data.frame(
  window = windows$window,
  prophet_cps = sapply(results, function(r) r$prophet$cps),
  prophet_mode = sapply(results, function(r) r$prophet$mode),
  prophet_cycle = sapply(results, function(r)
    if (is.na(r$prophet$period)) "none" else as.character(r$prophet$period)),
  prophet_tried = sapply(results, function(r) nrow(r$grid)),
  NNS_periods = sapply(results, function(r) paste(r$nns$periods, collapse = " ")),
  NNS_method = sapply(results, function(r) r$nns$method),
  row.names = NULL)
#>            window prophet_cps   prophet_mode prophet_cycle prophet_tried
#> 1    Retail sales       0.001       additive            24            40
#> 2            Lynx       0.050       additive          none            30
#> 3 SPY to Oct 2015       0.100       additive          none            10
#> 4 SPY to Oct 2016       0.500 multiplicative          none            10
#> 5 SPY to Oct 2017       0.001 multiplicative          none            10
#>   NNS_periods NNS_method
#> 1       12 60        lin
#> 2        10 9        lin
#> 3           1     nonlin
#> 4           1     nonlin
#> 5           1     nonlin
```

For SPY, `NNS.seas` found no period longer than one day, so prophet had
no extra cycle to try. With a period of one day, `NNS.ARMA` regresses
the whole price series on time and extends the last price along the
slope of that regression, weighted toward its latest points: the
straight lines in the figure below.

<div class="figure" style="text-align: center">

<img src="prophet_NNS_comparison_files/figure-gfm/forecast-figure-1.png" alt="The validation window and the test window of each series, with the tuned forecasts and the naive forecast. The vertical line marks the forecast origin."  />
<p class="caption">
The validation window and the test window of each series, with the tuned
forecasts and the naive forecast. The vertical line marks the forecast
origin.
</p>

</div>

## Summary

- Tuned on the same validation window, NNS had the lower error in 4 of
  the 5 test windows (Retail sales, Lynx, SPY to Oct 2015, SPY to
  Oct 2016) and prophet in 1 (SPY to Oct 2017). On the retail sales the
  two tuned errors were within 0.7% of each other.
- Without tuning, the archived page’s NNS settings had the lower error
  than prophet’s defaults in all 5 windows. prophet’s defaults missed
  the retail sales by an RMSE of 49,029 million dollars, more than the
  naive forecast did, against 10,886 once tuned.
- On the lynx counts, prophet’s best validation RMSE was 1,331 without
  an extra cycle and 1,565 with one of the 9- or 10-year cycles
  `NNS.seas` found, so the tuned prophet forecast has no cycle. NNS
  forecast the cycle and had the lower error with and without tuning.
- SPY rose 23% over the year to October 2017, against 6% over the year
  to October 2015 and 4% over the year to October 2016. prophet’s
  forecasts continue a fitted trend and yearly terms rather than start
  from the last price, and its tuned forecast had the lowest error of
  all in that year. Repeating the last training price beat both tuned
  forecasts in the year to October 2016.
- Five windows are few, and one validation window per series is a noisy
  guide to settings: the retail validation window, February 2008 to
  March 2012, spans the recession, and tuning raised the NNS retail
  error from 7,648 with the archived settings to 10,814. No ranking here
  should be read as settled.

## Reproduce

Build this page from the repository root. It takes about two minutes and
needs the `prophet` package.

``` sh
Rscript examples/build-examples.R prophet_NNS_comparison.Rmd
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
#> [1] prophet_1.1.7 rlang_1.3.0   Rcpp_1.1.2    NNS_14.3.1   
#> 
#> loaded via a namespace (and not attached):
#>  [1] utf8_1.2.4         generics_0.1.3     tidyr_1.3.1        digest_0.6.34     
#>  [5] magrittr_2.0.3     evaluate_1.0.5     grid_4.3.3         timechange_0.3.0  
#>  [9] fastmap_1.1.1      jsonlite_2.0.0     pkgbuild_1.4.8     gridExtra_2.3     
#> [13] purrr_1.0.2        fansi_1.0.5        QuickJSR_1.1.3     scales_1.3.0      
#> [17] codetools_0.2-19   cli_3.6.6          munsell_0.5.0      withr_3.0.3       
#> [21] yaml_2.3.8         StanHeaders_2.32.5 tools_4.3.3        rstan_2.32.5      
#> [25] inline_0.3.19      parallel_4.3.3     dplyr_1.1.4        colorspace_2.1-0  
#> [29] ggplot2_3.4.4      curl_5.2.0         vctrs_0.6.5        R6_2.6.1          
#> [33] matrixStats_1.5.0  stats4_4.3.3       lifecycle_1.0.4    lubridate_1.9.3   
#> [37] V8_4.4.1           pkgconfig_2.0.3    RcppParallel_6.2.1 pillar_1.9.0      
#> [41] gtable_0.3.4       loo_2.6.0          glue_1.7.0         highr_0.10        
#> [45] xfun_0.41          tibble_3.2.1       tidyselect_1.2.0   knitr_1.45        
#> [49] htmltools_0.5.7    rmarkdown_2.25     compiler_4.3.3
```

## References

Campbell, M. J., and Walker, A. M. (1977). A survey of statistical work
on the Mackenzie River series of annual Canadian lynx trappings for the
years 1821–1934 and a new analysis. *Journal of the Royal Statistical
Society, Series A*, 140(4), 411–431. <https://doi.org/10.2307/2345277>

Taylor, S. J., and Letham, B. (2018). Forecasting at scale. *The
American Statistician*, 72(1), 37–45.
<https://doi.org/10.1080/00031305.2017.1380080>
