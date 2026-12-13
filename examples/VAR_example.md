NNS.VAR and a linear VAR: funds rate, output and inflation
================

- [The data](#the-data)
- [The forecasts](#the-forecasts)
- [Choosing NNS.VAR’s lag](#choosing-nnsvars-lag)
- [Testing on later origins](#testing-on-later-origins)
- [The archived window](#the-archived-window)
- [Where NNS.VAR’s funds-rate forecasts go
  wrong](#where-nnsvars-funds-rate-forecasts-go-wrong)
- [What the comparison shows](#what-the-comparison-shows)
- [Reproduce](#reproduce)
- [References](#references)

Does `NNS.VAR` forecast a small macroeconomic system better than a
linear vector autoregression? This page asks that of the three-variable
system in Lutz Kilian’s VAR illustration: real GNP growth, the federal
funds rate and inflation, quarterly, from 1954 to 2007.

It replaces an archived page that compared the two on one 12-quarter
window, 2005 to 2007. This version:

- reads the three series from a dated FRED snapshot kept beside this
  page. The archived page read three undated text files;
- calls `NNS.VAR`, which now runs the univariate `NNS.ARMA` forecasts,
  the lagged regressors, the screening and the `NNS.stack` fit that the
  archived page assembled by hand. Several arguments those calls used no
  longer exist;
- chooses `NNS.VAR`’s lag on earlier forecast origins, then scores every
  method on later origins that played no part in the choice;
- scores 37 forecast origins instead of one;
- adds a no-change forecast as the benchmark every method should beat.

The archived page’s random forest is left out: its inputs for the
forecast quarters were `NNS.ARMA`’s univariate forecasts, so its score
was not its own.

## The data

The funds rate is averaged over each quarter. Output growth and
inflation are quarterly log changes in real GNP and the GNP deflator, in
percent. The span matches the archived page: the fourth quarter of 1954
to the fourth quarter of 2007. The values differ slightly from Kilian’s
files, because FRED’s current vintage includes later revisions. The
snapshot and the script that builds it are in
[examples/data](https://github.com/OVVO-Financial/NNS/tree/NNS-Beta-Version/examples/data).

``` r
raw <- read.csv("data/fred_var_quarterly.csv")
raw$quarter <- as.Date(raw$quarter)
cat(readLines("data/fred_var_quarterly_provenance.txt"), sep = "\n")
#> Source: FRED, Federal Reserve Bank of St. Louis, https://fred.stlouisfed.org/
#> Downloaded: 2026-12-13
#> Quarters: 1954-07-01 to 2026-07-01

y <- data.frame(quarter = raw$quarter[-1],
                gnp_growth = 100 * diff(log(raw$GNPC96)),
                funds_rate = raw$FEDFUNDS[-1],
                inflation = 100 * diff(log(raw$GNPDEF)))
y <- y[y$quarter <= as.Date("2007-10-01"), ]
series <- c("gnp_growth", "funds_rate", "inflation")
nrow(y)
#> [1] 213
head(y, 3)
#>      quarter gnp_growth funds_rate inflation
#> 1 1954-10-01   1.999945  0.9866667 0.2728515
#> 2 1955-01-01   2.812135  1.3433333 0.4702088
#> 3 1955-04-01   1.593537  1.5000000 0.4169263
```

Output growth in the fourth quarter of 1954, for example, is 2.000
percent here and 1.994 percent on the archived page.

## The forecasts

From each forecast origin, every method forecasts the next 12 quarters
using only the quarters up to the origin:

- **No change** repeats the last observed value.
- **ARIMA** fits each series alone with `forecast::auto.arima`, which
  chooses its orders by AICc.
- **VAR** fits a linear VAR with a constant, its lag order chosen by AIC
  from 1 to 8 (`vars::VAR`).
- **NNS.VAR** gives its ensemble forecast, the average of its univariate
  and multivariate stages, with lag `tau`.

``` r
h <- 12
at <- function(date) which(y$quarter == as.Date(date))
quarter_label <- function(d) paste0(format(d, "%Y"), " Q", as.POSIXlt(d)$mon %/% 3 + 1)

forecast_at <- function(origin, taus) {
  train <- y[seq_len(origin), series]
  out <- list("No change" = matrix(unlist(train[origin, ]), h, 3, byrow = TRUE))
  var_fit <- VAR(train, lag.max = 8, ic = "AIC", type = "const")
  out[["VAR"]] <- sapply(predict(var_fit, n.ahead = h)$fcst, function(f) f[, "fcst"])
  out[["ARIMA"]] <- sapply(series, function(s)
    as.numeric(forecast(auto.arima(train[[s]]), h = h)$mean))
  for (tau in taus) {
    nns <- NNS.VAR(train, h = h, tau = tau, status = FALSE, ncores = 1)
    out[[paste("NNS.VAR", tau)]] <- as.matrix(nns$ensemble)
    out[[paste("Univariate stage", tau)]] <- as.matrix(nns$univariate)
    out[[paste("Multivariate stage", tau)]] <- as.matrix(nns$multivariate)
  }
  lapply(out, function(f) {
    f <- as.matrix(f)
    dimnames(f) <- list(NULL, series)
    f
  })
}

# Forecast errors: origin x method x horizon x series
errors_over <- function(origins, taus) {
  runs <- lapply(origins, function(o) {
    actual <- as.matrix(y[o + seq_len(h), series])
    lapply(forecast_at(o, taus), `-`, actual)
  })
  methods <- names(runs[[1]])
  e <- array(NA_real_, c(length(origins), length(methods), h, length(series)),
             dimnames = list(quarter_label(y$quarter[origins]), methods,
                             seq_len(h), series))
  for (i in seq_along(runs)) for (m in methods) e[i, m, , ] <- runs[[i]][[m]]
  e
}
rmse <- function(e) apply(e, c(2, 4), function(x) sqrt(mean(x^2)))
```

## Choosing NNS.VAR’s lag

`tau` is the number of past quarters `NNS.VAR` may use. We try 1, 2, 4
and 8 quarters on the validation origins: every quarter from the fourth
quarter of 1983 to the fourth quarter of 1992. Their forecasts end in
1995, before the first quarter that is scored in the test. The VAR and
ARIMA orders need no such step, since each fit chooses them from its own
sample.

To combine three series measured on different scales, each method’s
root-mean-square error is divided by that of the no-change forecast.
Below 1 beats no change.

``` r
taus <- c(1, 2, 4, 8)
validation_origins <- at("1983-10-01"):at("1992-10-01")
e_validation <- errors_over(validation_origins, taus)
r_validation <- rmse(e_validation)
relative <- sweep(r_validation, 2, r_validation["No change", ], "/")
shown <- c("VAR", "ARIMA", paste("NNS.VAR", taus))
round(cbind(relative[shown, ], mean = rowMeans(relative[shown, ])), 2)
#>           gnp_growth funds_rate inflation mean
#> VAR             0.82       0.81      1.03 0.89
#> ARIMA           0.69       1.00      0.97 0.89
#> NNS.VAR 1       1.17       2.30      2.54 2.00
#> NNS.VAR 2       1.16       2.24      2.90 2.10
#> NNS.VAR 4       1.15       2.05      2.39 1.87
#> NNS.VAR 8       1.05       1.84      2.34 1.74
nns_tau <- taus[which.min(rowMeans(relative[paste("NNS.VAR", taus), ]))]
nns_tau
#> [1] 8
```

`NNS.VAR` does best with `tau = 8`. Even so, its errors average 1.74
times those of the no-change forecast on these origins, against 0.89 for
the VAR and 0.89 for ARIMA. A later section shows where its largest
errors come from.

## Testing on later origins

The test origins are every quarter from the fourth quarter of 1995 to
the fourth quarter of 2004, 37 in all. Their forecasts cover 1996 to
2007. The last of them is the archived page’s window. `NNS.VAR` uses
`tau = 8`, and its two stages are scored too.

``` r
test_origins <- at("1995-10-01"):at("2004-10-01")
e_test <- errors_over(test_origins, nns_tau)
r_test <- rmse(e_test)
stages <- paste(c("NNS.VAR", "Univariate stage", "Multivariate stage"), nns_tau)
round(r_test[c("No change", "ARIMA", "VAR", stages), ], 3)
#>                      gnp_growth funds_rate inflation
#> No change                 0.777      2.108     0.220
#> ARIMA                     0.557      2.099     0.210
#> VAR                       0.590      1.674     0.210
#> NNS.VAR 8                 0.637      2.600     0.239
#> Univariate stage 8        0.666      2.773     0.277
#> Multivariate stage 8      0.709      2.491     0.232
```

Each entry is a root-mean-square error in percentage points, over all 37
origins and all 12 horizons. The lowest error for output growth comes
from ARIMA, for the funds rate from the VAR, and for inflation from
ARIMA and the VAR, which tie. `NNS.VAR` beats the no-change forecast
only for output growth, and the VAR beats `NNS.VAR` for all three. Of
`NNS.VAR`’s two stages, the multivariate one has the lower error for the
funds rate and inflation.

<div class="figure" style="text-align: center">

<img src="VAR_example_files/figure-gfm/horizon-figure-1.png" alt="Root-mean-square error by forecast horizon over the test origins."  />
<p class="caption">
Root-mean-square error by forecast horizon over the test origins.
</p>

</div>

## The archived window

The archived page forecast 2005 to 2007 from the end of 2004 and found
`NNS.VAR` ahead of the VAR. Here is that one origin again.

``` r
window_forecasts <- forecast_at(at("2004-10-01"), nns_tau)
window_actual <- as.matrix(y[at("2004-10-01") + seq_len(h), series])
round(t(sapply(window_forecasts[methods4], function(f)
  sqrt(colMeans((f - window_actual)^2)))), 3)
#>           gnp_growth funds_rate inflation
#> No change      0.425      2.622     0.191
#> ARIMA          0.441      2.631     0.181
#> VAR            0.427      0.821     0.365
#> NNS.VAR 8      0.470      3.605     0.240
```

<div class="figure" style="text-align: center">

<img src="VAR_example_files/figure-gfm/window-figure-1.png" alt="Forecasts from the fourth quarter of 2004, the archived page's window. Black: the data."  />
<p class="caption">
Forecasts from the fourth quarter of 2004, the archived page’s window.
Black: the data.
</p>

</div>

On this window the VAR’s funds-rate error is 0.82 percentage points,
against 3.60 for `NNS.VAR`. The Fed raised the funds rate from about 2
to 5.25 percent over 2005 and 2006, and the VAR follows part of that
rise. The archived page fixed the VAR at 4 lags; AIC chooses 6 here.
With that, a newer data vintage and the current NNS, the archived
ranking reverses. A single window of 12 quarters is too short to rank
methods in either direction. The test origins above give the steadier
comparison.

## Where NNS.VAR’s funds-rate forecasts go wrong

`NNS.VAR`’s univariate stage forecasts each series with `NNS.ARMA`,
which projects a series forward by repeating patterns at the seasonal
periods it detects. On a persistent series with one large episode, a
long period can carry that episode forward. The funds rate’s quarterly
average peaked at 17.8 percent in 1981 Q2.

The validation origin of the first quarter of 1986 shows this. We repeat
`NNS.VAR`’s univariate stage step by step: `NNS.seas` proposes periods,
and `NNS.ARMA.optim` chooses among them with `NNS.VAR`’s own objective
function. The result is identical to `NNS.VAR`’s univariate forecast.

``` r
origin_1986 <- at("1986-01-01")
funds <- y$funds_rate[seq_len(origin_1986)]
fit_1986 <- NNS.VAR(y[seq_len(origin_1986), series], h = h, tau = nns_tau,
                    status = FALSE, ncores = 1)
periods <- NNS.seas(funds, modulo = nns_tau, mod.only = FALSE, plot = FALSE)$periods
stage_one <- NNS.ARMA.optim(funds, seasonal.factor = periods, h = h,
                            obj.fn = eval(formals(NNS.VAR)$obj.fn), objective = "min",
                            negative.values = FALSE, print.trace = FALSE, ncores = 1)
stage_one$periods
#> [1] 32
all.equal(as.numeric(stage_one$results), as.numeric(fit_1986$univariate$funds_rate))
#> [1] TRUE
```

<div class="figure" style="text-align: center">

<img src="VAR_example_files/figure-gfm/stage-one-figure-1.png" alt="The funds rate (black) and NNS.VAR's forecasts from the first quarter of 1986 (blue). Gray: the same quarters one detected period earlier, moved forward by that period."  />
<p class="caption">
The funds rate (black) and NNS.VAR’s forecasts from the first quarter of
1986 (blue). Gray: the same quarters one detected period earlier, moved
forward by that period.
</p>

</div>

`NNS.ARMA.optim` chose a period of 32 quarters. The univariate stage
therefore forecasts 1986 to 1989 from the path the funds rate took 32
quarters earlier, which runs through the 1980 and 1981 peak. It reaches
22.9 percent; the funds rate stayed between 6.2 and 9.4 percent. The
multivariate stage, which regresses each series on lagged values of all
three, does not undo this: its regressors for the forecast quarters
include the univariate stage’s forecasts.

## What the comparison shows

- On origins that played no part in choosing the settings, the VAR or
  ARIMA has the lowest error for each series, and the VAR is clearly
  best for the funds rate. `NNS.VAR` beats the no-change forecast only
  for output growth.
- `NNS.VAR`’s univariate stage can carry a past episode forward at a
  long seasonal period. For the funds rate, whose history holds one
  large episode, that produced its largest errors.
- The archived page ranked `NNS.VAR` ahead of the VAR on one 12-quarter
  window. Over 37 test origins the VAR is ahead on all three series.

## Reproduce

Build this page from the repository root. It takes about five minutes.

``` sh
Rscript examples/build-examples.R VAR_example.Rmd
```

To replace the data snapshot with current FRED data, run
`Rscript examples/data/fetch_fred_var_quarterly.R` and rebuild. The text
describes this snapshot; revised data will change the numbers.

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
#> [1] forecast_8.21.1   vars_1.6-1        lmtest_0.9-40     urca_1.3-3       
#> [5] strucchange_1.5-3 sandwich_3.1-0    zoo_1.8-12        MASS_7.3-60.0.1  
#> [9] NNS_14.3.1       
#> 
#> loaded via a namespace (and not attached):
#>  [1] utf8_1.2.4         generics_0.1.3     lattice_0.22-5     digest_0.6.34     
#>  [5] magrittr_2.0.3     evaluate_1.0.5     grid_4.3.3         fastmap_1.1.1     
#>  [9] nnet_7.3-19        fansi_1.0.5        scales_1.3.0       cli_3.6.6         
#> [13] rlang_1.3.0        munsell_0.5.0      yaml_2.3.8         tools_4.3.3       
#> [17] parallel_4.3.3     dplyr_1.1.4        colorspace_2.1-0   ggplot2_3.4.4     
#> [21] curl_5.2.0         vctrs_0.6.5        R6_2.6.1           lifecycle_1.0.4   
#> [25] tseries_0.10-55    pkgconfig_2.0.3    RcppParallel_6.2.1 pillar_1.9.0      
#> [29] gtable_0.3.4       glue_1.7.0         quantmod_0.4.26    Rcpp_1.1.2        
#> [33] highr_0.10         xfun_0.41          tibble_3.2.1       tidyselect_1.2.0  
#> [37] knitr_1.45         htmltools_0.5.7    nlme_3.1-164       rmarkdown_2.25    
#> [41] xts_0.13.2         timeDate_4032.109  fracdiff_1.5-3     compiler_4.3.3    
#> [45] quadprog_1.5-8     TTR_0.24.4
```

## References

Kilian, L. Teaching materials, the source of the archived page’s data
files. <https://sites.google.com/site/lkilian2019/>

Viole, F. (2019). Multivariate time-series forecasting: nonparametric
vector autoregression using NNS. <https://doi.org/10.2139/ssrn.3489550>

Viole, F. and Nawrocki, D. *Nonlinear Nonparametric Statistics: Using
Partial Moments*, second edition, chapter 26.
<https://ovvo-financial.github.io/NNS/book/>
