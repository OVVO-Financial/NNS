Federal Reserve causal identification with NNS.VAR and dummy noise
regressors
================

- [What changed from the 2022
  version](#what-changed-from-the-2022-version)
- [The data](#the-data)
- [Step 1: align the frequencies with
  NNS.VAR](#step-1-align-the-frequencies-with-nnsvar)
- [Step 2: directional indices with
  NNS.caus](#step-2-directional-indices-with-nnscaus)
- [Step 3: dummy noise regressors](#step-3-dummy-noise-regressors)
- [Step 4: which targets does each Fed variable
  identify?](#step-4-which-targets-does-each-fed-variable-identify)
- [Step 5: could chance produce as
  many?](#step-5-could-chance-produce-as-many)
- [Step 6: other lags](#step-6-other-lags)
- [Step 7: dummy regressors inside
  NNS.VAR](#step-7-dummy-regressors-inside-nnsvar)
- [What the identification shows](#what-the-identification-shows)
- [Reproduce](#reproduce)
- [References](#references)

Does the Federal Reserve’s balance sheet lead the economy or follow it?
And how would we know whether the answer came from chance?

This page asks those questions of 30 monthly series from FRED. It
replaces a 2022 example that called `NNS.nowcast`, a wrapper that NNS no
longer provides. `NNS.VAR` now aligns the mixed frequencies directly,
and `NNS.caus` measures each direction. Each Fed variable is then
compared with dummy regressors that make the same monthly moves in
random order. A Fed variable is identified as leading a target only when
it does better than those dummies.

## What changed from the 2022 version

- `NNS.nowcast` downloaded a fixed list of FRED series and passed it to
  `NNS.VAR`. The data are now a dated FRED snapshot kept beside this
  page, and `NNS.VAR(h = 0)` completes the monthly panel directly.
- `NNS.caus` returns an index between 0 and 1 for each direction. The
  two directions sum to 1, and 0.5 means neither is stronger. Entry
  `[i, j]` of the matrix is C(column i → column j); the 2022 page,
  written for an earlier version, read the columns as causes.
- The lag is stated: τ = 12 months, with 3, 6 and 24 months as checks.
- Pure noise is too easy a benchmark for persistent macroeconomic
  series. The dummies here share each Fed variable’s monthly moves.
- The effective federal funds rate joins total assets as a second Fed
  variable.

## The data

The panel uses the New York Fed nowcast variable list from the 2022
page, with the 10-year Treasury yield, the 10-year minus 2-year spread,
initial claims and the Fed’s total assets (`WALCL`). This version adds
the effective federal funds rate (`FEDFUNDS`). Monthly series enter as
published. Daily and weekly series are averaged over each month.
Quarterly GDP and unit labor costs sit in the last month of their
quarter, so two months in three are blank. The snapshot and the script
that builds it are in
[examples/data](https://github.com/OVVO-Financial/NNS/tree/NNS-Beta-Version/examples/data).

``` r
panel <- read.csv("data/fred_macro_monthly.csv")
panel$date <- as.Date(panel$date)
series <- read.csv("data/fred_macro_monthly_series.csv")
cat(readLines("data/fred_macro_monthly_provenance.txt"), sep = "\n")
#> Source: FRED, Federal Reserve Bank of St. Louis, https://fred.stlouisfed.org/
#> Downloaded: 2026-12-13
#> Months: 2007-01-01 to 2026-11-01
```

| Series             | Description                                                                        | First month | Last month |
|:-------------------|:-----------------------------------------------------------------------------------|:------------|:-----------|
| WALCL              | Federal Reserve total assets (millions of dollars, weekly)                         | 2007-01-01  | 2026-11-01 |
| FEDFUNDS           | Effective federal funds rate (percent, monthly)                                    | 2007-01-01  | 2026-11-01 |
| PAYEMS             | Nonfarm payroll employment (thousands, monthly)                                    | 2007-01-01  | 2026-11-01 |
| UNRATE             | Unemployment rate (percent, monthly)                                               | 2007-01-01  | 2026-11-01 |
| JTSJOL             | Job openings (thousands, monthly)                                                  | 2007-01-01  | 2026-10-01 |
| ICSA               | Initial unemployment claims (weekly)                                               | 2007-01-01  | 2026-11-01 |
| CPIAUCSL           | Consumer price index (monthly)                                                     | 2007-01-01  | 2026-11-01 |
| CPILFESL           | Consumer price index excluding food and energy (monthly)                           | 2007-01-01  | 2026-11-01 |
| PCEPI              | PCE price index (monthly)                                                          | 2007-01-01  | 2026-10-01 |
| PCEPILFE           | PCE price index excluding food and energy (monthly)                                | 2007-01-01  | 2026-10-01 |
| IR                 | Import price index (monthly)                                                       | 2007-01-01  | 2026-10-01 |
| IQ                 | Export price index (monthly)                                                       | 2007-01-01  | 2026-10-01 |
| GDPC1              | Real gross domestic product (billions of chained dollars, quarterly)               | 2007-03-01  | 2026-09-01 |
| PCEC96             | Real personal consumption expenditures (monthly)                                   | 2007-01-01  | 2026-10-01 |
| DSPIC96            | Real disposable personal income (monthly)                                          | 2007-01-01  | 2026-10-01 |
| RSAFS              | Retail and food services sales (monthly)                                           | 2007-01-01  | 2026-10-01 |
| INDPRO             | Industrial production index (monthly)                                              | 2007-01-01  | 2026-10-01 |
| TCU                | Capacity utilization (percent, monthly)                                            | 2007-01-01  | 2026-10-01 |
| DGORDER            | Durable goods orders (monthly)                                                     | 2007-01-01  | 2026-10-01 |
| BUSINV             | Total business inventories (monthly)                                               | 2007-01-01  | 2026-09-01 |
| ULCNFB             | Nonfarm business unit labor costs (quarterly)                                      | 2007-03-01  | 2026-09-01 |
| HOUST              | Housing starts (thousands, monthly)                                                | 2007-01-01  | 2026-10-01 |
| PERMIT             | Building permits (thousands, monthly)                                              | 2007-01-01  | 2026-10-01 |
| TTLCONS            | Total construction spending (monthly)                                              | 2007-01-01  | 2026-10-01 |
| BOPTEXP            | Exports of goods and services (monthly)                                            | 2007-01-01  | 2026-10-01 |
| BOPTIMP            | Imports of goods and services (monthly)                                            | 2007-01-01  | 2026-10-01 |
| GACDISA066MSFRBNY  | Empire State Manufacturing Survey, general business conditions (monthly)           | 2007-01-01  | 2026-11-01 |
| GACDFSA066MSFRBPHI | Philadelphia Fed Manufacturing Business Outlook Survey, general activity (monthly) | 2007-01-01  | 2026-11-01 |
| DGS10              | 10-year Treasury yield (percent, daily)                                            | 2007-01-01  | 2026-11-01 |
| T10Y2Y             | 10-year minus 2-year Treasury yield spread (percentage points, daily)              | 2007-01-01  | 2026-11-01 |

Each series stops at its latest release. That leaves a ragged end:

``` r
shown <- c("date", "WALCL", "PAYEMS", "INDPRO", "BUSINV", "GDPC1")
tail(panel[, shown], 6)
#>           date   WALCL PAYEMS   INDPRO  BUSINV    GDPC1
#> 234 2026-06-01 6727240 158892 101.9827 2824258 24408.01
#> 235 2026-07-01 6737754 158882 102.2082 2847600       NA
#> 236 2026-08-01 6746283 159068 102.0644 2858902       NA
#> 237 2026-09-01 6743021 159071 102.6785 2873438 24665.20
#> 238 2026-10-01 6750610 159215 102.2421      NA       NA
#> 239 2026-11-01 6745127 159209       NA      NA       NA
```

## Step 1: align the frequencies with NNS.VAR

With `h = 0`, `NNS.VAR` returns only its first stage: each series
completed from its own observations. This is the step
`NNS.nowcast(h = 0)` used to run.

``` r
completed_all <- NNS.VAR(panel[, -1], h = 0, status = FALSE, ncores = 1)
tail(cbind(date = panel$date, completed_all)[, shown], 6)
#>           date   WALCL PAYEMS   INDPRO  BUSINV    GDPC1
#> 234 2026-06-01 6727240 158892 101.9827 2824258 24408.01
#> 235 2026-07-01 6737754 158882 102.2082 2847600 24665.20
#> 236 2026-08-01 6746283 159068 102.0644 2858902 24665.20
#> 237 2026-09-01 6743021 159071 102.6785 2873438 24665.20
#> 238 2026-10-01 6750610 159215 102.2421 2882976 24721.92
#> 239 2026-11-01 6745127 159209 102.2853 2892513 24778.64
```

The months after each latest release are now estimates. When a series’
latest values are missing, `NNS.VAR` estimates all of its gaps with a
fit on the time index. That is why July and August 2026 repeat the
third-quarter GDP figure.

For the causal comparison we keep only the months between the latest
first release and the earliest last release, so no series is
extrapolated. Inside that window the quarterly series are interpolated
linearly between quarter ends.

``` r
# vapply() drops the Date class; R before 4.3 needs the origin to restore it.
first_obs <- as.Date(vapply(panel[, -1], function(v) min(panel$date[!is.na(v)]), numeric(1)),
                     origin = "1970-01-01")
last_obs <- as.Date(vapply(panel[, -1], function(v) max(panel$date[!is.na(v)]), numeric(1)),
                    origin = "1970-01-01")
window <- panel$date >= max(first_obs) & panel$date <= min(last_obs)
dates <- panel$date[window]
range(dates)
#> [1] "2007-03-01" "2026-09-01"

completed <- NNS.VAR(panel[window, -1], h = 0, status = FALSE, ncores = 1)
data.frame(date = dates, published = panel$GDPC1[window],
           completed = completed$GDPC1)[dates >= as.Date("2026-01-01"), ]
#>           date published completed
#> 227 2026-01-01        NA  24175.11
#> 228 2026-02-01        NA  24224.75
#> 229 2026-03-01  24274.38  24274.38
#> 230 2026-04-01        NA  24318.93
#> 231 2026-05-01        NA  24363.47
#> 232 2026-06-01  24408.01  24408.01
#> 233 2026-07-01        NA  24493.74
#> 234 2026-08-01        NA  24579.47
#> 235 2026-09-01  24665.20  24665.20
```

That leaves 235 months, from March 2007 to September 2026.

## Step 2: directional indices with NNS.caus

`NNS.caus` compares two lagged relationships. With τ = 12 it asks how
much the balance sheet a year ago tells us about payrolls this month,
and how much payrolls a year ago tell us about the balance sheet this
month.

``` r
tau <- 12
NNS.caus(completed$WALCL, completed$PAYEMS, tau = tau)
#> C(x--->y) C(y--->x) 
#> 0.6310581 0.3689419
```

The first number is C(`WALCL` → `PAYEMS`). For a whole panel, `NNS.caus`
returns the matrix of every pair: row i, column j holds C(column i →
column j).

``` r
causes <- NNS.caus(as.matrix(completed), tau = tau)
causes[c("WALCL", "PAYEMS"), c("WALCL", "PAYEMS")]
#>            WALCL    PAYEMS
#> WALCL  0.0000000 0.6310581
#> PAYEMS 0.3689419 0.0000000
```

We read the two Fed rows. Values above 0.5 mean the Fed variable leads
the target. Values below 0.5 mean the target leads the Fed variable.

``` r
fed <- c("WALCL", "FEDFUNDS")
targets <- setdiff(colnames(completed), fed)
fed_index <- data.frame(WALCL = causes["WALCL", targets],
                        FEDFUNDS = causes["FEDFUNDS", targets])
round(fed_index, 3)
#>                    WALCL FEDFUNDS
#> PAYEMS             0.631    0.349
#> UNRATE             0.707    0.310
#> JTSJOL             0.576    0.311
#> ICSA               0.633    0.309
#> CPIAUCSL           0.465    0.238
#> CPILFESL           0.448    0.225
#> PCEPI              0.449    0.236
#> PCEPILFE           0.449    0.224
#> IR                 0.807    0.741
#> IQ                 0.664    0.381
#> GDPC1              0.504    0.281
#> PCEC96             0.498    0.259
#> DSPIC96            0.474    0.359
#> RSAFS              0.487    0.274
#> INDPRO             0.699    0.398
#> TCU                0.593    0.552
#> DGORDER            0.635    0.353
#> BUSINV             0.516    0.311
#> ULCNFB             0.503    0.321
#> HOUST              0.609    0.376
#> PERMIT             0.577    0.401
#> TTLCONS            0.558    0.338
#> BOPTEXP            0.614    0.338
#> BOPTIMP            0.600    0.365
#> GACDISA066MSFRBNY  0.819    0.704
#> GACDFSA066MSFRBPHI 0.755    0.716
#> DGS10              0.677    0.627
#> T10Y2Y             0.739    0.456
```

21 of the 28 balance-sheet entries lie above 0.5, and 23 of the
funds-rate entries lie below it. How far from 0.5 must an index be
before we take it seriously? The `NNS.caus` documentation warns that the
index spreads more widely for persistent series. Distance from 0.5 alone
cannot tell us. We need a reference.

## Step 3: dummy noise regressors

A dummy regressor causes nothing in the economy by construction. If
dummies regularly reach the index the balance sheet reaches, that index
is no evidence.

The 2022 page used pure noise: independent N(0, 1) draws, and a second
set of N(10, 20) draws. `NNS.caus` works on ranks, so shifting and
rescaling the noise gives exactly the same index.

``` r
set.seed(20261213)
z <- rnorm(nrow(completed))
c(noise = NNS.caus(z, completed$PAYEMS, tau = tau)[[1]],
  shifted_and_rescaled = NNS.caus(10 + 20 * z, completed$PAYEMS, tau = tau)[[1]])
#>                noise shifted_and_rescaled 
#>            0.4090155            0.4090155
```

Pure noise has another weakness. Every series in the panel is
persistent: this month’s value is close to last month’s. A fair dummy
should be too. We build each dummy from the Fed variable’s own
month-to-month changes, taken in random order: log changes for total
assets and changes in percentage points for the funds rate. Each
scrambled twin starts and ends where the real series does and makes the
same moves. Only the timing differs. (`NNS.caus(p.value = TRUE)` offers
a related built-in null that shifts one series against the other in
time; the twins keep each target fixed and scramble only the Fed
variable.)

``` r
n <- nrow(completed)
draws <- 1000
scramble <- function(x, log_scale) {
  if (log_scale) exp(cumsum(c(log(x[1]), sample(diff(log(x))))))
  else cumsum(c(x[1], sample(diff(x))))
}
set.seed(20261213)
dummies <- list(
  noise = replicate(draws, rnorm(n), simplify = FALSE),
  WALCL = replicate(draws, scramble(completed$WALCL, log_scale = TRUE), simplify = FALSE),
  FEDFUNDS = replicate(draws, scramble(completed$FEDFUNDS, log_scale = FALSE), simplify = FALSE)
)
```

<div class="figure" style="text-align: center">

<img src="Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS_files/figure-gfm/twins-figure-1.png" alt="Each Fed variable (blue) and three of its scrambled twins (gray)."  />
<p class="caption">
Each Fed variable (blue) and three of its scrambled twins (gray).
</p>

</div>

For every dummy we compute its index onto each of the 28 targets,
exactly as for the Fed variables.

``` r
index_onto_targets <- function(cause, lag)
  vapply(targets, function(j) NNS.caus(cause, completed[[j]], tau = lag)[[1]], numeric(1))
null_indices <- function(series_list, lag)
  do.call(rbind, par_lapply(series_list, index_onto_targets, lag = lag))

nulls <- lapply(dummies, null_indices, lag = tau)
sapply(nulls, dim)
#>      noise WALCL FEDFUNDS
#> [1,]  1000  1000     1000
#> [2,]    28    28       28
```

## Step 4: which targets does each Fed variable identify?

A Fed variable is identified as **leading** a target when its index
exceeds the 95th percentile of the indices its scrambled twins reach
onto that target. It is identified as **following** the target when its
index falls below their 5th percentile. The twins serve as dummy causes
in the first comparison and as dummy effects in the second.

``` r
identify <- function(index, null) {
  lower <- apply(null, 2, quantile, 0.05)
  upper <- apply(null, 2, quantile, 0.95)
  data.frame(index = index, lower = lower, upper = upper,
             verdict = ifelse(index > upper, "leads",
                              ifelse(index < lower, "follows", "")))
}
id_walcl <- identify(fed_index$WALCL, nulls$WALCL)
id_ff <- identify(fed_index$FEDFUNDS, nulls$FEDFUNDS)
```

<div class="figure" style="text-align: center">

<img src="Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS_files/figure-gfm/identification-figure-1.png" alt="Directional index of each Fed variable onto each target at a 12-month lag (dots), against the 5th to 95th percentile range of its scrambled twins (gray bars). Filled dots fall outside the range."  />
<p class="caption">
Directional index of each Fed variable onto each target at a 12-month
lag (dots), against the 5th to 95th percentile range of its scrambled
twins (gray bars). Filled dots fall outside the range.
</p>

</div>

| Target                      | Total assets |   Twins’ range | Verdict | Funds rate |   Twins’ range | Verdict |
|:----------------------------|-------------:|---------------:|:--------|-----------:|---------------:|:--------|
| Payrolls                    |        0.631 | 0.508 to 0.576 | leads   |      0.349 | 0.295 to 0.622 |         |
| Unemployment rate           |        0.707 | 0.555 to 0.645 | leads   |      0.310 | 0.340 to 0.752 | follows |
| Job openings                |        0.576 | 0.506 to 0.562 | leads   |      0.311 | 0.313 to 0.645 | follows |
| Initial claims              |        0.633 | 0.488 to 0.597 | leads   |      0.309 | 0.309 to 0.688 | follows |
| CPI                         |        0.465 | 0.473 to 0.506 | follows |      0.238 | 0.225 to 0.492 |         |
| Core CPI                    |        0.448 | 0.473 to 0.506 | follows |      0.225 | 0.214 to 0.476 |         |
| PCE prices                  |        0.449 | 0.477 to 0.510 | follows |      0.236 | 0.224 to 0.491 |         |
| Core PCE prices             |        0.449 | 0.474 to 0.506 | follows |      0.224 | 0.215 to 0.476 |         |
| Import prices               |        0.807 | 0.743 to 0.830 |         |      0.741 | 0.435 to 0.827 |         |
| Export prices               |        0.664 | 0.504 to 0.602 | leads   |      0.381 | 0.358 to 0.703 |         |
| Real GDP                    |        0.504 | 0.487 to 0.528 |         |      0.281 | 0.239 to 0.508 |         |
| Real consumption            |        0.498 | 0.483 to 0.523 |         |      0.259 | 0.239 to 0.509 |         |
| Real disposable income      |        0.474 | 0.484 to 0.523 | follows |      0.359 | 0.259 to 0.519 |         |
| Retail sales                |        0.487 | 0.482 to 0.524 |         |      0.274 | 0.244 to 0.508 |         |
| Industrial production       |        0.699 | 0.634 to 0.731 |         |      0.398 | 0.394 to 0.749 |         |
| Capacity utilization        |        0.593 | 0.483 to 0.648 |         |      0.552 | 0.370 to 0.743 |         |
| Durable goods orders        |        0.635 | 0.552 to 0.618 | leads   |      0.353 | 0.361 to 0.720 | follows |
| Business inventories        |        0.516 | 0.486 to 0.532 |         |      0.311 | 0.247 to 0.520 |         |
| Unit labor costs            |        0.503 | 0.492 to 0.534 |         |      0.321 | 0.255 to 0.542 |         |
| Housing starts              |        0.609 | 0.574 to 0.625 |         |      0.376 | 0.348 to 0.709 |         |
| Building permits            |        0.577 | 0.574 to 0.620 |         |      0.401 | 0.331 to 0.693 |         |
| Construction spending       |        0.558 | 0.515 to 0.576 |         |      0.338 | 0.269 to 0.608 |         |
| Exports                     |        0.614 | 0.505 to 0.568 | leads   |      0.338 | 0.304 to 0.634 |         |
| Imports                     |        0.600 | 0.490 to 0.559 | leads   |      0.365 | 0.319 to 0.632 |         |
| Empire State survey         |        0.819 | 0.732 to 0.836 |         |      0.704 | 0.499 to 0.812 |         |
| Philadelphia Fed survey     |        0.755 | 0.680 to 0.787 |         |      0.716 | 0.450 to 0.780 |         |
| 10-year yield               |        0.677 | 0.716 to 0.820 | follows |      0.627 | 0.368 to 0.751 |         |
| 10-year minus 2-year spread |        0.739 | 0.585 to 0.660 | leads   |      0.456 | 0.397 to 0.768 |         |

The table rounds to three decimals; the verdicts use unrounded values.
At a 12-month lag the balance sheet leads 9 targets: payrolls,
unemployment rate, job openings, initial claims, export prices, durable
goods orders, exports, imports and 10-year minus 2-year spread. It
follows 6 targets: CPI, core CPI, PCE prices, core PCE prices, real
disposable income and 10-year yield. The funds rate leads no targets and
follows 4 targets: unemployment rate, job openings, initial claims and
durable goods orders.

## Step 5: could chance produce as many?

Each comparison uses a 5% tail, so a dummy clears it for about one
target in twenty: 1.4 of the 28 on average. The targets move together,
though, so a dummy that happens to track the business cycle can clear
many at once. We therefore count how many targets each dummy itself
clears, using the same cut-offs, and ask how often a dummy clears at
least as many as the Fed variable does.

``` r
count_test <- function(index, null, direction) {
  cut <- apply(null, 2, quantile, if (direction == "leads") 0.95 else 0.05)
  beyond <- function(v) if (direction == "leads") v > cut else v < cut
  observed <- sum(beyond(index))
  by_chance <- apply(null, 1, function(v) sum(beyond(v)))
  c(targets = observed, dummy_95th = unname(quantile(by_chance, 0.95, type = 1)),
    p_value = (1 + sum(by_chance >= observed)) / (1 + length(by_chance)))
}
benchmarks <- expand.grid(direction = c("leads", "follows"),
                          variable = fed, dummy = c("pure noise", "scrambled twin"),
                          stringsAsFactors = FALSE)
counts <- t(mapply(function(direction, variable, dummy) {
  null <- if (dummy == "pure noise") nulls$noise else nulls[[variable]]
  count_test(fed_index[[variable]], null, direction)
}, benchmarks$direction, benchmarks$variable, benchmarks$dummy, USE.NAMES = FALSE))
cbind(benchmarks[, c("variable", "direction", "dummy")], round(counts, 3))
#>   variable direction          dummy targets dummy_95th p_value
#> 1    WALCL     leads     pure noise      12          7   0.031
#> 2    WALCL   follows     pure noise       0          6   1.000
#> 3 FEDFUNDS     leads     pure noise       4          7   0.108
#> 4 FEDFUNDS   follows     pure noise      20          6   0.001
#> 5    WALCL     leads scrambled twin       9          5   0.023
#> 6    WALCL   follows scrambled twin       6          8   0.087
#> 7 FEDFUNDS     leads scrambled twin       0          7   1.000
#> 8 FEDFUNDS   follows scrambled twin       4          8   0.098
```

In the leading direction, 95% of the scrambled balance sheets clear 5
targets or fewer. The actual balance sheet leads 9 (p = 0.023). The
funds rate follows 4 targets, a count its own twins reach in 10% of
draws (p = 0.098).

Pure noise is far more generous. It credits the balance sheet with
leading 12 targets and the funds rate with following 20 (p = 0.001).
Most of that comes from persistence, not timing. Take the consumer price
index. Pure noise reaches indices from 0.387 to 0.610 onto it, so the
funds rate’s 0.238 would mark the funds rate as a follower of prices.
Its scrambled twins, which share its moves but not its timing, reach
0.225 to 0.492. A persistent, trending series looks like a follower of a
trending target whatever its timing. Only the comparison with the twins
removes that.

## Step 6: other lags

The 12-month lag is a choice. The same comparison at 3, 6 and 24 months
uses the same twins.

``` r
lag_set <- c(3, 6, 12, 24)
by_lag <- lapply(lag_set, function(lag) {
  if (lag == tau) return(list(index = fed_index, null = nulls[fed]))
  list(index = data.frame(WALCL = index_onto_targets(completed$WALCL, lag),
                          FEDFUNDS = index_onto_targets(completed$FEDFUNDS, lag)),
       null = lapply(dummies[fed], null_indices, lag = lag))
})
names(by_lag) <- lag_set
lags <- do.call(rbind, lapply(lag_set, function(lag) {
  at <- by_lag[[as.character(lag)]]
  do.call(rbind, lapply(fed, function(v) data.frame(
    lag = lag, variable = v, direction = c("leads", "follows"),
    rbind(count_test(at$index[[v]], at$null[[v]], "leads"),
          count_test(at$index[[v]], at$null[[v]], "follows")))))
}))
lags$p_value <- round(lags$p_value, 3)
print(lags[order(lags$variable, lags$direction, lags$lag), ], row.names = FALSE)
#>  lag variable direction targets dummy_95th p_value
#>    3 FEDFUNDS   follows       0          8   1.000
#>    6 FEDFUNDS   follows       2          9   0.206
#>   12 FEDFUNDS   follows       4          8   0.098
#>   24 FEDFUNDS   follows      10          8   0.044
#>    3 FEDFUNDS     leads       0          6   1.000
#>    6 FEDFUNDS     leads       0          6   1.000
#>   12 FEDFUNDS     leads       0          7   1.000
#>   24 FEDFUNDS     leads       0          7   1.000
#>    3    WALCL   follows       9          7   0.034
#>    6    WALCL   follows      10          7   0.031
#>   12    WALCL   follows       6          8   0.087
#>   24    WALCL   follows       5          8   0.091
#>    3    WALCL     leads       8          5   0.029
#>    6    WALCL     leads       8          6   0.029
#>   12    WALCL     leads       9          5   0.023
#>   24    WALCL     leads       8          6   0.040
```

The balance sheet leads 8 or 9 targets at every lag, with p-values from
0.023 to 0.040. It also follows a second group of targets: 9, 10, 6 and
5 at 3, 6, 12 and 24 months, with p-values of 0.034, 0.031, 0.087 and
0.091, so that count clears the twins only at 3 and 6 months. At 12
months the group is CPI, core CPI, PCE prices, core PCE prices, real
disposable income and 10-year yield.

The funds rate leads no target at any lag. The number of targets it
follows grows with the lag: 0, 2, 4 and 10 at 3, 6, 12 and 24 months,
with p-values of 1.000, 0.206, 0.098 and 0.044, so the count clears the
twins only at 24 months. At 24 months it follows job openings, CPI,
export prices, retail sales, industrial production, durable goods
orders, unit labor costs, exports, imports and 10-year minus 2-year
spread.

These are 16 counts, so a single p-value near 0.03 is weak evidence on
its own. The four lags also reuse the same months, so their agreement is
not independent confirmation. What stands out is that the balance
sheet’s leading count clears its twins at every lag.

## Step 7: dummy regressors inside NNS.VAR

`NNS.VAR` can screen its lagged regressors with the same directional
weights, `dim.red.method = "NNS.caus"`. Each lagged column gets a
directional coefficient onto the target. A cutoff is tuned on validation
forecasts, and the columns that clear it are kept and listed in
`relevant_variables`. Chapter 26 of the book calls this a predictive
relevance map. Does the map keep dummies?

We add pure noise and both scrambled twins to a nine-variable system and
refit it with fresh dummies. For each regressor we count how many of its
13 columns (lags 0 to 12) survive the screening for each target. Only
the screening output is used, so the forecast horizon is set to one
month.

``` r
system_vars <- c("WALCL", "FEDFUNDS", "PAYEMS", "UNRATE", "ICSA", "CPIAUCSL",
                 "INDPRO", "GDPC1", "T10Y2Y")
dummy_cols <- c(NOISE = "noise", WALCL_SCRAMBLED = "WALCL",
                FEDFUNDS_SCRAMBLED = "FEDFUNDS")
runs <- 20
kept_columns <- function(r) {
  system <- completed[, system_vars]
  for (d in names(dummy_cols)) system[[d]] <- dummies[[dummy_cols[[d]]]][[r]]
  fit <- NNS.VAR(system, h = 1, tau = tau, dim.red.method = "NNS.caus",
                 status = FALSE, ncores = cores)
  kept <- fit$relevant_variables
  sapply(colnames(kept), function(target) {
    base <- sub("_tau_[0-9]+$", "", na.omit(kept[[target]]))
    table(factor(base, levels = colnames(system)))
  })
}
screening <- lapply(seq_len(runs), kept_columns)
average_kept <- Reduce(`+`, screening) / runs
shown_targets <- setdiff(system_vars, fed)
round(average_kept[c(fed, names(dummy_cols)), shown_targets], 1)
#>                    PAYEMS UNRATE ICSA CPIAUCSL INDPRO GDPC1 T10Y2Y
#> WALCL                 1.2   13.0 11.7      5.3    6.8   4.0    0.0
#> FEDFUNDS              0.7    5.0  2.3      1.4    1.3   0.1    0.0
#> NOISE                 0.0    0.6  0.0      0.0    0.7   0.0    0.0
#> WALCL_SCRAMBLED       1.3   11.5 10.2      7.6    5.8   6.4    0.2
#> FEDFUNDS_SCRAMBLED    0.1    6.4  3.9      3.9    1.6   1.6    0.0

# Columns kept per fit, summed over the seven targets
per_fit <- sapply(screening, function(m) rowSums(m[, shown_targets]))
total_kept <- rowMeans(per_fit)[c(fed, names(dummy_cols))]
round(total_kept, 1)
#>              WALCL           FEDFUNDS              NOISE    WALCL_SCRAMBLED 
#>               42.0               10.8                1.2               43.0 
#> FEDFUNDS_SCRAMBLED 
#>               17.5
```

Rows are regressors and columns are targets; each entry is the average
number of the 13 columns kept. Pure noise rarely survives: for each
target, at most one of the 20 fits kept any noise column. When a fit did
keep noise, it kept 12 to 13 of its 13 columns, which is where the
averages above zero in the NOISE row come from. The scrambled twins are
not screened out. Summed over the seven targets, the actual balance
sheet kept 42.0 columns per fit and its twin 43.0. The funds rate kept
10.8 and its twin 17.5.

The screening drops noise that has no persistence. It does not drop a
persistent dummy that shares a target’s trend. The relevance map
therefore answers a forecasting question: which columns help predict
this target? Since it keeps the Fed variables no more readily than their
scrambled twins, it cannot identify a cause. The comparison with the
twins in Steps 4 to 6 can.

## What the identification shows

Identification here means that a Fed variable’s lagged directional
association with a target lies outside the range that dummies making the
same monthly moves in random order produce. It is a statement about
timing.

At 12 months the balance sheet leads payrolls, unemployment rate, job
openings, initial claims, export prices, durable goods orders, exports,
imports and 10-year minus 2-year spread, and its leading count clears
the twins at every lag tested. It follows CPI, core CPI, PCE prices,
core PCE prices, real disposable income and 10-year yield, but its
following count clears the twins only at 3 and 6 months. The funds rate
leads no target at any lag. It follows more targets as the lag
lengthens, and its count clears the twins only at 24 months.

The index does not condition on a target’s own history or on third
variables. A shock that reaches the Fed first and the labor market later
can make the balance sheet lead without the balance sheet doing the
work. The Fed expanded its balance sheet as the 2008 financial crisis
and the 2020 pandemic unfolded, and the labor market moved in the months
after. A funds rate that follows the labor market is consistent with a
policy that responds to it. Separating the response from the effect
requires a design that accounts for those shocks.

The data are the latest FRED vintage, not the figures available at each
date.

## Reproduce

Build this page from the repository root. It takes about a quarter of an
hour on four cores, most of it in the `NNS.VAR` refits.

``` sh
Rscript examples/build-examples.R Causal_Inference_Amongst_Macroeconomic_Variables_Using_NNS.Rmd
```

To replace the data snapshot with current FRED data, run
`Rscript examples/data/fetch_fred_macro_monthly.R` and rebuild. The text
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
#> [1] NNS_14.3.1
#> 
#> loaded via a namespace (and not attached):
#>  [1] compiler_4.3.3     fastmap_1.1.1      cli_3.6.6          parallel_4.3.3    
#>  [5] tools_4.3.3        htmltools_0.5.7    yaml_2.3.8         Rcpp_1.1.2        
#>  [9] rmarkdown_2.25     highr_0.10         knitr_1.45         xfun_0.41         
#> [13] digest_0.6.34      RcppParallel_6.2.1 rlang_1.3.0        evaluate_1.0.5
```

## References

Viole, F. (2019). Multivariate time-series forecasting: nonparametric
vector autoregression using NNS. <https://doi.org/10.2139/ssrn.3489550>

Viole, F. and Nawrocki, D. (2013). Causation.
<https://ssrn.com/abstract=2273756>

Viole, F. and Nawrocki, D. *Nonlinear Nonparametric Statistics: Using
Partial Moments*, second edition, chapters 14 and 26.
<https://ovvo-financial.github.io/NNS/book/>
