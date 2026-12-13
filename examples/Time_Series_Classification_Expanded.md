S&P 500 Classification: Most Similar Periods
================

- [Data](#data)
- [Which calendar year is most
  similar?](#which-calendar-year-is-most-similar)
- [Which window is most similar?](#which-window-is-most-similar)
- [What followed each match](#what-followed-each-match)
- [Comments](#comments)
- [Reproduce](#reproduce)

This page finds the periods in the history of the S&P 500 index since
1950 that most resemble its path so far this year, and shows what
followed them. It extends the [time-series
classification](Time_Series_Classification.html) example to matching
paths of any length. The [Nasdaq
version](Time_Series_Classification_Expanded--Nasdaq-.md) applies the
same code to the Nasdaq Composite.

It refreshes an archived page, with these changes:

- the data are a dated snapshot through 11 December 2026. The archived
  page downloaded the series each time it was built, so its current year
  and its results moved with the build date;
- the check that the current period matches itself is shown separately
  from the search of history;
- every candidate period has a complete follow-up window that ends
  before the current year begins. The archived search also considered
  windows whose follow-up was cut short or fell in the current year;
- the figures plot both paths as cumulative returns on one scale,
  instead of two price series on separate axes.

## Data

The closes come from a dated snapshot of Yahoo Finance data kept beside
this page; `examples/data/fetch_yahoo_indices.R` rebuilds it. Similarity
is measured on compounded cumulative returns, $\prod (1 + r_t)$, rather
than on daily returns, so two windows are similar only if they travel
the same cumulative route.

``` r
prices <- read.csv(data_file)
prices$date <- as.Date(prices$date)
provenance <- readLines("data/yahoo_indices_provenance.txt")
cat(provenance[c(1:3, grep(provenance_key, provenance))], sep = "\n")
#> Source: Yahoo Finance daily index data, downloaded with quantmod::getSymbols.
#> Downloaded: 2026-12-13
#> End date requested: 2026-12-11
#> sp500_daily.csv (^GSPC): S&P 500 index, 19359 trading days, 1950-01-03 to 2026-12-11.

close <- prices$close
year <- as.integer(format(prices$date, "%Y"))
current_year <- max(year)
current_rows <- which(year == current_year)
first_current <- current_rows[1]
w <- length(current_rows)

# Compounded cumulative return path of the w trading days starting at row s,
# relative to the close of the day before
path <- function(s) close[s:(s + w - 1)] / close[s - 1]
current_path <- path(first_current)
c(trading_days = w, return_to_date = current_path[w] - 1)
#>   trading_days return_to_date 
#>   238.00000000     0.03223578
```

The current period runs from 2 January 2026 to 11 December 2026: 238
trading days, over which the index returned 3.2%.

Each candidate period is followed by a window of the same length, so
that we can see what came next. A candidate qualifies only if that
follow-up window ends before 2026 begins: its future then lies entirely
in the past and does not overlap the period it is compared with.

## Which calendar year is most similar?

Each qualifying calendar year contributes its first 238 trading days.
`NNS.reg(..., order = "max", n.best = 1, type = "CLASS")` is a nearest
neighbour classifier with k = 1, and it labels the current path with the
year it is nearest to.

``` r
years <- sort(unique(year))
first_row <- vapply(years, function(y) which(year == y)[1], integer(1))
qualifies <- first_row > 1 &
  vapply(years, function(y) sum(year == y) >= w, logical(1)) &
  first_row + 2 * w - 1 <= first_current - 1
years[!qualifies]
#> [1] 1950 1968 2025 2026

IV <- t(vapply(first_row[qualifies], path, numeric(w)))
DV <- years[qualifies]
nearest_year <- function(IV, DV) NNS.reg(IV, DV, point.est = t(current_path),
                                         order = "max", n.best = 1, type = "CLASS",
                                         residual.plot = FALSE, plot = FALSE)$Point.est
```

As a check, adding the current year to the candidates returns the
current year itself:

``` r
nearest_year(rbind(IV, current_path), c(DV, current_year))
#> [1] 2026
```

Without it:

``` r
nns_year <- nearest_year(IV, DV)
nns_year
#> [1] 1964
ssd_year <- DV[which.min(rowSums(sweep(IV, 2, current_path)^2))]
ssd_year
#> [1] 1964
```

Besides 2026 itself, 3 years are left out: 1950, because its first
return needs a close from before the data begin; 1968, because it has
fewer than 238 trading days; and 2025, because its follow-up window
would run into 2026. `NNS.reg` picks 1964. It is also the year with the
smallest sum of squared differences from the current path.

<div class="figure" style="text-align: center">

<img src="Time_Series_Classification_Expanded_files/figure-gfm/year-figure-1.png" alt="Cumulative return over the first 238 trading days of 2026 and of the matched calendar year."  />
<p class="caption">
Cumulative return over the first 238 trading days of 2026 and of the
matched calendar year.
</p>

</div>

## Which window is most similar?

Next we drop calendar years and scan every qualifying window of 238
trading days, starting on any day. Four measures of similarity are
compared:

- **correlation**: the linear correlation of the two cumulative return
  paths (largest is most similar);
- **squared differences**: the sum of squared differences between the
  paths (smallest);
- **agreement**: the share of days on which both paths are on the same
  side of their common starting value of 1, above or below (largest);
- **dynamic time warping**: the distance between the paths after
  aligning them in time, from the `dtw` package (smallest).

``` r
measures <- list(
  "correlation" = function(p) cor(p, current_path),
  "squared differences" = function(p) sum((p - current_path)^2),
  "agreement" = function(p) mean((p > 1 & current_path > 1) | (p < 1 & current_path < 1)),
  "dynamic time warping" = function(p) dtw(p, current_path, distance.only = TRUE)$distance)
larger_is_closer <- c(TRUE, FALSE, TRUE, FALSE)

starts <- 2:(first_current - 2 * w)
scores <- sapply(measures, function(m) vapply(starts, function(s) m(path(s)), numeric(1)))
best <- vapply(seq_along(measures), function(k)
  if (larger_is_closer[k]) which.max(scores[, k]) else which.min(scores[, k]), integer(1))
self <- vapply(measures, function(m) m(current_path), numeric(1))
ties <- vapply(seq_along(measures), function(k) sum(scores[, k] == scores[best[k], k]), integer(1))
match_start <- starts[best]
matches <- data.frame(
  start = prices$date[match_start],
  end = prices$date[match_start + w - 1],
  score = scores[cbind(best, seq_along(measures))],
  current_period_score = self,
  tied_windows = ties,
  follow_up_end = prices$date[match_start + 2 * w - 1],
  follow_up_return = close[match_start + 2 * w - 1] / close[match_start + w - 1] - 1,
  row.names = names(measures))
length(starts)
#> [1] 18645
matches
#>                           start        end     score current_period_score
#> correlation          1974-10-08 1975-09-16 0.9281101                    1
#> squared differences  2017-06-02 2018-05-11 0.2032064                    0
#> agreement            1950-05-01 1951-04-12 0.9621849                    1
#> dynamic time warping 1958-11-13 1959-10-22 2.2429845                    0
#>                      tied_windows follow_up_end follow_up_return
#> correlation                     1    1976-08-24       0.23364600
#> squared differences             1    2019-04-24       0.07314900
#> agreement                       1    1952-03-26       0.08932661
#> dynamic time warping            1    1960-10-03      -0.04714286
```

The `current_period_score` column is the check the archived page ran
first: compared with itself, the current period scores a correlation of
1, squared differences of 0, agreement of 1 and a warping distance of 0.
No historical window reaches those scores, so a search that included the
current period would return it under every measure. Each measure has a
single best window.

The four measures pick four different periods.

<div class="figure" style="text-align: center">

<img src="Time_Series_Classification_Expanded_files/figure-gfm/windows-figure-1.png" alt="The current period (black) and the most similar window under each measure (blue), as cumulative returns over 238 trading days."  />
<p class="caption">
The current period (black) and the most similar window under each
measure (blue), as cumulative returns over 238 trading days.
</p>

</div>

## What followed each match

Each match is followed by 238 trading days of history. Indexed to 100 at
the end of the matched window:

<div class="figure" style="text-align: center">

<img src="Time_Series_Classification_Expanded_files/figure-gfm/follow-up-figure-1.png" alt="The 238 trading days after each matched window, indexed to 100 at its last close."  />
<p class="caption">
The 238 trading days after each matched window, indexed to 100 at its
last close.
</p>

</div>

Over the 238 trading days that followed, the index returned 23.4% after
the correlation match, 7.3% after the squared differences match, 8.9%
after the agreement match and -4.7% after the dynamic time warping
match.

## Comments

These measures do not agree on which period is most similar, and the
periods they pick were followed by very different returns, from -4.7% to
23.4%. The choice of similarity measure decides the answer, and none of
these matches is evidence about what will follow the current period.

## Reproduce

Build this page from the repository root. It takes about a minute and
needs the `dtw` package.

``` sh
Rscript examples/build-examples.R Time_Series_Classification_Expanded.Rmd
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
