# From the repository root, run Rscript book/scripts/ch25_period_comparison.R
# with the current NNS package installed. No downloads are needed.
# Supply book/scripts as the optional output directory to refresh both tables.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript book/scripts/ch25_period_comparison.R [directory]")
library(NNS)
RcppParallel::setThreadOptions(numThreads = 1)
options(mc.cores = 1)

# Two phases, equally likely outcomes {1, 3} and {2, 6}. Dividing by the
# observed mean gives the same relative score for both phases.
expected_score <- function(k) {
  j <- 0:k
  relative <- 4 * j * (k - j) / ((k - 1) * (k + 2 * j))
  sum(relative * dbinom(j, k, 0.5))
}
print(c(lag2 = expected_score(10), lag4 = expected_score(5)))

periods <- function(x) {
  fit <- NNS.seas(x, plot = FALSE)
  lowest <- with(fit$all.periods, Period[which.min(Coefficient.of.Variation)])
  c(lowest = lowest, fundamental = fit$best.period)
}

wave <- function(seed, period = 12L, noise = "normal") {
  set.seed(seed)
  t <- seq_len(540)
  error <- switch(noise, normal = rnorm(540), student = rt(540, df = 3),
                  exponential = rexp(540) - 1)
  sin(2 * pi * t / period) + 0.3 * error
}

# Counts at the generating period, along with all the selected lags.
recovery <- function(period, noise) {
  fits <- vapply(1:40, function(s) periods(wave(s, period, noise)), numeric(2))
  cat("\nPeriod", period, "with", noise, "noise\n")
  print(table(lowest = fits[1, ], fundamental = fits[2, ]))
  print(rowSums(fits == period))
  data.frame(period, noise, seed = seq_len(ncol(fits)),
             lowest = fits[1, ], fundamental = fits[2, ])
}
recovered <- rbind(recovery(12L, "normal"), recovery(12L, "student"),
                   recovery(12L, "exponential"), recovery(24L, "normal"))
print(rbind(nottem = periods(nottem), lynx = periods(lynx)))

# Six nonoverlapping six-step forecasts per series. The scale is the
# in-sample one-step naive MAE. Both forecasts use the same training prefix.
compare <- function(x) {
  x <- as.numeric(x)
  h <- 6L
  origins <- length(x) - h * (6:1)
  do.call(rbind, lapply(origins, function(i) {
    train <- x[seq_len(i)]
    pair <- periods(train)
    predict_period <- function(m) {
      NNS.ARMA(train, h = h, seasonal.factor = unname(m),
               negative.values = any(train < 0), plot = FALSE, seasonal.plot = FALSE)
    }
    pred <- vapply(pair, predict_period, numeric(h))
    truth <- x[i + seq_len(h)]
    mase <- colMeans(abs(pred - truth)) / mean(abs(diff(train)))
    data.frame(origin = i, lowest = pair[1], fundamental = pair[2],
               mase_lowest = mase[1], mase_fundamental = mase[2], row.names = NULL)
  }))
}
series <- c(list(nottem = nottem, lynx = lynx, sunspot.year = sunspot.year,
                 USAccDeaths = USAccDeaths, AirPassengers = AirPassengers, co2 = co2),
            setNames(lapply(1:8, wave), paste0("sine", 1:8)))
results <- do.call(rbind, lapply(names(series), function(id) {
  data.frame(series = id, compare(series[[id]]))
}))
if (length(args)) {
  write.csv(recovered, file.path(args[1], "ch25_recovery.csv"), row.names = FALSE)
  write.csv(results, file.path(args[1], "ch25_forecasts.csv"), row.names = FALSE)
}
print(results)
summarize <- function(d) {
  with(d, c(fits = nrow(d), lowest = mean(mase_lowest),
            fundamental = mean(mase_fundamental),
            improved = sum(mase_fundamental < mase_lowest),
            worse = sum(mase_fundamental > mase_lowest)))
}
print(rbind(all = summarize(results),
            different_periods = summarize(subset(results, lowest != fundamental))))
sessionInfo()
