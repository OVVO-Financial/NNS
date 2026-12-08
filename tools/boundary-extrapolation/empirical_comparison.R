# Estimator-level comparison of boundary rules on simulated data.
#
# Regression points come from the package's own point builder
# (.nns_reg_build_points); each rule then extends the fit beyond the data and
# is scored against the noise-free truth (the realized path for the random
# walk) at 2, 5, 10 and 20 percent of the range beyond each boundary.
# Validation seeds (1-150) choose; test seeds (100001-100150) only report.
#
#   Rscript tools/boundary-extrapolation/empirical_comparison.R
#
# Writes empirical_results.rds to the working directory (about 10 minutes on
# 4 cores); analyze_empirical.R summarizes it.
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1L])) else "."
})
suppressPackageStartupMessages(library(NNS))
source(file.path(here, "estimators.R"))
build_points <- get(".nns_reg_build_points", asNamespace("NNS"))

ulp_of <- function(v) 2^(floor(log2(abs(v))) - 52)
horizons <- c(0.02, 0.05, 0.10, 0.20)

dgp <- function(name, n, seed) {
  set.seed(seed)
  order <- NULL
  side <- "both"
  f <- NULL
  switch(name,
    linear = { x <- runif(n); f <- function(x) 3 * x + 2; e <- function(m) rnorm(m, sd = .3) },
    quadratic = { x <- runif(n); f <- function(x) 4 * (x - .3)^2; e <- function(m) rnorm(m, sd = .1) },
    sinusoidal = { x <- runif(n); f <- function(x) sin(3 * pi * x); e <- function(m) rnorm(m, sd = .2) },
    noisy_nonlinear = { x <- runif(n); f <- function(x) tanh(3 * (x - .5)) + .5 * x; e <- function(m) .3 * rt(m, 3) },
    irregular = { x <- rbeta(n, .5, 2); f <- function(x) exp(x); e <- function(m) rnorm(m, sd = .1) },
    heteroskedastic = { x <- runif(n); f <- function(x) 2 * x; sdx <- function(x) .05 + .6 * x
                        e <- function(m, xx) rnorm(m, sd = sdx(xx)) },
    threshold = { x <- runif(n); f <- function(x) (x > .5) + .5 * (x > .85); e <- function(m) rnorm(m, sd = .1) },
    compressed_levels = { L <- 7 + (seed %% 2) * 6; x <- round(runif(n) * L) / L
                          f <- function(x) sin(2 * pi * x); e <- function(m) rnorm(m, sd = .2) },
    compressed_order = { x <- runif(n); f <- function(x) 4 * (x - .3)^2; e <- function(m) rnorm(m, sd = .1)
                         order <- 1 + seed %% 3 },
    ts_trend_season = { x <- seq_len(n); f <- function(t) .02 * t + sin(2 * pi * t / 12)
                        e <- function(m) as.numeric(stats::arima.sim(list(ar = .5), m, sd = .3)); side <- "upper" },
    ts_random_walk = { x <- seq_len(n); side <- "upper" },
    ulp_split_boundary = { x <- runif(n); f <- function(x) 3 * x + 2; e <- function(m) rnorm(m, sd = .3); order <- "max" }
  )
  if (name == "ts_random_walk") {
    H <- ceiling(max(horizons) * (n - 1)) + 1
    path <- cumsum(0.1 + rnorm(n + H))
    y <- path[seq_len(n)]
    truth_fun <- function(t) path[t]
  } else if (name == "heteroskedastic") {
    y <- f(x) + e(n, x); truth_fun <- f
  } else {
    y <- f(x) + e(n); truth_fun <- f
  }
  if (name == "ulp_split_boundary") {
    # The training boundaries are each represented twice, one ulp apart, with
    # independent responses: the mechanism of the quantization stress test.
    xmax <- max(x); xmin <- min(x)
    x <- c(x, xmax - ulp_of(xmax), xmin + ulp_of(xmin))
    y <- c(y, f(xmax) + e(1), f(xmin) + e(1))
  }
  lo <- min(x); hi <- max(x); rg <- hi - lo
  xt <- c(if (side != "upper") lo - horizons * rg, hi + horizons * rg)
  if (name %in% c("ts_trend_season", "ts_random_walk")) xt <- n + pmax(1, round(horizons * (n - 1)))
  truth <- truth_fun(xt)
  list(x = x, y = y, order = order, xt = xt, truth = truth,
       side = c(if (side != "upper") rep("lower", length(horizons)), rep("upper", length(horizons))),
       h = horizons, yrange = diff(range(y)))
}

estimators <- list(
  single = function(x, y, s) single_slope(x, y, s),
  historical = function(x, y, s) historical_slope(x, y, s),
  span_K2 = function(x, y, s) boundary_slope(x, y, s, 2L),
  span_K3 = function(x, y, s) boundary_slope(x, y, s, 3L),
  span_K4 = function(x, y, s) boundary_slope(x, y, s, 4L),
  span_K5 = function(x, y, s) boundary_slope(x, y, s, 5L),
  span_K2_notol = function(x, y, s) boundary_slope(x, y, s, 2L, tol = 0),
  constant = function(x, y, s) 0
)

one <- function(name, n, seed) {
  d <- dgp(name, n, seed)
  rp <- build_points(d$x, d$y, d$order, "off", FALSE)
  out <- lapply(names(estimators), function(en) {
    p <- extrapolate(d$xt, rp$x, rp$y, estimators[[en]])
    data.frame(dgp = name, n = n, seed = seed, estimator = en, side = d$side, h = d$h,
               err = p - d$truth, yrange = d$yrange, n_rp = nrow(rp))
  })
  do.call(rbind, out)
}

dgps <- c("linear", "quadratic", "sinusoidal", "noisy_nonlinear", "irregular", "heteroskedastic",
          "threshold", "compressed_levels", "compressed_order", "ts_trend_season", "ts_random_walk",
          "ulp_split_boundary")
ns <- c(50L, 200L, 1000L)
reps <- 150L
grid <- rbind(expand.grid(dgp = dgps, n = ns, seed = seq_len(reps), split = "validation", stringsAsFactors = FALSE),
              expand.grid(dgp = dgps, n = ns, seed = 100000L + seq_len(reps), split = "test", stringsAsFactors = FALSE))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  r <- one(grid$dgp[i], grid$n[i], grid$seed[i]); r$split <- grid$split[i]; r
}, mc.cores = 4L)
res <- do.call(rbind, res)
cat("rows:", nrow(res), " elapsed:", format(Sys.time() - t0), "\n")
saveRDS(res, "empirical_results.rds")
