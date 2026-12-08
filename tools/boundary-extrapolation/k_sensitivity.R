# Sensitivity of the segment count K to the signal-to-noise ratio and sample
# size, on fresh seeds (200001-200100). K0 is constant extrapolation and K1 the
# single terminal segment.
#
#   Rscript tools/boundary-extrapolation/k_sensitivity.R
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1L])) else "."
})
suppressPackageStartupMessages(library(NNS))
source(file.path(here, "estimators.R"))
build_points <- get(".nns_reg_build_points", asNamespace("NNS"))
horizons <- c(0.02, 0.05, 0.10, 0.20)
fs <- list(linear = function(x) 3 * x + 2, quadratic = function(x) 4 * (x - .3)^2,
           sinusoidal = function(x) sin(3 * pi * x), exp_growth = function(x) exp(2 * x),
           logistic = function(x) 1 / (1 + exp(-8 * (x - .7))))
base_sd <- c(linear = .3, quadratic = .1, sinusoidal = .2, exp_growth = .3, logistic = .05)
run <- function(fn, noise_mult, n, seed) {
  set.seed(seed)
  x <- runif(n); f <- fs[[fn]]
  y <- f(x) + rnorm(n, sd = base_sd[[fn]] * noise_mult)
  rp <- build_points(x, y, NULL, "off", FALSE)
  rg <- diff(range(x)); xt <- c(min(x) - horizons * rg, max(x) + horizons * rg)
  sapply(c(K1 = 1, K2 = 2, K3 = 3, K4 = 4, K5 = 5, K0 = 0), function(K) {
    sf <- if (K == 0) function(x, y, s) 0 else if (K == 1) function(x, y, s) single_slope(x, y, s) else
      function(x, y, s) boundary_slope(x, y, s, K)
    sqrt(mean((extrapolate(xt, rp$x, rp$y, sf) - f(xt))^2))
  })
}
grid <- expand.grid(fn = names(fs), noise = c(0.1, 0.5, 1, 2), n = c(50L, 200L, 1000L), seed = 200000L + 1:100,
                    stringsAsFactors = FALSE)
out <- parallel::mclapply(seq_len(nrow(grid)), function(i) run(grid$fn[i], grid$noise[i], grid$n[i], grid$seed[i]), mc.cores = 4L)
m <- cbind(grid, do.call(rbind, out))
agg <- aggregate(cbind(K1, K2, K3, K4, K5, K0) ~ fn + noise, data = m, FUN = function(v) sqrt(mean(v^2)))
agg$bestK <- c("K1","K2","K3","K4","K5","K0")[apply(agg[, c("K1","K2","K3","K4","K5","K0")], 1, which.min)]
print(format(agg, digits = 3), row.names = FALSE)
cat("\nBest K by noise multiplier (count of functions):\n"); print(table(agg$noise, agg$bestK))
aggn <- aggregate(cbind(K1, K2, K3, K4, K5, K0) ~ fn + n, data = m[m$noise <= 0.5, ], FUN = function(v) sqrt(mean(v^2)))
cat("\nLow noise (multiplier <= 0.5) by n:\n"); print(format(aggn, digits = 3), row.names = FALSE)
saveRDS(m, "sensitivity.rds")
