# Standalone boundary-slope estimators used by the validation scripts in this
# directory. boundary_slope() mirrors the package's .nns_reg_boundary_slope()
# (span-weighted, nearest resolvable segments, scale-aware tolerance) with the
# segment count K and the tolerance as arguments; the others are comparison
# rules. extrapolate() mirrors .nns_reg_predict_univariate() for a given rule.
bs_tolerance <- function(x, ulps = 64) {
  scale <- max(abs(x))
  span <- x[length(x)] - x[1L]
  if (is.finite(span) && span > scale) scale <- span
  ulps * .Machine$double.eps * scale
}
boundary_slope <- function(x, y, side, segments = 2L, tol = bs_tolerance(x)) {
  n <- length(x)
  if (n < 2L) return(0)
  idx <- if (side == "upper") (n - 1L):1L else 1L:(n - 1L)
  rise <- 0; run <- 0; used <- 0L
  for (i in idx) {
    dx <- x[i + 1L] - x[i]; dy <- y[i + 1L] - y[i]
    if (is.finite(dx) && is.finite(dy) && dx > tol) {
      rise <- rise + dy; run <- run + dx; used <- used + 1L
      if (used >= segments) break
    }
  }
  if (!used) return(0)
  s <- rise / run
  if (is.finite(s)) s else 0
}
single_slope <- function(x, y, side) {
  n <- length(x); if (n < 2L) return(0)
  if (side == "upper") (y[n] - y[n - 1L]) / (x[n] - x[n - 1L]) else (y[2L] - y[1L]) / (x[2L] - x[1L])
}
historical_slope <- function(x, y, side) {
  # NNS <= 13.0: derivative table with Inf -> 1 and NA -> 0, then the mean of
  # the first / last two *distinct* coefficient values (global unique()).
  n <- length(x); if (n < 2L) return(0)
  coef <- diff(y) / diff(x)
  coef[coef == Inf] <- 1
  coef[is.na(coef)] <- 0
  u <- unique(coef)
  if (side == "upper") mean(tail(u, 2)) else mean(head(u, 2))
}
extrapolate <- function(xout, x, y, slope_fun, ...) {
  n <- length(x)
  pred <- if (n == 1L) rep(y[1L], length(xout)) else
    stats::approx(x, y, xout = xout, rule = 2, ties = "ordered")$y
  if (n >= 2L) {
    left <- xout < x[1L]; right <- xout > x[n]
    if (any(left)) pred[left] <- y[1L] + (xout[left] - x[1L]) * slope_fun(x, y, "lower", ...)
    if (any(right)) pred[right] <- y[n] + (xout[right] - x[n]) * slope_fun(x, y, "upper", ...)
  }
  pred
}
