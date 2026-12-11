# Boundary trend of univariate NNS.reg extrapolation.
#
# Beyond the regression points the fit continues from the fitted endpoint
# along sum(dy) / sum(dx) over the two regression segments nearest the
# boundary, skipping segments whose run is not numerically resolvable. These
# tests follow the reconciliation specification (A-G). The fixture in
# fixtures/boundary-extrapolation-parity.csv is shared with NNS-python, which
# must reproduce it bit for bit; regenerate it with
# tools/boundary-extrapolation/generate_parity_fixture.R.

boundary_points <- function(x, y) {
  data.frame(x = as.numeric(x), y = as.numeric(y))
}
ulp <- function(v) 2^(floor(log2(abs(v))) - 52)
fit_reg <- function(x, y, point.est, ...) {
  NNS.reg(x, y, point.est = point.est, plot = FALSE, residual.plot = FALSE,
          ncores = 1, ...)
}

# Quantized predictors whose dimension-reduction index has a one-ulp split at
# its maximum: rows (0.7, 0.9, 1.0) and (1.0, 0.9, 0.7) sum to X* values one
# ulp apart, and order = "max" keeps both as regression points.
quantized_boundary_tie <- function() {
  set.seed(1)
  n <- 40
  X <- matrix(sample(0:8, 3 * n, replace = TRUE) / 10, n, 3)
  X[1, ] <- c(0, 0, 0)
  X[2, ] <- c(1, 0, 0)
  X[3, ] <- c(0, 1, 0)
  X[4, ] <- c(0, 0, 1)
  X <- rbind(X, c(0.7, 0.9, 1.0), c(1.0, 0.9, 0.7))
  colnames(X) <- c("a", "b", "c")
  y <- as.numeric(rowSums(X) + rnorm(nrow(X), sd = 0.3))
  test <- rbind(c(1, 1, 1), c(0, 0, 0))
  colnames(test) <- colnames(X)
  list(X = X, y = y, test = test)
}

test_that("A: an exact linear relationship extrapolates with its own slope", {
  x <- 0:10
  y <- 3 * x + 2
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 3)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 3)

  xs <- seq(-2, 5, length.out = 9)
  ys <- 3 * xs + 2
  expect_equal(.nns_reg_boundary_slope(xs, ys, "lower"), 3, tolerance = 1e-14)
  expect_equal(.nns_reg_boundary_slope(xs, ys, "upper"), 3, tolerance = 1e-14)

  xout <- c(-25, -3, 13, 40)
  fit <- fit_reg(x, y, xout, order = "max")
  expect_identical(fit$Point.est, 3 * xout + 2)

  set.seed(20261208)
  xr <- runif(200, -1, 1)
  fit <- fit_reg(xr, 3 * xr + 2, c(-3, 3))
  expect_equal(fit$Point.est, c(-7, 11), tolerance = 1e-12)
})

test_that("B: segments of unequal width are weighted by their run", {
  x <- c(0, 1, 3, 4)
  y <- c(0, 1, 5, 8)
  # Lower: (1 + 4) / (1 + 2); upper: (4 + 3) / (2 + 1).
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 5 / 3)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 7 / 3)
  # Not the unweighted means of the segment slopes, 1.5 and 2.5.
  expect_false(isTRUE(all.equal(.nns_reg_boundary_slope(x, y, "lower"), 1.5)))
  expect_false(isTRUE(all.equal(.nns_reg_boundary_slope(x, y, "upper"), 2.5)))

  fit <- fit_reg(x, y, c(-1, 5), order = "max")
  expect_identical(fit$regression.points$x, x)
  expect_identical(fit$regression.points$y, y)
  expect_identical(fit$Point.est, c(-5 / 3, 8 + 7 / 3))
})

test_that("C: near-coincident regression points at either boundary are passed over", {
  for (base in c(1, 0.3, 1e3, 1e9, 7.7e-5)) {
    x <- base * c(0.2, 0.4, 0.7, 1.0)
    for (k in c(1, 4, 64)) {
      info <- sprintf("base %g, %g ulps", base, k)

      # A terminal point k ulps beyond the last with a jump of 5 in the
      # response. Its rise over a run of k ulps is a slope over 1e12 times the
      # scale of the data.
      xu <- c(x, x[4] + k * ulp(x[4]))
      yu <- c(1, 2, 3, 4, 9)
      terminal <- .nns_reg_boundary_slope(xu, yu, "upper", segments = 1L, tol = 0)
      expect_gt(terminal * base, 1e12)
      upper <- .nns_reg_boundary_slope(xu, yu, "upper")
      expect_equal(upper, 2 / (0.6 * base), tolerance = 1e-12, info = info)

      xl <- c(x[1] - k * ulp(x[1]), x)
      yl <- c(-7, 1, 2, 3, 4)
      lower <- .nns_reg_boundary_slope(xl, yl, "lower")
      expect_equal(lower, 2 / (0.5 * base), tolerance = 1e-12, info = info)

      # The public fit keeps both points (order = "max") and extrapolates from
      # the fitted endpoint along the resolvable trend.
      out <- c(x[1] - 0.5 * base, x[4] + 0.25 * base)
      fit <- fit_reg(xu, yu, out, order = "max")
      expect_identical(fit$regression.points$x, xu, info = info)
      expect_identical(fit$Point.est[2], 9 + (out[2] - xu[5]) * upper, info = info)
      expect_equal(fit$Point.est[2], 9 + 0.25 / 0.6 * 2, tolerance = 1e-9, info = info)

      out <- c(x[1] - 0.25 * base, x[4] + 0.5 * base)
      fit <- fit_reg(xl, yl, out, order = "max")
      expect_identical(fit$regression.points$x, xl, info = info)
      expect_identical(fit$Point.est[1], -7 + (out[1] - xl[1]) * lower, info = info)
      expect_equal(fit$Point.est[1], -7 - 0.25 / 0.5 * 2, tolerance = 1e-9, info = info)
    }

    # A resolvable short segment is used, but with the weight of its run: the
    # trend stays within the rise of the jump over the inner segment's run.
    xu <- c(x, x[4] + 128 * ulp(x[4]))
    expect_gt(xu[5] - xu[4], .nns_reg_boundary_tolerance(xu))
    upper <- .nns_reg_boundary_slope(xu, c(1, 2, 3, 4, 9), "upper")
    expect_gt(upper, 10 / base)
    expect_lt(upper, (5 + 1) / (0.3 * base) * (1 + 1e-9))
  }

  # Clusters of near-coincident points at both ends.
  u <- ulp(1)
  x <- c(-2 * u, -u, 0, 1, 2, 3, 3 + ulp(3), 3 + 2 * ulp(3))
  y <- c(9, -9, 0, 1, 2, 3, 50, -50)
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 1)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 1)
  fit <- fit_reg(x, y, c(-1, 4), order = "max")
  expect_identical(fit$regression.points$x, x)
  expect_equal(fit$Point.est, c(9 - 1, -50 + 1), tolerance = 1e-12)
})

test_that("C: a one-ulp split in a dimension-reduction index stays bounded", {
  d <- quantized_boundary_tie()
  fit <- fit_reg(d$X, d$y, d$test, dim.red.method = "equal", order = "max")
  rp <- fit$regression.points
  n <- nrow(rp)
  slope <- .nns_reg_boundary_slope(rp$x, rp$y, "upper")
  expect_identical(fit$Point.est[1], rp$y[n] + (1 - rp$x[n]) * slope)
  # The fitted response near X* = 1 is about 3; the single terminal segment
  # extrapolated it to the order of 1e14.
  expect_lt(abs(fit$Point.est[1] - 3), 1)

  s <- NNS.stack(d$X, d$y, IVs.test = d$test, method = 2, order = "max",
                 dim.red.method = "equal", seed = 1, ncores = 1, status = FALSE)
  expect_true(all(is.finite(s$dim.red)))
  expect_equal(s$dim.red, fit$Point.est, tolerance = 1e-12)

  # X* is accumulated column by column in double precision, not by the
  # platform's matrix product. R's internal product sums in long double where
  # that is wider than double and so rounds the two index sums alike, as the
  # matrix product on CRAN's arm64 macOS checks did; the fit must not change.
  withr::with_options(list(matprod = "internal"), {
    internal <- fit_reg(d$X, d$y, d$test, dim.red.method = "equal", order = "max")
  })
  expect_identical(internal$x.star, fit$x.star)
  expect_identical(internal$Point.est, fit$Point.est)

  # The two largest X* values are one ulp apart and both are regression
  # points; the trend passes over that segment.
  expect_lte(rp$x[n] - rp$x[n - 1L], 2 * ulp(rp$x[n]))
  expect_gt(abs(rp$y[n] - rp$y[n - 1L]), 0.1)
  expect_equal(slope, (rp$y[n - 1L] - rp$y[n - 3L]) / (rp$x[n - 1L] - rp$x[n - 3L]),
               tolerance = 1e-12)
})

test_that("D: equal slopes on separate segments are both retained", {
  # Segment slopes 7, 2, 2. The NNS <= 13.0 rule averaged the last two distinct
  # coefficients, (7 + 2) / 2; the two segments nearest the upper boundary
  # both have slope 2.
  x <- 0:3
  y <- c(0, 7, 9, 11)
  expect_identical(mean(tail(unique(diff(y) / diff(x)), 2)), 4.5)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 2)
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 4.5)

  # Segment slopes 1, 3, 1, 5: the upper trend is (1 + 5) / 2, not the mean of
  # the last two distinct coefficients, (3 + 5) / 2.
  x <- 0:4
  y <- c(0, 1, 4, 5, 10)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 3)
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 2)

  x <- c(0, 1, 2, 4, 6)
  y <- 2 * x
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 2)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 2)
})

test_that("E: degenerate regression points have defined trends", {
  # Fewer than two points: zero slope, a constant prediction.
  expect_identical(.nns_reg_boundary_slope(1.5, 2, "lower"), 0)
  expect_identical(.nns_reg_boundary_slope(1.5, 2, "upper"), 0)
  expect_identical(.nns_reg_predict_univariate(c(-1, 1.5, 3), boundary_points(1.5, 2)),
                   c(2, 2, 2))

  # Two points: the slope of the one segment.
  expect_identical(.nns_reg_boundary_slope(c(1, 3), c(2, 6), "lower"), 2)
  expect_identical(.nns_reg_predict_univariate(c(0, 2, 4), boundary_points(c(1, 3), c(2, 6))),
                   c(0, 4, 8))

  # One resolvable segment within reach: its own slope.
  x <- c(0, 1, 1 + ulp(1), 1 + 2 * ulp(1))
  y <- c(0, 2, 7, -3)
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 2)
  expect_identical(.nns_reg_boundary_slope(x, y, "lower"), 2)

  # No resolvable segment: zero slope.
  x <- 1 + (0:2) * ulp(1)
  expect_identical(.nns_reg_boundary_slope(x, c(0, 5, -5), "lower"), 0)
  expect_identical(.nns_reg_boundary_slope(x, c(0, 5, -5), "upper"), 0)

  # Overflowing rise and run: the non-finite aggregate gives a zero slope.
  x <- c(-1.6e308, 0, 1.6e308)
  y <- c(-1.7e308, 0, 1.7e308)
  expect_true(is.finite(.nns_reg_boundary_tolerance(x)))
  expect_identical(.nns_reg_boundary_slope(x, y, "upper"), 0)
  expect_identical(.nns_reg_predict_univariate(c(-1.7e308, 1.7e308), boundary_points(x, y)),
                   c(-1.7e308, 1.7e308))

  # Constant response.
  fit <- fit_reg(as.numeric(1:10), rep(5, 10), c(-5, 20))
  expect_identical(fit$Point.est, c(5, 5))

  # Constant predictor: a single regression point.
  fit <- fit_reg(rep(1, 10), as.numeric(1:10), c(0, 2))
  expect_identical(nrow(fit$regression.points), 1L)
  expect_identical(fit$Point.est, rep(fit$regression.points$y, 2))

  # Two observations and repeated predictor values.
  fit <- fit_reg(c(1, 3), c(2, 6), c(0, 5))
  expect_identical(fit$Point.est, c(0, 10))
  fit <- fit_reg(c(0, 0, 1, 1, 2, 2, 3, 3), c(0, 2, 2, 4, 4, 6, 6, 8), c(-1, 4),
                 order = "max")
  expect_identical(fit$regression.points$x, c(0, 1, 2, 3))
  expect_identical(fit$Point.est, c(-1, 9))

  # Tiny and huge scales and large offsets: the trend is scale-equivariant.
  x0 <- c(0, 1, 3, 4)
  y0 <- c(0, 1, 5, 8)
  for (scale in c(1e-300, 1e-12, 1e-6, 1e6, 1e12, 1e300)) {
    for (offset in c(0, 1, -1e9)) {
      x <- offset + scale * x0
      if (anyDuplicated(x) || !all(is.finite(x))) next
      info <- sprintf("scale %g, offset %g", scale, offset)
      lower <- .nns_reg_boundary_slope(x, y0, "lower")
      upper <- .nns_reg_boundary_slope(x, y0, "upper")
      expect_true(is.finite(lower) && is.finite(upper), info = info)
      if (abs(offset) <= scale) {
        expect_equal(lower * scale, 5 / 3, tolerance = 1e-12, info = info)
        expect_equal(upper * scale, 7 / 3, tolerance = 1e-12, info = info)
      }
    }
  }
  fit <- fit_reg(1e9 + c(0, 1, 3, 4), y0, 1e9 + c(-1, 5), order = "max")
  expect_equal(fit$Point.est, c(-5 / 3, 8 + 7 / 3), tolerance = 1e-12)

  # Sparse, noisy boundaries: finite predictions along the boundary trend.
  set.seed(42)
  x <- c(runif(60, 0, 1), 4, 4.5, -3)
  y <- sin(3 * x) + rnorm(length(x), sd = 0.5)
  fit <- fit_reg(x, y, c(-10, 10))
  rp <- fit$regression.points
  n <- nrow(rp)
  expect_true(all(is.finite(fit$Point.est)))
  expect_identical(fit$Point.est,
                   c(rp$y[1] + (-10 - rp$x[1]) * .nns_reg_boundary_slope(rp$x, rp$y, "lower"),
                     rp$y[n] + (10 - rp$x[n]) * .nns_reg_boundary_slope(rp$x, rp$y, "upper")))
})

test_that("F: in-range fits, local derivatives and smoothing are unchanged", {
  set.seed(1208)
  for (i in 1:25) {
    n <- sample(2:15, 1)
    x <- sort(unique(round(rnorm(n, sd = 10^runif(1, -3, 3)), 3)))
    if (length(x) < 2L) next
    if (length(x) >= 3L && i %% 3L == 0L) x[length(x)] <- x[length(x) - 1L] + ulp(x[length(x) - 1L])
    y <- rnorm(length(x))
    rp <- boundary_points(x, y)
    xin <- c(x, runif(40, min(x), max(x)))
    expect_identical(
      .nns_reg_predict_univariate(xin, rp),
      stats::approx(x, y, xout = xin, method = "linear", rule = 2, ties = "ordered")$y
    )
    # Continuity: the extension leaves each boundary from the fitted endpoint.
    m <- length(x)
    lower <- .nns_reg_boundary_slope(x, y, "lower")
    upper <- .nns_reg_boundary_slope(x, y, "upper")
    expect_identical(.nns_reg_predict_univariate(c(x[1], x[m]), rp), c(y[1], y[m]))
    step <- 4 * c(ulp(x[1]), ulp(x[m]))
    edge <- .nns_reg_predict_univariate(c(x[1] - step[1], x[m] + step[2]), rp)
    expect_lte(abs(edge[1] - y[1]), abs(lower) * 2 * step[1] + 2 * ulp(y[1]))
    expect_lte(abs(edge[2] - y[m]), abs(upper) * 2 * step[2] + 2 * ulp(y[m]))
  }

  # The derivative table keeps each segment's own slope, even a near-vertical
  # one that the boundary trend passes over, and in-sample fits interpolate.
  xu <- c(0.2, 0.4, 0.7, 1.0, 1.0 + ulp(1))
  yu <- c(1, 2, 3, 4, 9)
  fit <- NNS.reg(xu, yu, order = "max", plot = FALSE, residual.plot = FALSE, ncores = 1)
  expect_identical(fit$derivative$Coefficient, diff(yu) / diff(xu))
  expect_gt(fit$derivative$Coefficient[4], 1e15)
  expect_identical(fit$Fitted.xy$y.hat, yu)

  # Smoothed fits extrapolate with the spline, not the boundary trend.
  set.seed(7)
  x <- sort(runif(80, -2, 2))
  y <- x^3 - x + rnorm(80, sd = 0.2)
  out <- c(-4, -2.5, 0.3, 2.5, 4)
  fit <- fit_reg(x, y, out, smooth = TRUE)
  rp <- fit$regression.points
  spline <- stats::smooth.spline(rp$x, rp$y, spar = (.nns_reg_dependence(x, y) + 0.5) / 2)
  expect_identical(fit$Point.est, stats::predict(spline, out)$y)
})

test_that("G: the R/NNS-python fixture is reproduced bit for bit", {
  path <- test_path("fixtures", "boundary-extrapolation-parity.csv")
  fixture <- utils::read.csv(path, colClasses = c("character", "character", "integer", "character"))
  expect_identical(names(fixture), c("case", "role", "index", "value"))
  fixture$value <- as.numeric(fixture$value)
  expect_false(anyNA(fixture$value))
  cases <- split(fixture, factor(fixture$case, levels = unique(fixture$case)))
  expect_gte(length(cases), 150L)
  for (cs in cases) {
    field <- function(role) {
      v <- cs[cs$role == role, , drop = FALSE]
      v$value[order(v$index)]
    }
    x <- field("x")
    y <- field("y")
    xout <- field("xout")
    K <- 1:5
    pred <- .nns_reg_predict_univariate(xout, boundary_points(x, y))
    outside <- xout < x[1L] | xout > x[length(x)]
    # The tolerance, the slopes and the extension are plain double arithmetic
    # in R, identical on every platform.
    expected <- c(field("tol"),
                  unlist(lapply(K, function(k) field(paste0("lower_K", k)))),
                  unlist(lapply(K, function(k) field(paste0("upper_K", k)))),
                  field("pred")[outside])
    actual <- c(.nns_reg_boundary_tolerance(x),
                vapply(K, function(k) .nns_reg_boundary_slope(x, y, "lower", segments = k), 0),
                vapply(K, function(k) .nns_reg_boundary_slope(x, y, "upper", segments = k), 0),
                pred[outside])
    expect_identical(actual, expected, info = cs$case[1])
    # In range the fit is stats::approx, whose compiled arithmetic can use
    # fused multiply-adds on some platforms (the fixture comes from x86-64).
    expect_equal(pred[!outside], field("pred")[!outside], tolerance = 1e-14,
                 info = cs$case[1])
  }
})

test_that("G: stack validation and deployment use the same univariate fit", {
  set.seed(11)
  train <- runif(120, -1, 1)
  y <- exp(train) + rnorm(120, sd = 0.1)
  test <- c(-3, -1.2, -0.5, 0, 0.9, 1.3, 4)
  for (order in list(NULL, 3, "max")) {
    fast <- .nns_reg_univariate_fast(train, y, test, order = order)
    full <- NNS.reg(train, y, point.est = test, order = order, type = "REG",
                    plot = FALSE, residual.plot = FALSE, ncores = 1)
    expect_identical(fast$prediction, full$Point.est)
    expect_identical(fast$regression.points$x, full$regression.points$x)
    expect_identical(fast$regression.points$y, full$regression.points$y)
  }
})
