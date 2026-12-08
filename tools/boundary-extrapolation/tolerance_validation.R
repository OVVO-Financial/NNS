# Checks the resolvability tolerance 64 * eps * max(max|x|, range):
#  1. exact lines y = 3x + 2 over offsets 0 to 1e15 and ranges 1e-300 to 1e300;
#  2. a near-coincident terminal point injected k ulps beyond the boundary with
#     a unit jump in y, k = 1 to 4096.
#
#   Rscript tools/boundary-extrapolation/tolerance_validation.R
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1L])) else "."
})
source(file.path(here, "estimators.R"))
eps <- .Machine$double.eps
ulp <- function(v) { v <- abs(v); if (v == 0) return(.Machine$double.xmin); 2^(floor(log2(v)) - 52) }
offsets <- c(0, 1, -1, 1e3, 1e6, -1e6, 1e9, 1e12, 1e15)
ranges  <- c(1e-300, 1e-12, 1e-6, 1e-3, 1, 1e3, 1e6, 1e12, 1e300)
rows <- list()
for (off in offsets) for (rg in ranges) for (np in c(3L, 10L, 100L)) {
  x <- off + rg * seq(0, 1, length.out = np)
  if (any(!is.finite(x))) next
  x <- unique(sort(x))
  y <- 3 * x + 2
  if (length(x) < 2L) next
  tol <- bs_tolerance(x)
  dx <- diff(x)
  # spacing on the floating-point grid relative to the coordinate magnitude
  resolved <- mean(dx > tol)
  su <- boundary_slope(x, y, "upper"); sl <- boundary_slope(x, y, "lower")
  rows[[length(rows) + 1L]] <- data.frame(offset = off, range = rg, n = np, n_unique = length(x),
    tol = tol, min_dx_over_tol = min(dx) / tol, frac_valid = resolved,
    rel_err_upper = abs(su - 3) / 3, rel_err_lower = abs(sl - 3) / 3)
}
lin <- do.call(rbind, rows)
cat("=== Exact linear y = 3x + 2 across offsets / ranges (K = 2) ===\n")
cat("configurations:", nrow(lin), "\n")
# Where every segment is resolved (frac_valid == 1) the slope must be 3 to
# rounding; otherwise report what happened.
ok <- lin$frac_valid == 1
cat("all segments valid in", sum(ok), "configs; max rel slope error there:",
    format(max(c(lin$rel_err_upper[ok], lin$rel_err_lower[ok])), digits = 3), "\n")
print(lin[!ok, c("offset", "range", "n", "n_unique", "min_dx_over_tol", "frac_valid", "rel_err_upper", "rel_err_lower")], row.names = FALSE)

cat("\n=== Injected near-coincident terminal point: k ulps from the boundary ===\n")
inj <- list()
for (off in c(0, 1, 1e3, 1e6, 1e9)) for (rg in c(1e-3, 1, 1e3)) for (k in c(1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096)) {
  x <- off + rg * seq(0, 1, length.out = 20L)
  y <- 3 * x + 2
  u <- ulp(x[20L])
  # right boundary: x_n moved k ulps beyond a duplicate of the last point, with a unit jump in y
  xr <- c(x, x[20L] + k * u); yr <- c(y, y[20L] + 1)
  xl <- c(x[1L] - k * ulp(x[1L]), x); yl <- c(y[1L] - 1, y)
  tolr <- bs_tolerance(xr); toll <- bs_tolerance(xl)
  d <- 0.1 * rg
  pr <- extrapolate(xr[21L] + d, xr, yr, boundary_slope); truer <- yr[21L] + 3 * d
  ps <- extrapolate(xr[21L] + d, xr, yr, function(x, y, s) single_slope(x, y, s))
  pl <- extrapolate(xl[1L] - d, xl, yl, boundary_slope); truel <- yl[1L] - 3 * d
  inj[[length(inj) + 1L]] <- data.frame(offset = off, range = rg, k_ulps = k,
    excluded_upper = (xr[21L] - xr[20L]) <= tolr, excluded_lower = (xl[2L] - xl[1L]) <= toll,
    err_upper_K2 = pr - truer, err_lower_K2 = pl - truel, err_upper_single = ps - truer)
}
inj <- do.call(rbind, inj)
agg <- aggregate(cbind(excluded_upper, excluded_lower, abs_err_upper_K2 = abs(err_upper_K2),
                       abs_err_lower_K2 = abs(err_lower_K2), abs_err_upper_single = abs(err_upper_single)) ~ k_ulps,
                 data = transform(inj, err_upper_K2 = err_upper_K2), FUN = max)
print(agg, row.names = FALSE, digits = 3)
saveRDS(list(linear = lin, injected = inj), "tolerance_validation.rds")

# ---- Report ----
ok <- lin$frac_valid == 1
bad <- ok & pmax(lin$rel_err_upper, lin$rel_err_lower) > 1e-10
cat("All-valid configs with slope error > 1e-10:\n")
print(lin[bad, c("offset","range","n","rel_err_upper","rel_err_lower")], row.names = FALSE)
# Below that, at offsets far larger than the range, the line's own values are
# rounded to the offset's ulp: the error is in the data, not the estimator.
cat("\nMax rel slope error over all-valid configs excluding range <= 1e-300:",
    format(max(pmax(lin$rel_err_upper, lin$rel_err_lower)[ok & lin$range > 1e-300]), digits = 3), "\n")
cat("\nExclusion rate by k (fraction of offset/range configs excluded), upper boundary:\n")
print(tapply(inj$excluded_upper, inj$k_ulps, mean))
cat("\nMax |error| at 10% of range beyond the boundary, upper, K=2 vs single:\n")
print(cbind(K2 = tapply(abs(inj$err_upper_K2), inj$k_ulps, max), single = tapply(abs(inj$err_upper_single), inj$k_ulps, max)), digits = 3)
