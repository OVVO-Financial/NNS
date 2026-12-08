# Generates tests/testthat/fixtures/boundary-extrapolation-parity.csv, the
# cross-language fixture for the univariate boundary slope estimator.
#
# Each case is a set of regression points (x, y) and evaluation coordinates
# xout. The file records the inputs and R's outputs as exact hexadecimal
# doubles: the tolerance, the boundary slopes for 1 to 5 segments, and the
# predictions of .nns_reg_predict_univariate(). NNS-python carries the same
# file (tests/fixtures/boundary_extrapolation_parity.csv) and must reproduce
# every value bit for bit.
#
# Run from the package root with the package installed:
#   Rscript tools/boundary-extrapolation/generate_parity_fixture.R

suppressPackageStartupMessages(library(NNS))
ns <- asNamespace("NNS")
slope <- get(".nns_reg_boundary_slope", ns)
tolerance <- get(".nns_reg_boundary_tolerance", ns)
predict.uni <- get(".nns_reg_predict_univariate", ns)

ulp <- function(v) 2^(floor(log2(abs(v))) - 52)
cases <- list()
add <- function(name, x, y, xout) {
  o <- order(x)
  x <- as.numeric(x)[o]
  y <- as.numeric(y)[o]
  stopifnot(length(x) == 1L || all(diff(x) > 0))
  cases[[length(cases) + 1L]] <<- list(name = name, x = x, y = y, xout = as.numeric(xout))
}

# Specification fixtures (tests A, B, D, E).
x <- seq(-2, 5, length.out = 9)
add("A_exact_linear", x, 3 * x + 2, c(-10, -2, 0, 5, 10))
add("B_unequal_widths", c(0, 1, 3, 4), c(0, 1, 5, 8), c(-2, -0.5, 0, 2, 4, 4.5, 7))
add("D_repeated_slopes", c(0, 1, 2, 4, 6), c(0, 2, 4, 8, 12), c(-1, 7))
add("D_nonadjacent_repeat", 0:4, c(0, 1, 4, 5, 10), c(-1, 5))
add("E_single_point", 1.5, 2, c(-1, 1.5, 3))
add("E_two_points", c(1, 3), c(2, 6), c(0, 2, 4))
add("E_constant_response", 0:3, rep(5, 4), c(-1, 4))

# Test C: a near-coincident terminal point k ulps from the boundary with a
# material jump in the response, at each boundary and several scales.
for (k in c(1, 2, 4, 16, 64, 128, 1024)) for (base in c(1, 0.3, 1e3, 1e9, 7.7e-5)) {
  x <- base * c(0.2, 0.4, 0.7, 1.0)
  add(sprintf("C_upper_k%g_b%g", k, base), c(x, x[4] + k * ulp(x[4])), c(1, 2, 3, 4, 9),
      c(x[1] - 0.5 * base, x[4] + 0.25 * base))
  add(sprintf("C_lower_k%g_b%g", k, base), c(x[1] - k * ulp(x[1]), x), c(-7, 1, 2, 3, 4),
      c(x[1] - 0.25 * base, x[4] + 0.5 * base))
}
# Clusters of near-coincident points at both ends; the search passes several.
add("C_clusters_both_ends", c(-2 * ulp(1), -ulp(1), 0, 1, 2, 3, 3 + ulp(3), 3 + 2 * ulp(3)),
    c(9, -9, 0, 1, 2, 3, 50, -50), c(-1, 4))
# Every segment indistinguishable: zero slope.
add("E_all_invalid", c(1, 1 + ulp(1), 1 + 2 * ulp(1)), c(0, 5, -5), c(0, 2))

# Scales and offsets.
set.seed(20261208)
for (scale in c(1e-300, 1e-12, 1e-6, 1, 1e6, 1e12, 1e300)) for (off in c(0, 1, 1e6, -1e9)) {
  x <- off + scale * sort(runif(7))
  if (anyDuplicated(x) || any(!is.finite(x))) next
  add(sprintf("E_scale%g_off%g", scale, off), x, cumsum(rnorm(7)), c(x[1] - 0.3 * scale, x[7] + 0.3 * scale))
}
# Overflowing rise and run: a non-finite aggregate gives a zero slope.
add("E_overflow", c(-1.6e308, 0, 1.6e308), c(-1.7e308, 0, 1.7e308), 0.5e308)

# Random regression points, some with one-ulp terminal pairs.
for (i in seq_len(80)) {
  n <- sample.int(12L, 1L)
  x <- unique(round(rnorm(n, sd = 10^runif(1, -3, 3)), sample(0:3, 1)))
  x <- sort(x)
  if (length(x) >= 3L && runif(1) < 0.3) x[length(x)] <- x[length(x) - 1L] + ulp(x[length(x) - 1L])
  if (length(x) >= 3L && runif(1) < 0.3) x[1L] <- x[2L] - ulp(x[2L])
  x <- unique(x)
  y <- if (runif(1) < 0.2) 2.5 * x - 1 else rnorm(length(x)) * 10^runif(1, -2, 2)
  span <- if (length(x) > 1L) x[length(x)] - x[1L] else 1
  xout <- c(x[1L] - span * runif(3, 0, 2), x[length(x)] + span * runif(3, 0, 2),
            runif(3, x[1L], x[length(x)]))
  add(sprintf("R%02d", i), x, y, xout)
}

hex <- function(v) sprintf("%a", v)
rows <- lapply(cases, function(cs) {
  rp <- data.frame(x = cs$x, y = cs$y)
  K <- 1:5
  out <- data.frame(
    case = cs$name,
    role = c(rep("x", length(cs$x)), rep("y", length(cs$y)), rep("xout", length(cs$xout)),
             "tol", paste0("lower_K", K), paste0("upper_K", K),
             rep("pred", length(cs$xout))),
    index = c(seq_along(cs$x), seq_along(cs$y), seq_along(cs$xout), 1L, rep(1L, 10L),
              seq_along(cs$xout)),
    value = hex(c(cs$x, cs$y, cs$xout, tolerance(cs$x),
                  vapply(K, function(k) slope(cs$x, cs$y, "lower", segments = k), 0),
                  vapply(K, function(k) slope(cs$x, cs$y, "upper", segments = k), 0),
                  predict.uni(cs$xout, rp))),
    stringsAsFactors = FALSE)
  out
})
fixture <- do.call(rbind, rows)
path <- file.path("tests", "testthat", "fixtures", "boundary-extrapolation-parity.csv")
utils::write.csv(fixture, path, row.names = FALSE, quote = FALSE)
cat("Wrote", length(cases), "cases,", nrow(fixture), "rows to", path, "\n")
