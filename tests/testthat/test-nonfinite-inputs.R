test_that("NNS.meboot and NNS.MC reject an infinite value before the compiled draws", {
  x <- c(seq(-1, 1, length.out = 29), Inf)
  expect_error(NNS.meboot(x, reps = 2, rho = 0), "`x` must be finite.", fixed = TRUE)
  expect_error(NNS.meboot(-x, reps = 2, rho = 0), "`x` must be finite.", fixed = TRUE)
  expect_error(NNS.MC(x, reps = 3, by = 0.5), "`x` must be finite.", fixed = TRUE)
  expect_error(NNS.SS(x, rev(x), confidence.interval = TRUE, reps = 3),
               "`x` must be finite.", fixed = TRUE)
  # Finite series bootstrap as before.
  set.seed(1)
  expect_true(all(is.finite(NNS.MC(rnorm(30), reps = 3, by = 0.5)$ensemble)))
})

test_that("positive-degree VaR rejects infinite values; degree 0 stays a quantile", {
  x <- c(seq(-1, 1, length.out = 29), Inf)
  for (d in c(1, 2, 3, 0.5)) {
    expect_error(LPM.VaR(0.05, d, x), "`x` must be finite.", fixed = TRUE)
    expect_error(UPM.VaR(0.05, d, x), "`x` must be finite.", fixed = TRUE)
  }
  expect_equal(LPM.VaR(0.05, 0, x), stats::quantile(x, 0.05))
  expect_equal(UPM.VaR(0.05, 0, x), stats::quantile(x, 0.95))
  # Missing values are still dropped before the check.
  expect_equal(LPM.VaR(0.05, 1, c(NA, x[is.finite(x)])), LPM.VaR(0.05, 1, x[is.finite(x)]))
})

test_that("the compiled meboot draw refuses vectors too short for its tail reads", {
  expect_error(NNS:::NNS.meboot.part(numeric(0), 30L, numeric(0), NaN, NaN, numeric(0), TRUE),
               "NNS.meboot.part needs", fixed = TRUE)
  expect_error(NNS:::NNS.meboot.part(1, 1L, numeric(0), 0, 2, 1, TRUE),
               "NNS.meboot.part needs", fixed = TRUE)
})
