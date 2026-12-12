a <- c(-1.2, 0.3, 0.8, 2.5, 1.1, -0.4)
b <- c(0.1, 1.4, 2.2, 3.0, 3.9, 4.6, 0.5, 2.7, 1.9, -0.3)

test_that("list and two-sample paths share the size-weighted grand mean", {
  two <- NNS.ANOVA(a, b, plot = FALSE, confidence.interval = NULL)
  expect_equal(two$Grand_Statistic, mean(c(a, b)))
  expect_equal(two$Certainty, 0.02320132, tolerance = 1e-6)
  expect_equal(NNS.ANOVA(list(a, b), plot = FALSE), c(Certainty = two$Certainty))
})

x <- 1:9
y <- c(4, 7, 15, 20)

test_that("grand median is the median of the pooled observations", {
  r <- NNS.ANOVA(x, y, medians = TRUE, means.only = TRUE, plot = FALSE,
                 confidence.interval = NULL)
  expect_identical(r$Grand_Statistic, 6)
})

test_that("multi-group medians evaluate at the pooled median", {
  expected <- NNS:::NNS.ANOVA.bin(x, y, medians = TRUE, means.only = TRUE,
                                  mean.of.means = 6, plot = FALSE)$Certainty
  expect_equal(expected, 0.1789941, tolerance = 1e-6)
  expect_equal(NNS.ANOVA(list(x, y), medians = TRUE, means.only = TRUE, plot = FALSE),
               c(Certainty = expected))
})

test_that("five expectiles can agree on disjoint samples (Chapter 15)", {
  a <- c(-16, -14, -1, 1, 14, 16)
  b <- c(-15, -15, -5, 5, 15, 15)
  levels <- c(0.125, 0.25, 0.5, 0.75, 0.875)
  for (sample in list(a, b)) {
    targets <- vapply(levels, function(p) LPM.VaR(p, 1, sample), numeric(1))
    expect_equal(targets, c(-10, -6, 0, 6, 10), tolerance = 1e-6)
  }
  score <- NNS.ANOVA(a, b, confidence.interval = NULL, plot = FALSE)$Certainty
  expect_equal(score, 25 / 36, tolerance = 1e-6)
  expect_equal(LPM(0, 3, a), 4 / 6)
  expect_equal(LPM(0, 3, b), 3 / 6)
})
