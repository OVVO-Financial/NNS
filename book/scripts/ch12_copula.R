# Static versions of the two interactive Chapter 12 plots.
# From the repository root run Rscript book/scripts/ch12_copula.R
library(NNS)
library(MASS)

set.seed(123)
xy <- mvrnorm(100, c(0, 0), matrix(c(1, 0.7, 0.7, 1), 2, 2))
x <- xy[, 1]
y <- xy[, 2]
stopifnot(isTRUE(all.equal(Co.LPM(0, x, y, median(x), median(y)), 0.36)))

draw <- function(x, y, labels, color, file) {
  # Only the benchmark grid is sorted. Preserve the original (x, y) pairs.
  a <- sort(x)
  b <- sort(y)
  grid <- expand.grid(a, b)
  z <- Co.LPM(0, x, y, grid[, 1], grid[, 2])
  height <- matrix(z, nrow = length(a))
  png(file, width = 1500, height = 1130, res = 175, type = "cairo")
  on.exit(dev.off())
  par(mar = c(1.4, 1.4, 0.6, 1.4), fg = "#223647", col.axis = "#223647",
      col.lab = "#223647", cex.lab = 1.15, cex.axis = 0.84)
  p <- persp(a, b, height, theta = 35, phi = 24, expand = 0.80,
             zlim = c(0, 1), col = NA, border = NA, ticktype = "detailed",
             xlab = labels[1], ylab = labels[2], zlab = labels[3])
  points(trans3d(grid[, 1], grid[, 2], z, p), pch = 16, cex = 0.23, col = color)
  invisible(z)
}

dir.create("book/images", showWarnings = FALSE)
raw <- draw(x, y, c("x", "y", "F(x,y)"), "#C6362C", "book/images/ch12_raw_copula.png")
copula <- draw(LPM.ratio(0, x, x), LPM.ratio(0, y, y), c("u", "v", "C(u,v)"),
               "#105EB6", "book/images/ch12_transformed_copula.png")
stopifnot(isTRUE(all.equal(raw, copula)))
