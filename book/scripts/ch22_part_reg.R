# Recreate Figure 22.1 (Chapter 22's partitions and regression fits of a
# noiseless cubic) from the chapter's code, from the repository root:
# Rscript book/scripts/ch22_part_reg.R
library(NNS)

x <- seq(-5, 5, by = 0.05)
y <- x^3

dir.create("book/images", showWarnings = FALSE)
png("book/images/ch22_part_reg.png", width = 1600, height = 2300, res = 180,
    type = "cairo")
par(mfrow = c(3, 2), mar = c(4.5, 4.5, 3.5, 1.2), cex = 0.85)
for (ord in 1:3) {
  NNS.part(
    x, y,
    type = "XONLY", order = ord, obs.req = 0,
    noise.reduction = "mean", Voronoi = TRUE
  )
  NNS.reg(
    x, y,
    type = "REG", order = ord,
    noise.reduction = "mean", ncores = 1,
    plot = TRUE, residual.plot = FALSE
  )
}
invisible(dev.off())
