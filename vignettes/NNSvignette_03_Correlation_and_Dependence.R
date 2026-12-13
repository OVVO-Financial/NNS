## ----setup, include=FALSE, message=FALSE--------------------------------------
knitr::opts_chunk$set(echo = TRUE)
library(NNS)
options(mc.cores = 1)
RcppParallel::setThreadOptions(numThreads = 1)
Sys.setenv("OMP_THREAD_LIMIT" = 1)

## ----setup2,message=FALSE,warning = FALSE-------------------------------------
library(NNS)
require(knitr)
require(rgl)

## ----linear,fig.width=5,fig.height=3,fig.align = "center"---------------------
x = seq(0, 3, .01) ; y = 2 * x

## ----linear1,fig.width=5,fig.height=3,fig.align = "center", results='hide', echo=FALSE----
NNS.part(x, y, Voronoi = TRUE, order = 3)

## ----res1---------------------------------------------------------------------
cor(x, y)
NNS.dep(x, y)

## ----nonlinear,fig.width=5,fig.height=3,fig.align = "center", results='hide'----
x = seq(0, 3, .01) ; y = x ^ 10

## ----nonlinear1,fig.width=5,fig.height=3,fig.align = "center", results='hide', echo=FALSE----
NNS.part(x, y, Voronoi = TRUE, order = 3)

## ----res2a--------------------------------------------------------------------
cor(x, y)
NNS.dep(x, y)

## ----nonlinear_sin,fig.width=5,fig.height=3,fig.align = "center", results='hide'----
x = seq(0, 12*pi, pi/100) ; y = sin(x)

## ----nonlinear1_sin,fig.width=5,fig.height=3,fig.align = "center", results='hide', echo=FALSE----
NNS.part(x, y, Voronoi = TRUE, order = 3, obs.req = 0)

## ----res2_sin-----------------------------------------------------------------
cor(x, y)
NNS.dep(x, y)

## ----asym1--------------------------------------------------------------------
cor(x, y)
NNS.dep(x, y, asym = TRUE)

## ----asym2--------------------------------------------------------------------
cor(y, x)
NNS.dep(y, x, asym = TRUE)

## ----dependence,fig.width=5,fig.height=3,fig.align = "center"-----------------
set.seed(123)
df = data.frame(x = runif(10000, -1, 1), y = runif(10000, -1, 1))
df = subset(df, (x ^ 2 + y ^ 2 <= 1 & x ^ 2 + y ^ 2 >= 0.95))

## ----circle1,fig.width=5,fig.height=3,fig.align = "center", results='hide', echo=FALSE----
NNS.part(df$x, df$y, Voronoi = TRUE, order = 3, obs.req = 0)

## ----res3---------------------------------------------------------------------
NNS.dep(df$x, df$y)

## ----gallery, fig.width=7, fig.height=3.6, fig.align="center"-----------------
set.seed(123)
rotate = function(xy, angle) xy %*% matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2)
gallery = list()

# Row 1: bivariate normal samples
for (r in c(1, 0.8, 0.4, 0, -0.4, -0.8, -1)) {
  x = rnorm(800)
  gallery[[length(gallery) + 1]] = cbind(x, r * x + sqrt(1 - r ^ 2) * rnorm(800))
}

# Row 2: a perfectly correlated sample, rotated
x = rnorm(200)
for (angle in c(0, 1, 2, 3, 4, 5, 6) * pi / 12) {
  gallery[[length(gallery) + 1]] = zapsmall(rotate(cbind(x, x), angle))
}

# Row 3: nonlinear shapes
x = runif(800, -1, 1)
square = cbind(x, runif(800, -1, 1))
quarters = cbind(rnorm(800, 0, 1), rnorm(800, 0, 1)) + 3 * cbind(rep(c(1, -1, -1, 1), each = 200), rep(c(1, 1, -1, -1), each = 200))
gallery = c(gallery, list(
  cbind(x, 4 * (x ^ 2 - 1 / 2) ^ 2 + runif(800, -1, 1) / 3),
  rotate(square, -pi / 8),
  rotate(square, -pi / 4),
  cbind(x, 2 * x ^ 2 + runif(800, -1, 1)),
  cbind(x, (x ^ 2 + runif(800, 0, 1 / 2)) * sample(c(-1, 1), 800, replace = TRUE)),
  cbind(sin(x * pi), cos(x * pi)) + rnorm(1600, 0, 1 / 8),
  quarters
))

# The rotated lines share one scale, so their slopes stay visible.
row2 = 8:14
m = max(abs(unlist(gallery[row2])))

old_par = par(mfrow = c(3, 7), mar = c(0.3, 0.3, 2.2, 0.3))
for (i in seq_along(gallery)) {
  xy = gallery[[i]]
  lim = if (i %in% row2) c(-m, m) else NULL
  r = if (sd(xy[, 2]) > 1e-12) sprintf("%.2f", cor(xy[, 1], xy[, 2])) else "NA"
  d = NNS.dep(xy[, 1], xy[, 2])$Dependence
  plot(xy, pch = 16, cex = 0.2, col = "#257de0", axes = FALSE, xlab = "", ylab = "",
       xlim = lim, ylim = lim)
  title(sprintf("cor = %s\ndep = %.2f", r, d), cex.main = 0.75, font.main = 1, line = 0.4)
}
par(old_par)

## ----permutations-------------------------------------------------------------
## p-values for [NNS.dep]
set.seed(123)
x = seq(-5, 5, .1); y = x^2 + rnorm(length(x))

## ----perm1,fig.width=5,fig.height=3,fig.align = "center", results='hide', echo=FALSE----
NNS.part(x, y, Voronoi = TRUE, order = 3)

## ----permutattions_res,fig.width=5,fig.height=3,fig.align = "center"----------
NNS.dep(x, y, p.value = TRUE, print.map = TRUE)

## ----multi, warning=FALSE-----------------------------------------------------
set.seed(123)
x = rnorm(1000); y = rnorm(1000); z = rnorm(1000)
NNS.copula(cbind(x, y, z), plot = TRUE, independence.overlay = TRUE)

