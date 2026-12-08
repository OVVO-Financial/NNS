# Checks that the rule swap used by quantization_stress.R is faithful: with the
# original single-segment rule swapped into this branch's package, every model
# call must reproduce the unmodified NNS 14.2 package bit for bit.
#
#   R_LIBS=<library with NNS 14.2> Rscript validate_rule_swap.R base
#   R_LIBS=<library with this branch> Rscript validate_rule_swap.R swap
#   Rscript -e 'identical(readRDS("validate_base.rds"), readRDS("validate_swap.rds"))'
suppressPackageStartupMessages(library(NNS))
mode <- commandArgs(TRUE)[1]
ns <- asNamespace("NNS")
if (mode == "swap") {
  original <- function(x, y, side = c("lower", "upper"), ...) {
    side <- match.arg(side); n <- length(x)
    if (n < 2L) return(0)
    if (side == "upper") (y[n] - y[n - 1L]) / (x[n] - x[n - 1L]) else (y[2L] - y[1L]) / (x[2L] - x[1L])
  }
  assignInNamespace(".nns_reg_boundary_slope", original, ns = "NNS")
}
out <- list()
for (seed in 1:6) for (L in c(5, 10, Inf)) {
  set.seed(seed); N <- 300; p <- 4
  Z <- matrix(runif(N * p), N, p); y <- rowSums(Z) + rnorm(N, sd = .25)
  tr <- sort(sample.int(N, 180)); te <- setdiff(seq_len(N), tr)
  X <- if (is.finite(L)) round(Z * L) / L else Z; colnames(X) <- paste0("x", 1:p)
  # Corner rows push X* beyond the training range.
  Xte <- rbind(X[te, ], rep(1, p), rep(0, p))
  f1 <- NNS.reg(X[tr, ], y[tr], point.est = Xte, dim.red.method = "equal", order = "max", plot = FALSE, ncores = 1)$Point.est
  f2 <- NNS.reg(X[tr, ], y[tr], point.est = Xte, dim.red.method = "cor", plot = FALSE, ncores = 1)$Point.est
  s1 <- NNS.stack(X[tr, ], y[tr], IVs.test = Xte, method = 2, order = "max", dim.red.method = "equal", seed = seed, ncores = 1, status = FALSE)
  s2 <- NNS.stack(X[tr, ], y[tr], IVs.test = Xte, seed = seed, ncores = 1, status = FALSE)
  x1 <- X[tr, 1]
  f3 <- NNS.reg(x1, y[tr], point.est = c(-1, 0.5, 2), plot = FALSE, ncores = 1)$Point.est
  out[[length(out) + 1]] <- list(f1 = f1, f2 = f2, s1 = s1$stack, s1o = s1$OBJfn.dim.red,
                                 s2 = s2$stack, s2o = c(s2$OBJfn.reg, s2$OBJfn.dim.red), f3 = f3)
}
saveRDS(out, paste0("validate_", mode, ".rds"))
