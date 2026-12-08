# Quantization stress test: a RECONSTRUCTION of the experiment that exposed
# near-coincident endpoint regression points. The original experiment's code,
# seeds and partitions are not in either repository, so this script rebuilds
# its mechanism: predictors compressed to a grid (dyadic and non-dyadic
# steps), dimension reduction to one index X*, NNS.reg / NNS.stack Method 2
# fits that keep distinct X* values, and held-out scoring without clipping.
#
# Every boundary estimator is run through the installed package itself: the
# package's .nns_reg_boundary_slope is swapped for each variant, so partitions,
# folds, threshold selection and in-range predictions are otherwise identical.
#
# Usage: Rscript quantization_stress.R [n_seeds] [cores]
suppressPackageStartupMessages(library(NNS))
args <- commandArgs(TRUE)
n_seeds <- if (length(args) >= 1L) as.integer(args[1]) else 100L
cores <- if (length(args) >= 2L) as.integer(args[2]) else 2L
ns <- asNamespace("NNS")
corrected <- get(".nns_reg_boundary_slope", ns)
tolerance <- get(".nns_reg_boundary_tolerance", ns)

# --- Boundary estimators ------------------------------------------------------
# original: NNS 14.0-14.2, the single terminal segment, no guard.
original <- function(x, y, side = c("lower", "upper"), ...) {
  side <- match.arg(side)
  n <- length(x)
  if (n < 2L) return(0)
  if (side == "upper") (y[n] - y[n - 1L]) / (x[n] - x[n - 1L])
  else (y[2L] - y[1L]) / (x[2L] - x[1L])
}
# constant_safeguarded: the original rule, falling back to constant
# extrapolation (zero slope) when the terminal segment is not resolvable at the
# corrected estimator's tolerance or its slope is not finite.
constant_safeguarded <- function(x, y, side = c("lower", "upper"), ...) {
  side <- match.arg(side)
  n <- length(x)
  if (n < 2L) return(0)
  i <- if (side == "upper") n - 1L else 1L
  dx <- x[i + 1L] - x[i]
  dy <- y[i + 1L] - y[i]
  if (!is.finite(dx) || !is.finite(dy) || dx <= tolerance(x)) return(0)
  s <- dy / dx
  if (is.finite(s)) s else 0
}
# constant: flat extrapolation everywhere (reference only).
constant <- function(...) 0
# historical: NNS <= 13.0, the mean of the first / last two distinct
# derivative coefficients, with Inf -> 1 and NA -> 0.
historical <- function(x, y, side = c("lower", "upper"), ...) {
  side <- match.arg(side)
  n <- length(x)
  if (n < 2L) return(0)
  coef <- diff(y) / diff(x)
  coef[coef == Inf] <- 1
  coef[is.na(coef)] <- 0
  u <- unique(coef)
  if (side == "upper") mean(tail(u, 2)) else mean(head(u, 2))
}
estimators <- list(original = original, constant_safeguarded = constant_safeguarded,
                   historical = historical, constant = constant, corrected = corrected)
use_estimator <- function(name) {
  assignInNamespace(".nns_reg_boundary_slope", estimators[[name]], ns = "NNS")
}

# --- Data -----------------------------------------------------------------------
levels_L <- c(4, 8, 16, 5, 10, 20, 100, Inf)  # grid steps 1/L; Inf = uncompressed
quantize <- function(z, L) if (is.finite(L)) round(z * L) / L else z
dgps <- list(
  linear = function(Z) rowSums(Z),
  nonlinear = function(Z) Z[, 1] + 2 * Z[, 2]^2 + sin(2 * pi * Z[, 3]) + 0.5 * Z[, 4]
)
p <- 4L
N <- 300L
n_train <- 180L

models <- list(
  reg_equal_max = function(X, y, Xt) NNS.reg(X, y, point.est = Xt, dim.red.method = "equal",
                                             order = "max", plot = FALSE, ncores = 1)$Point.est,
  reg_equal_default = function(X, y, Xt) NNS.reg(X, y, point.est = Xt, dim.red.method = "equal",
                                                 plot = FALSE, ncores = 1)$Point.est,
  reg_cor_max = function(X, y, Xt) NNS.reg(X, y, point.est = Xt, dim.red.method = "cor",
                                           order = "max", plot = FALSE, ncores = 1)$Point.est,
  stack_m2_equal_max = function(X, y, Xt, seed) NNS.stack(X, y, IVs.test = Xt, method = 2,
                                                          order = "max", dim.red.method = "equal",
                                                          seed = seed, ncores = 1, status = FALSE)$stack,
  stack_m2_cor = function(X, y, Xt, seed) NNS.stack(X, y, IVs.test = Xt, method = 2,
                                                    dim.red.method = "cor", seed = seed,
                                                    ncores = 1, status = FALSE)$stack,
  stack_default = function(X, y, Xt, seed) NNS.stack(X, y, IVs.test = Xt, seed = seed,
                                                     ncores = 1, status = FALSE)$stack
)

# Boundary diagnostics of the univariate index fit: is the first or last
# regression segment shorter than the tolerance (a near-coincident pair)?
boundary_split <- function(X, y, method, order) {
  fit <- NNS.reg(X, y, dim.red.method = method, order = order, plot = FALSE, ncores = 1)
  rp <- fit$regression.points
  n <- nrow(rp)
  if (n < 2L) return(c(lower = FALSE, upper = FALSE))
  tol <- tolerance(rp$x)
  c(lower = (rp$x[2L] - rp$x[1L]) <= tol, upper = (rp$x[n] - rp$x[n - 1L]) <= tol)
}

run_seed <- function(seed) {
  out <- list()
  diag <- list()
  for (dgp in names(dgps)) {
    set.seed(seed)
    Z <- matrix(runif(N * p), N, p)
    y <- dgps[[dgp]](Z) + rnorm(N, sd = 0.25)
    train <- sort(sample.int(N, n_train))
    test <- setdiff(seq_len(N), train)
    for (L in levels_L) {
      X <- quantize(Z, L)
      colnames(X) <- paste0("x", seq_len(p))
      Xtr <- X[train, , drop = FALSE]
      Xte <- X[test, , drop = FALSE]
      ytr <- y[train]
      yte <- y[test]
      key <- list(seed = seed, dgp = dgp, L = L)
      use_estimator("corrected")
      for (cfg in list(c("equal", "max"), c("equal", "default"), c("cor", "max"))) {
        s <- boundary_split(Xtr, ytr, cfg[1], if (cfg[2] == "max") "max" else NULL)
        diag[[length(diag) + 1L]] <- data.frame(key, model = paste0("reg_", cfg[1], "_", cfg[2]),
                                                lower_split = s[["lower"]], upper_split = s[["upper"]])
      }
      base <- list(lm = as.numeric(stats::predict(stats::lm(ytr ~ ., data = data.frame(Xtr)),
                                                  newdata = data.frame(Xte))),
                   mean = rep(mean(ytr), length(test)))
      for (m in names(base)) {
        out[[length(out) + 1L]] <- data.frame(key, model = m, estimator = "none", row = test,
                                              pred = base[[m]], y = yte, yrange = diff(range(ytr)),
                                              ymax = max(abs(ytr)))
      }
      for (est in names(estimators)) {
        use_estimator(est)
        for (m in names(models)) {
          f <- models[[m]]
          pred <- tryCatch(
            if (startsWith(m, "stack")) f(Xtr, ytr, Xte, seed) else f(Xtr, ytr, Xte),
            error = function(e) rep(NA_real_, length(test)))
          out[[length(out) + 1L]] <- data.frame(key, model = m, estimator = est, row = test,
                                                pred = as.numeric(pred), y = yte,
                                                yrange = diff(range(ytr)), ymax = max(abs(ytr)))
        }
      }
      use_estimator("corrected")
    }
  }
  list(pred = do.call(rbind, out), diag = do.call(rbind, diag))
}

t0 <- Sys.time()
res <- parallel::mclapply(seq_len(n_seeds), run_seed, mc.cores = cores)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("seeds failed: ", paste(which(bad), collapse = ", "))
pred <- do.call(rbind, lapply(res, `[[`, "pred"))
diag <- do.call(rbind, lapply(res, `[[`, "diag"))
saveRDS(list(pred = pred, diag = diag, levels = levels_L, n_seeds = n_seeds,
             p = p, N = N, n_train = n_train, R = R.version.string,
             nns = as.character(packageVersion("NNS"))),
        "quantization_stress.rds")
cat("done in", format(Sys.time() - t0), "rows", nrow(pred), "\n")
