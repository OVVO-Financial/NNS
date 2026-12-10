# ==============================================================================
# One-Off Efficacy Benchmark: NNS Chained-Equations Multiple Imputation vs. MICE
# Tests: Multivariate MAR, Nonlinearity + Interaction, Heteroscedastic Skewed
#        Noise, Irrelevant Predictors, Rubin's Rules Coverage & Conditional CRPS
# ==============================================================================
# Design, results and interpretation: NNS_FCS_MI_vs_MICE_benchmark.md

suppressPackageStartupMessages({
  library(MASS)
  library(mice)
  library(NNS)
  library(ranger)
  library(rpart)
})

# ---- Configuration -----------------------------------------------------------
FAST_TEST  <- FALSE                 # Set TRUE for ~1 min smoke test
SEED       <- 2026L
N_ROWS     <- 450L
N_REPS     <- if (FAST_TEST) 5L else 30L
M_IMP      <- if (FAST_TEST) 5L else 10L
K_RES      <- 20L                   # Local residual neighborhood size
CV_FOLDS   <- 5L                    # Outer folds for out-of-fold residuals

# True population estimands for the DGP below (rho = 0.35):
#   E[Y]        = 1.0 + 0.75 * Cov(x1, x2) = 1.0 + 0.75 * 0.35 = 1.2625
#   beta(x1:x2) = 0.75
#   beta(x3^2)  = 0.45
RHO        <- 0.35
TRUE_INT   <- 0.75
TRUE_QUAD  <- 0.45
TRUE_MEAN  <- 1.0 + TRUE_INT * RHO

# ---- 1. Complex Data & Multivariate Non-Monotone MAR Generator ---------------
generate_dataset <- function(n, seed) {
  set.seed(seed)
  S <- matrix(RHO, 3L, 3L)
  diag(S) <- 1
  X_sig <- MASS::mvrnorm(n, mu = rep(0, 3L), Sigma = S)
  colnames(X_sig) <- c("x1", "x2", "x3")
  
  # Heteroscedastic, right-skewed zero-mean noise
  eta <- (stats::rchisq(n, df = 3) - 3) / sqrt(6)
  eps <- (0.25 + 0.30 * abs(X_sig[, "x1"])) * eta
  
  y_sig <- 1.0 + 0.6 * X_sig[, "x1"] - 0.5 * X_sig[, "x2"] + 0.4 * X_sig[, "x3"] +
    TRUE_INT * X_sig[, "x1"] * X_sig[, "x2"] +
    TRUE_QUAD * (X_sig[, "x3"]^2 - 1)
  y <- y_sig + eps
  
  # Always-observed auxiliary variable + 3 irrelevant noise predictors
  aux <- 0.6 * (y - TRUE_MEAN) + 0.5 * X_sig[, "x2"] + stats::rnorm(n, 0, 0.6)
  Z_noise <- matrix(stats::rnorm(n * 3L), n, 3L,
                    dimnames = list(NULL, c("z1", "z2", "z3")))
  
  df_full <- data.frame(X_sig, aux = aux, Z_noise, y = y)
  
  # Strict multivariate non-monotone MAR (disjoint blocks -> exact MAR):
  #   Block A: y missing depending on always-observed (aux, x1)
  #   Block B: x2 missing (only when y observed) depending on observed (y, x3)
  repeat {
    p_y     <- stats::plogis(-1.45 + 0.85 * aux - 0.45 * X_sig[, "x1"]^2)
    miss_y  <- stats::rbinom(n, 1L, p_y) == 1L
    p_x2    <- stats::plogis(-1.45 + 0.75 * (y - TRUE_MEAN) + 0.45 * X_sig[, "x3"])
    miss_x2 <- (!miss_y) & (stats::rbinom(n, 1L, p_x2) == 1L)
    if (sum(miss_y) >= 20L && sum(miss_x2) >= 20L) break
  }
  
  df_mis <- df_full
  df_mis$y[miss_y]   <- NA_real_
  df_mis$x2[miss_x2] <- NA_real_
  
  list(full = df_full, mis = df_mis, miss_y = miss_y, miss_x2 = miss_x2)
}

# ---- 2. Pairwise NNS.dep Screening, Soft Weighted Distance & Degree-0 Law ----
nns_dep_screen_pairwise <- function(df_mis, target_col, n_perm = 12L, seed = 1L) {
  set.seed(seed)
  preds <- setdiff(names(df_mis), target_col)
  p     <- length(preds)
  y_all <- df_mis[[target_col]]
  
  deps <- vapply(preds, function(col) {
    x_all <- df_mis[[col]]
    ok    <- !is.na(x_all) & !is.na(y_all)
    if (sum(ok) < 10L || stats::sd(x_all[ok]) < 1e-12) return(0)
    as.numeric(NNS::NNS.dep(x_all[ok], y_all[ok], print.map = FALSE)$Dependence)[1L]
  }, numeric(1L))
  deps[!is.finite(deps)] <- 0
  
  # Fast permutation null cutoff on pairwise-complete rows
  null_deps <- vapply(seq_len(n_perm), function(b) {
    col   <- preds[((b - 1L) %% p) + 1L]
    x_all <- df_mis[[col]]
    ok    <- !is.na(x_all) & !is.na(y_all)
    if (sum(ok) < 10L) return(0)
    as.numeric(NNS::NNS.dep(x_all[ok], sample(y_all[ok]), print.map = FALSE)$Dependence)[1L]
  }, numeric(1L))
  cutoff <- as.numeric(stats::quantile(null_deps, probs = 0.90, na.rm = TRUE))
  
  keep <- which(deps > cutoff)
  if (length(keep) < 2L) keep <- order(deps, decreasing = TRUE)[seq_len(min(2L, p))]
  
  # Mild sqrt weighting preserves multivariate geometry so strong aux vars
  # do not crowd out curved predictors like x3
  w <- sqrt(pmax(deps[keep], 1e-4))
  list(cols = preds[keep], weights = w / sum(w), deps = deps)
}

weighted_neighbors <- function(x_train, x_test, weights, k) {
  x_train <- as.matrix(x_train)
  x_test  <- as.matrix(x_test)
  ranges  <- apply(x_train, 2L, function(v) diff(range(v)))
  active  <- is.finite(ranges) & ranges > 0
  w_act   <- weights[active]
  w_act   <- w_act / sum(w_act)
  k       <- min(k, nrow(x_train))
  
  lapply(seq_len(nrow(x_test)), function(i) {
    zz <- sweep(x_train[, active, drop = FALSE], 2L, x_test[i, active], "-")
    zz <- sweep(zz, 2L, ranges[active], "/")
    d  <- as.numeric((abs(zz) + zz^2) %*% w_act)
    order(d, seq_along(d))[seq_len(k)]
  })
}

# Exact degree-0 empirical frequency inverse via NNS::LPM.ratio & NNS::LPM.VaR
lpm_freq_draw <- function(pool, u) {
  ordered <- sort(as.numeric(pool))
  k <- length(ordered)
  if (k == 1L || ordered[1L] == ordered[k]) return(ordered[1L])
  cdf <- as.numeric(NNS::LPM.ratio(degree = 0, target = ordered, variable = ordered))
  cdf[k] <- 1
  j <- which(cdf >= u)[1L]
  knot <- (j - 1) / (k - 1)
  as.numeric(NNS::LPM.VaR(percentile = knot, degree = 0, x = ordered))
}

stack_fit <- function(x_train, y_train, x_test, seed) {
  fit <- NNS::NNS.stack(
    IVs.train = x_train, DV.train = y_train, IVs.test = x_test,
    type = "REG", method = c(1L, 2L), stack = FALSE,
    order = NULL, dim.red.method = "NNS.dep", folds = 5L, CV.size = NULL,
    obj.fn = expression(sum((predicted - actual)^2)),
    objective = "min", status = FALSE, ncores = 1L, seed = seed
  )
  as.numeric(fit$stack)
}

# ---- 3. Patched NNS Chained-Equations MI (Subsample OOB + Multi-Sweep FCS) ---
nns_fcs_mi <- function(df_mis, m = M_IMP, seed = 1L,
                       n_sweeps = 3L, k_res = 15L, sub_frac = 0.632) {
  all_cols <- names(df_mis)
  inc_cols <- all_cols[colSums(is.na(df_mis)) > 0L]
  
  # Pairwise NNS.dep screening once per incomplete variable (no pre-fill bias)
  screen_info <- lapply(seq_along(inc_cols), function(idx) {
    v <- inc_cols[idx]
    scr <- nns_dep_screen_pairwise(df_mis, v, seed = seed + 101L * idx)
    list(miss = is.na(df_mis[[v]]), sel_cols = scr$cols, weights = scr$weights)
  })
  names(screen_info) <- inc_cols
  
  completed <- vector("list", m)
  for (j in seq_len(m)) {
    # Stochastic initialization (mice-style random draw from observed values)
    set.seed(seed + 10000L * j)
    dat_j <- df_mis
    for (v in inc_cols) {
      miss <- screen_info[[v]]$miss
      dat_j[[v]][miss] <- sample(df_mis[[v]][!miss], sum(miss), replace = TRUE)
    }
    
    # Sequential FCS sweeps: fast stochastic NNS.reg burn-in -> final NNS.stack
    for (sw in seq_len(n_sweeps)) {
      for (v_idx in seq_along(inc_cols)) {
        v     <- inc_cols[v_idx]
        sv    <- screen_info[[v]]
        miss  <- sv$miss
        x_obs <- as.matrix(dat_j[!miss, sv$sel_cols, drop = FALSE])
        y_obs <- df_mis[[v]][!miss]
        x_mis <- as.matrix(dat_j[miss,  sv$sel_cols, drop = FALSE])
        
        n_obs <- nrow(x_obs)
        n_sub <- max(10L, min(n_obs - 5L, as.integer(round(sub_frac * n_obs))))
        step_seed <- seed + 10000L * j + 1000L * sw + 37L * v_idx
        set.seed(step_seed)
        
        # Unique-row subsample (no duplicate-row CV leakage, no double smoothing)
        sub_idx <- sort(sample.int(n_obs, n_sub, replace = FALSE))
        oob_idx <- setdiff(seq_len(n_obs), sub_idx)
        
        x_sub <- x_obs[sub_idx, , drop = FALSE]
        y_sub <- y_obs[sub_idx]
        x_oob <- x_obs[oob_idx, , drop = FALSE]
        x_all_test <- rbind(x_oob, x_mis)
        
        if (sw < n_sweeps) {
          preds_all <- as.numeric(NNS::NNS.reg(
            x = x_sub, y = y_sub, point.est = x_all_test,
            plot = FALSE, ncores = 1L
          )$Point.est)
        } else {
          preds_all <- stack_fit(x_sub, y_sub, x_all_test, seed = step_seed + 7L)
        }
        
        n_oob   <- length(oob_idx)
        mu_oob  <- preds_all[seq_len(n_oob)]
        mu_mis  <- preds_all[-seq_len(n_oob)]
        oob_res <- y_obs[oob_idx] - mu_oob
        
        # Draw uncentered local OOB residuals via exact degree-0 LPM law
        mis_nb <- weighted_neighbors(x_oob, x_mis, sv$weights, k = k_res)
        u_mis  <- stats::runif(nrow(x_mis))
        e_mis  <- vapply(seq_len(nrow(x_mis)), function(i) {
          lpm_freq_draw(oob_res[mis_nb[[i]]], u_mis[i])
        }, numeric(1L))
        
        dat_j[[v]][miss] <- mu_mis + e_mis
      }
    }
    completed[[j]] <- dat_j
  }
  completed
}

# ---- 4. Analysis Model (HC2 Robust SEs), Rubin's Rules & Fair CRPS -----------
analysis_fit <- function(dat) {
  fit <- stats::lm(y ~ x1 + x2 + x3 + I(x3^2) + x1:x2, data = dat)
  X   <- stats::model.matrix(fit)
  e   <- stats::residuals(fit)
  h   <- pmin(stats::hatvalues(fit), 0.99)
  XtX_inv <- summary(fit)$cov.unscaled
  V_hc2   <- XtX_inv %*% crossprod(X * (e / sqrt(1 - h))) %*% XtX_inv
  cf <- stats::coef(fit)
  
  c(q_int  = unname(cf["x1:x2"]),   u_int  = unname(V_hc2["x1:x2", "x1:x2"]),
    q_quad = unname(cf["I(x3^2)"]), u_quad = unname(V_hc2["I(x3^2)", "I(x3^2)"]),
    q_mean = mean(dat$y),           u_mean = stats::var(dat$y) / nrow(dat))
}

rubin_pool <- function(q, u, df_com) {
  M    <- length(q)
  qbar <- mean(q)
  ubar <- mean(u)
  b    <- if (M > 1L) stats::var(q) else 0
  tvar <- ubar + (1 + 1 / M) * b
  if (b <= 0) return(c(est = qbar, se = sqrt(tvar), df = df_com))
  lam    <- (1 + 1 / M) * b / tvar
  df_old <- (M - 1) / lam^2
  df_obs <- (df_com + 1) / (df_com + 3) * df_com * (1 - lam)
  c(est = qbar, se = sqrt(tvar), df = df_old * df_obs / (df_old + df_obs))
}

fair_crps_ens <- function(draws_mat, truth_vec) {
  m <- ncol(draws_mat)
  mean(vapply(seq_along(truth_vec), function(i) {
    a <- sort(draws_mat[i, ])
    pair_sum <- sum((2 * seq_len(m) - m - 1) * a)
    mean(abs(a - truth_vec[i])) - pair_sum / (m * (m - 1))
  }, numeric(1L)))
}

pool_mi_list <- function(comp_list, df_full, miss_y, method_name, rep_id) {
  n_all  <- nrow(df_full)
  df_reg <- n_all - 6L
  fits   <- vapply(comp_list, analysis_fit, numeric(6L))
  
  p_int  <- rubin_pool(fits["q_int", ],  fits["u_int", ],  df_reg)
  p_quad <- rubin_pool(fits["q_quad", ], fits["u_quad", ], df_reg)
  p_mean <- rubin_pool(fits["q_mean", ], fits["u_mean", ], n_all - 1L)
  
  # Fair ensemble CRPS on missing y cells
  y_draws <- do.call(cbind, lapply(comp_list, function(d) d$y[miss_y]))
  crps_y  <- fair_crps_ens(y_draws, df_full$y[miss_y])
  
  data.frame(
    rep      = rep_id,
    method   = method_name,
    estimand = c("Interaction (x1:x2)", "Quadratic (x3^2)", "Mean of Y"),
    est      = c(p_int["est"],  p_quad["est"],  p_mean["est"]),
    se       = c(p_int["se"],   p_quad["se"],   p_mean["se"]),
    df       = c(p_int["df"],   p_quad["df"],   p_mean["df"]),
    truth    = c(TRUE_INT, TRUE_QUAD, TRUE_MEAN),
    crps_y   = crps_y,
    stringsAsFactors = FALSE
  )
}

# ---- 5. Run Repeated-Dataset Simulation --------------------------------------
cat(sprintf("Running %d independent datasets (n = %d, m = %d imputations)...\n",
            N_REPS, N_ROWS, M_IMP))
t0 <- proc.time()
all_rows <- vector("list", N_REPS)

for (r in seq_len(N_REPS)) {
  sim    <- generate_dataset(N_ROWS, seed = SEED + 1000L * r)
  df_f   <- sim$full
  df_m   <- sim$mis
  miss_y <- sim$miss_y
  
  # Reference 1: Complete data (oracle)
  f_com <- analysis_fit(df_f)
  row_com <- data.frame(
    rep = r, method = "Complete data",
    estimand = c("Interaction (x1:x2)", "Quadratic (x3^2)", "Mean of Y"),
    est = c(f_com["q_int"], f_com["q_quad"], f_com["q_mean"]),
    se  = sqrt(c(f_com["u_int"], f_com["u_quad"], f_com["u_mean"])),
    df  = c(N_ROWS - 6L, N_ROWS - 6L, N_ROWS - 1L),
    truth = c(TRUE_INT, TRUE_QUAD, TRUE_MEAN),
    crps_y = NA_real_, stringsAsFactors = FALSE
  )
  
  # Reference 2: Complete cases (shows MAR bias without MI)
  df_cc <- stats::na.omit(df_m)
  f_cc  <- analysis_fit(df_cc)
  row_cc <- data.frame(
    rep = r, method = "Complete cases",
    estimand = c("Interaction (x1:x2)", "Quadratic (x3^2)", "Mean of Y"),
    est = c(f_cc["q_int"], f_cc["q_quad"], f_cc["q_mean"]),
    se  = sqrt(c(f_cc["u_int"], f_cc["u_quad"], f_cc["u_mean"])),
    df  = c(nrow(df_cc) - 6L, nrow(df_cc) - 6L, nrow(df_cc) - 1L),
    truth = c(TRUE_INT, TRUE_QUAD, TRUE_MEAN),
    crps_y = NA_real_, stringsAsFactors = FALSE
  )
  
  # MICE competitors: PMM, CART, Random Forest (default raw predictors)
  run_mice <- function(meth, key) {
    imp <- suppressWarnings(
      mice::mice(df_m, m = M_IMP, maxit = 5L, method = meth,
                 seed = SEED + 10000L * r + key, printFlag = FALSE)
    )
    lapply(seq_len(M_IMP), function(j) mice::complete(imp, j))
  }
  res_pmm  <- pool_mi_list(run_mice("pmm",  1L), df_f, miss_y, "MICE PMM",  r)
  res_cart <- pool_mi_list(run_mice("cart", 2L), df_f, miss_y, "MICE CART", r)
  res_rf   <- pool_mi_list(run_mice("rf",   3L), df_f, miss_y, "MICE RF",   r)
  
  # NNS Chained-Equations Multiple Imputation
  nns_list <- nns_fcs_mi(df_m, m = M_IMP, seed = SEED + 50000L * r)
  res_nns  <- pool_mi_list(nns_list, df_f, miss_y, "NNS FCS-MI", r)
  
  all_rows[[r]] <- rbind(row_com, row_cc, res_pmm, res_cart, res_rf, res_nns)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  cat(sprintf("  Completed rep %2d/%d (elapsed: %.1fs)\n", r, N_REPS, elapsed))
}

# ---- 6. Summarize Bias, RMSE, 95% CI Coverage & Missing-Y CRPS ---------------
res_df <- do.call(rbind, all_rows)
tq <- stats::qt(0.975, df = res_df$df)
res_df$lower   <- res_df$est - tq * res_df$se
res_df$upper   <- res_df$est + tq * res_df$se
res_df$covered <- res_df$lower <= res_df$truth & res_df$truth <= res_df$upper

method_levels <- c("Complete data", "Complete cases",
                   "MICE PMM", "MICE CART", "MICE RF", "NNS FCS-MI")

cat("\n==============================================================================\n")
cat(sprintf("MULTIPLE IMPUTATION RESULTS (%d independent datasets, nominal 95%% CI)\n",
            N_REPS))
cat("==============================================================================\n")

for (est_name in c("Interaction (x1:x2)", "Quadratic (x3^2)", "Mean of Y")) {
  sub <- res_df[res_df$estimand == est_name, ]
  tab <- do.call(rbind, lapply(method_levels, function(m) {
    a <- sub[sub$method == m, ]
    data.frame(
      Method     = m,
      Bias       = round(mean(a$est - a$truth), 4),
      RelBiasPct = round(100 * mean(a$est - a$truth) / a$truth[1L], 1),
      RMSE       = round(sqrt(mean((a$est - a$truth)^2)), 4),
      Cov95      = round(mean(a$covered), 3),
      CI_Width   = round(mean(a$upper - a$lower), 4),
      stringsAsFactors = FALSE
    )
  }))
  cat(sprintf("\n--- Estimand: %s (true = %.4f) ---\n", est_name, sub$truth[1L]))
  print(tab, row.names = FALSE)
}

# Paired CRPS comparison on missing Y cells across independent datasets
crps_sub <- res_df[res_df$estimand == "Mean of Y" & !is.na(res_df$crps_y), ]
cat("\n--- Missing-Y Predictive Distribution CRPS (lower is better) ---\n")
crps_tab <- do.call(rbind, lapply(c("MICE PMM", "MICE CART", "MICE RF", "NNS FCS-MI"), function(m) {
  a <- crps_sub[crps_sub$method == m, ]
  b <- crps_sub[crps_sub$method == "NNS FCS-MI", ]
  mrg <- merge(b[, c("rep", "crps_y")], a[, c("rep", "crps_y")], by = "rep")
  diff <- mrg$crps_y.x - mrg$crps_y.y
  hw   <- if (length(diff) > 1L && stats::sd(diff) > 0) {
    stats::qt(0.975, length(diff) - 1L) * stats::sd(diff) / sqrt(length(diff))
  } else 0
  data.frame(
    Method         = m,
    Mean_CRPS      = round(mean(a$crps_y), 4),
    NNS_minus_Comp = if (m == "NNS FCS-MI") "0.0000" else sprintf("%+.4f +/- %.4f", mean(diff), hw),
    stringsAsFactors = FALSE
  )
}))
print(crps_tab, row.names = FALSE)
