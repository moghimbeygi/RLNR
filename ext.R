# ============================================================================
# Add-on to robust_shape_regression.R:
#  (a) kernel-weighted coordinatewise MEDIAN pilot ("robust_med") in the
#      full pipeline (same alignment, biweight, refit, bandwidth rule);
#  (b) full-pipeline missingness mechanisms: MCAR, MAR (time), MAR (through
#      another landmark's outlier status), MNAR (norm), MNAR (signed).
# Base R only. source("robust_shape_regression.R") first.
# ============================================================================
weighted_median <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= 0.5 - 1e-12)[1]]
}

nw_predict_shape_med <- function(t0, times, X_list, w_list, h, exclude = NULL) {
  k <- nrow(X_list[[1]]); p <- ncol(X_list[[1]])
  idx <- seq_along(times)
  if (!is.null(exclude)) idx <- setdiff(idx, exclude)
  Kv <- gaussian_kernel(t0 - times[idx], h)
  pred <- matrix(NA_real_, k, p)
  for (l in seq_len(k)) {
    ww <- numeric(0); xs <- matrix(0, 0, p)
    for (j in seq_along(idx)) {
      i <- idx[j]; wi <- w_list[[i]][l]; xi <- X_list[[i]][l, ]
      if (wi > 0 && Kv[j] > 0 && all(is.finite(xi))) {
        ww <- c(ww, wi * Kv[j]); xs <- rbind(xs, xi)
      }
    }
    if (length(ww) > 0 && sum(ww) > 1e-10)
      for (cc in seq_len(p)) pred[l, cc] <- weighted_median(xs[, cc], ww)
  }
  pred
}

# identical to fit_shape_model() except for the pilot smoother
fit_shape_model2 <- function(times, X_raw, delta_list, robust = TRUE,
                             c_tukey = 4.685, h_pilot = NULL, pilot = "mean") {
  n <- length(times); k <- nrow(X_raw[[1]])
  if (is.null(h_pilot)) h_pilot <- diff(range(times)) / 6
  gpa0 <- weighted_gpa(X_raw, delta_list)
  Xtilde0 <- gpa0$aligned
  if (!robust) return(list(Xtilde = Xtilde0, weights = delta_list, mu = gpa0$mu, sigma_hat = NA))
  pf <- if (pilot == "median") nw_predict_shape_med else nw_predict_shape
  pil <- lapply(seq_len(n), function(i) pf(times[i], times, Xtilde0, delta_list, h_pilot, exclude = i))
  resid_list <- vector("list", n); all_r <- numeric(0)
  for (i in seq_len(n)) {
    e <- Xtilde0[[i]] - pil[[i]]
    r <- sqrt(rowSums(e^2)); r[delta_list[[i]] == 0] <- NA
    resid_list[[i]] <- r; all_r <- c(all_r, r[!is.na(r)])
  }
  p_dim <- ncol(X_raw[[1]])
  sigma_hat <- stats::median(all_r, na.rm = TRUE) / sqrt(stats::qchisq(0.5, df = p_dim))
  if (!is.finite(sigma_hat) || sigma_hat <= 0) sigma_hat <- 1e-6
  u_list <- lapply(seq_len(n), function(i) {
    r <- resid_list[[i]]; u <- rep(0, k); ok <- !is.na(r)
    z <- r[ok] / (c_tukey * sigma_hat); uu <- (1 - z^2)^2; uu[abs(z) > 1] <- 0
    u[ok] <- uu; u })
  w_list <- Map(function(d, u) d * u, delta_list, u_list)
  gpa1 <- weighted_gpa(X_raw, w_list)
  list(Xtilde = gpa1$aligned, weights = w_list, mu = gpa1$mu, sigma_hat = sigma_hat)
}

run_method_once2 <- function(times, X_raw, delta_list, X_true, method,
                             h_grid = seq(0.02, 0.45, by = 0.03)) {
  n <- length(times)
  if (method == "naive") {
    X_used <- mean_impute(X_raw, delta_list)
    du <- replicate(n, rep(1, nrow(X_raw[[1]])), simplify = FALSE)
    fitted <- fit_shape_model2(times, X_used, du, robust = FALSE)
  } else if (method == "aware") fitted <- fit_shape_model2(times, X_raw, delta_list, robust = FALSE)
  else if (method == "robust") fitted <- fit_shape_model2(times, X_raw, delta_list, robust = TRUE, pilot = "mean")
  else if (method == "robust_med") fitted <- fit_shape_model2(times, X_raw, delta_list, robust = TRUE, pilot = "median")
  else stop("unknown method")
  Xtilde <- fitted$Xtilde; W <- fitted$weights
  best_h <- h_grid[1]; best_err <- Inf
  for (h in h_grid) {
    errs <- numeric(0)
    for (i in seq_len(n)) {
      p_i <- nw_predict_shape(times[i], times, Xtilde, W, h, exclude = i)
      wl <- W[[i]]
      if (!anyNA(p_i) && sum(wl) > 1e-8) errs <- c(errs, sum(wl * rowSums((p_i - Xtilde[[i]])^2)) / sum(wl))
    }
    if (length(errs) > 0) { err <- stats::median(errs); if (err < best_err) { best_err <- err; best_h <- h } }
  }
  preds <- lapply(seq_len(n), function(i) nw_predict_shape(times[i], times, Xtilde, W, best_h, exclude = i))
  eval_scenario(preds, X_true, Reduce(`+`, X_true) / n)
}

# Contamination with a chosen missingness mechanism. Outliers are drawn as
# in contaminate(); missingness may then depend on t, on another landmark's
# outlier status, or on the landmark's own deviation xi = X_cont - X_true.
contaminate_mech <- function(X_true, X_noisy, times, outlier_prob = 0.08, outlier_sd = 3,
                             mech = "MCAR") {
  n <- length(X_noisy); k <- nrow(X_noisy[[1]]); p <- ncol(X_noisy[[1]])
  X_out <- X_noisy
  is_out <- matrix(FALSE, n, k)
  for (i in seq_len(n)) for (l in seq_len(k))
    if (runif(1) < outlier_prob) { X_out[[i]][l, ] <- X_out[[i]][l, ] + rnorm(p, 0, outlier_sd); is_out[i, l] <- TRUE }
  delta <- replicate(n, rep(1, k), simplify = FALSE)
  for (i in seq_len(n)) for (l in seq_len(k)) {
    xi <- X_out[[i]][l, ] - X_true[[i]][l, ]
    pm <- switch(mech,
      None = 0,
      MCAR = 0.15,
      MAR_time = 0.05 + 0.2 * times[i],
      MAR_other = if (is_out[i, ((l - 2) %% k) + 1]) 0.60 else 0.05,
      MNAR_norm = if (sqrt(sum(xi^2)) > 0.06) 0.35 else 0.05,
      MNAR_signed = 0.30 * (1 + tanh(xi[1] / 0.05)) / 2,
      stop("unknown mech"))
    if (runif(1) < pm) delta[[i]][l] <- 0
  }
  list(X = X_out, delta = delta, miss_rate = mean(unlist(lapply(delta, function(d) 1 - d))))
}
