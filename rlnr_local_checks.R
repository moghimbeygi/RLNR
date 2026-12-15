# ============================================================================
# rlnr_local_checks.R  --  single-landmark ("local model") checks, base R only
# Section 4.3 / Appendix C of the paper.
#   Y_i = mu(t_i) + xi_i in R^2, mu(t) = (t + 0.3 t^2, 0.5 sin(pi t)),
#   xi_i = eps_i (+ zeta_i * Delta_i), eps_i ~ N(0, 0.05^2 I), alignment known (H5).
# Estimators at each evaluation time t in [0.2, 0.8]:
#   aware        : delta-weighted Nadaraya-Watson (no robustness weight)
#   robust_mean  : two-pass, leave-one-out kernel-MEAN pilot
#   robust_med   : two-pass, leave-one-out kernel-weighted coordinatewise MEDIAN pilot
# All: Gaussian kernel, h = 0.25 n^(-1/5), Tukey biweight c = 4.685,
# chi-calibrated scale median(r)/sqrt(qchisq(.5, 2)) (Eq. (7)).
# Outputs: CSV files (see bottom) and LaTeX table bodies (local_tables.tex).
# Usage:  Rscript rlnr_local_checks.R        (about 20-30 minutes, one core)
# ============================================================================
c_tukey <- 4.685
mp <- sqrt(qchisq(0.5, 2))
mu_fun <- function(t) cbind(t + 0.3 * t^2, 0.5 * sin(pi * t))
biweight <- function(r, s) { z <- r / (c_tukey * s); ifelse(z <= 1, (1 - z^2)^2, 0) }
gk <- function(a, b, h) exp(-0.5 * (outer(a, b, "-") / h)^2)

# leave-one-out kernel-weighted coordinatewise median; Ki: n x n weights (diag 0)
loo_median <- function(Y, Ki) {
  n <- nrow(Y); out <- matrix(NA_real_, n, 2)
  for (j in 1:2) {
    o <- order(Y[, j]); cs <- t(apply(Ki[, o, drop = FALSE], 1, cumsum))
    idx <- rowSums(cs < 0.5 * cs[, n]) + 1L
    out[, j] <- Y[o, j][pmin(idx, n)]
  }
  out
}

# one replicate; returns list(estimator -> (n_eval x 2) error matrix)
one_rep <- function(n, contam = "none", miss = "None", h0 = NULL,
                    pi_c = 0.08, m_shift = NULL, sd_shift = NULL) {
  t <- seq(0, 1, length.out = n); h <- 0.25 * n^(-1/5)
  if (is.null(h0)) h0 <- h
  eps <- matrix(rnorm(2 * n, 0, 0.05), n, 2); xi <- eps
  if (contam != "none") {
    z <- runif(n) < pi_c
    shift <- switch(contam,
      sym   = matrix(rnorm(2 * n, 0, 3), n, 2),
      onesided = cbind(rnorm(n, 3, 1), rnorm(n, 3, 1)),
      nc    = cbind(rnorm(n, m_shift, 0.3), rnorm(n, m_shift, 0.3)))   # non-centred, Appendix C
    xi <- xi + z * shift
  }
  pm <- switch(miss,
    None = rep(0, n), MCAR = rep(0.15, n), MAR_time = 0.05 + 0.3 * t,
    MNAR_signed = 0.05 + 0.45 * (1 + tanh(eps[, 1] / 0.05)) / 2,
    MNAR_norm = ifelse(sqrt(rowSums(eps^2)) > 0.06, 0.35, 0.05))
  d <- as.numeric(runif(n) >= pm)
  Y <- mu_fun(t) + xi
  tt <- seq(0.2, 0.8, length.out = 61); tr <- mu_fun(tt)
  Kt <- gk(tt, t, h) * rep(d, each = length(tt))
  est <- list(aware = (Kt %*% Y) / rowSums(Kt))
  Ki <- gk(t, t, h0) * rep(d, each = n); diag(Ki) <- 0
  pil_mean <- (Ki %*% Y) / rowSums(Ki)
  pil_med  <- loo_median(Y, Ki)
  for (nm in c("robust_mean", "robust_med")) {
    P <- if (nm == "robust_mean") pil_mean else pil_med
    r <- sqrt(rowSums((Y - P)^2)); s <- median(r[d == 1]) / mp
    u <- biweight(r, s) * d
    Kw <- gk(tt, t, h) * rep(u, each = length(tt))
    est[[nm]] <- (Kw %*% Y) / rowSums(Kw)
  }
  lapply(est, function(e) e - tr)
}

cell <- function(n, reps, ...) {
  meths <- c("aware", "robust_mean", "robust_med")
  B <- R <- matrix(NA_real_, reps, 3, dimnames = list(NULL, meths))
  for (r in seq_len(reps)) {
    e <- one_rep(n, ...)
    for (m in meths) { B[r, m] <- mean(e[[m]][, 1], na.rm = TRUE); R[r, m] <- sqrt(mean(rowSums(e[[m]]^2), na.rm = TRUE)) }
  }
  data.frame(method = meths, bias = colMeans(B, na.rm = TRUE),
             se = apply(B, 2, sd, na.rm = TRUE) / sqrt(reps), rmsd = colMeans(R, na.rm = TRUE), row.names = NULL)
}

set.seed(20260921)
res <- list()
add <- function(tag, df, ...) { res[[length(res) + 1]] <<- cbind(table = tag, ..., df) }

## (A) masking check, Appendix C Table (n = 400, 30 replications, no missingness)
for (pi_c in c(0.08, 0.30, 0.40)) for (m in c(0.5, 2, 10)) {
  add("masking", cell(400, 30, contam = "nc", pi_c = pi_c, m_shift = m), n = 400, contam = "nc", miss = "None", pi = pi_c, shift = m)
  cat("masking", pi_c, m, "\n")
}
## (B) missingness mechanisms: n = 30 (200 reps) and n = 400 (50 reps)
for (cn in c("none", "sym", "onesided")) for (ms in c("None", "MCAR", "MAR_time", "MNAR_signed", "MNAR_norm")) {
  add("missing", cell(30, 200, contam = cn, miss = ms), n = 30, contam = cn, miss = ms, pi = 0.08, shift = NA)
  cat("miss30", cn, ms, "\n")
}
for (cn in c("none", "sym", "onesided")) for (ms in c("None", "MNAR_signed", "MNAR_norm")) {
  add("missing", cell(400, 50, contam = cn, miss = ms), n = 400, contam = cn, miss = ms, pi = 0.08, shift = NA)
  cat("miss400", cn, ms, "\n")
}
## (C) n = 400, 300 replications, all mechanisms (Table n400)
for (cn in c("none", "sym")) for (ms in c("None", "MCAR", "MAR_time", "MNAR_signed", "MNAR_norm")) {
  add("n400", cell(400, 300, contam = cn, miss = ms), n = 400, contam = cn, miss = ms, pi = 0.08, shift = NA)
  cat("n400", cn, ms, "\n")
}
## (D) fixed pilot bandwidth h0 = 1/6 at n = 30 (200 reps)
for (cn in c("none", "sym")) {
  add("fixedpilot", cell(30, 200, contam = cn, miss = "None", h0 = 1/6), n = 30, contam = cn, miss = "None", pi = 0.08, shift = NA)
}
## (E) scaling of the bias with n (aware only is needed; the pilots are skipped for speed)
aware_only <- function(n, reps, miss) {
  b <- replicate(reps, {
    t <- seq(0, 1, length.out = n); h <- 0.25 * n^(-1/5)
    eps <- matrix(rnorm(2 * n, 0, 0.05), n, 2)
    pm <- switch(miss, None = rep(0, n), MAR_time = 0.05 + 0.3 * t,
                 MNAR_signed = 0.05 + 0.45 * (1 + tanh(eps[, 1] / 0.05)) / 2)
    d <- as.numeric(runif(n) >= pm); Y <- mu_fun(t) + eps
    tt <- seq(0.2, 0.8, length.out = 61); Kt <- gk(tt, t, h) * rep(d, each = 61)
    mean(((Kt %*% Y) / rowSums(Kt) - mu_fun(tt))[, 1])
  })
  data.frame(method = "aware", bias = mean(b), se = sd(b) / sqrt(reps), rmsd = NA_real_)
}
for (n in c(400, 1600, 6400)) for (ms in c("None", "MAR_time", "MNAR_signed")) {
  add("scaling", aware_only(n, c(`400` = 200, `1600` = 60, `6400` = 20)[[as.character(n)]], ms), n = n, contam = "none", miss = ms, pi = NA, shift = NA)
  cat("scaling", n, ms, "\n")
}
out <- do.call(rbind, res)
write.csv(out, "rlnr_local_checks_results.csv", row.names = FALSE)
cat("ALL DONE\n")
