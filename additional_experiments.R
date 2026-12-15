# ============================================================================
# Additional experiments of the paper.
# Base R only (the 'shapes' package is needed only for study I, the rat data).
#
#   Rscript additional_experiments.R F   # Table-2 design: Fubini-Study distance,
#                                      #   bias/variance split, competitors
#   Rscript additional_experiments.R G   # asymmetric contamination, skewed noise,
#                                      #   MAR-in-time missingness (hexagon)
#   Rscript additional_experiments.R H   # AR(1) (temporally correlated) errors
#   Rscript additional_experiments.R I   # rat-skull data: competitors, one-sided
#                                      #   contamination, MAR-in-time
#
#   Rscript additional_experiments.R J   # outlier-shift SD sweep (full pipeline)
#   Rscript additional_experiments.R K   # missingness driven by correlated errors of other landmarks
#   Rscript additional_experiments.R L   # fully refitted leave-one-out vs conditional criterion
#   Rscript additional_experiments.R M   # original estimator (2) (raw kernel smoother) as benchmark
#
# Output: rev_<study>_summary.csv (one row per cell x method) and
#         rev_<study>_reps.csv (replicate-level R2 / RMSD / Sim / rho).
# Requires robust_shape_regression.R, ext.R, fit_shape_model_config_level.R.# ============================================================================
suppressMessages({
  source("robust_shape_regression.R")
  source("ext.R")
  source("fit_shape_model_config_level.R")
})
args  <- commandArgs(TRUE)
study <- if (length(args)) args[1] else "F"
n_rep <- if (length(args) > 1) as.integer(args[2]) else 40

# ---------------------------------------------------------------------------
# Fubini-Study (Kendall Riemannian) distance for planar configurations
# ---------------------------------------------------------------------------
cplx_pre <- function(X) {
  z <- complex(real = X[, 1], imaginary = X[, 2]); z <- z - mean(z)
  z / sqrt(sum(Mod(z)^2))
}
fs_dist <- function(A, B) acos(min(1, Mod(sum(Conj(cplx_pre(A)) * cplx_pre(B)))))

# Extended version of eval_scenario(): also returns rho (FS distance), the
# aligned predictions A_i (for the bias/variance split) and a numerical check
# of the identity Sim_i = 1 - sin(rho_i).
eval_detail <- function(pred_list, true_list, mean_true_shape) {
  n <- length(pred_list); k <- nrow(true_list[[1]])
  ss_res <- 0; ss_tot <- 0
  rmsd_v <- sim_v <- rho_v <- sinr_v <- rep(NA_real_, n)
  A <- vector("list", n)
  for (i in seq_len(n)) {
    if (anyNA(pred_list[[i]])) next
    Xa <- procrustes_align_full(pred_list[[i]], true_list[[i]]); A[[i]] <- Xa
    resid <- sum((Xa - true_list[[i]])^2); ss_res <- ss_res + resid
    Ma <- procrustes_align_full(mean_true_shape, true_list[[i]])
    ss_tot <- ss_tot + sum((Ma - true_list[[i]])^2)
    S <- sqrt(sum(sweep(true_list[[i]], 2, colMeans(true_list[[i]]))^2))
    rmsd_v[i] <- sqrt(resid / k); sinr_v[i] <- sqrt(resid) / S
    sim_v[i] <- 100 * max(0, 1 - sinr_v[i])
    rho_v[i] <- fs_dist(pred_list[[i]], true_list[[i]])
  }
  ok <- !is.na(rmsd_v)
  list(R2 = if (ss_tot > 1e-10) 100 * (1 - ss_res / ss_tot) else NA_real_,
       RMSD = 100 * mean(rmsd_v[ok]), Sim = mean(sim_v[ok]), rho = mean(rho_v[ok]),
       ident_err = max(abs(sin(rho_v[ok]) - sinr_v[ok])), A = A)
}

# ---------------------------------------------------------------------------
# Competitor: local-constant extrinsic median regression on planar shape space
# (in the spirit of Lee 2021): configurations -> unit centred complex
# preshapes z -> Veronese-Whitney embedding J(z) = z z^*; kernel-weighted
# geometric median (Weiszfeld, UNSQUARED Frobenius distance) in the embedding;
# projection back to shape space by the leading eigenvector. Missing landmarks
# are mean-imputed (as in "naive"); the bandwidth minimises the median
# leave-one-out embedded distance over the same grid as the other methods.
# ---------------------------------------------------------------------------
ext_med_fit <- function(times, X_used, h_grid, block = 0) {
  n <- length(times); Z <- lapply(X_used, cplx_pre); k <- length(Z[[1]])
  Jm <- t(vapply(Z, function(z) { J <- outer(z, Conj(z)); c(Re(J), Im(J)) }, numeric(2 * k^2)))
  geomed <- function(idx, w, iters = 30) {
    Js <- Jm[idx, , drop = FALSE]; M <- colSums(w * Js) / sum(w)
    for (s in seq_len(iters)) {
      d <- sqrt(rowSums(sweep(Js, 2, M)^2)); a <- w / pmax(d, 1e-6)
      Mn <- colSums(a * Js) / sum(a)
      if (sum((Mn - M)^2) < 1e-14) { M <- Mn; break }
      M <- Mn
    }
    M
  }
  proj <- function(M) {
    H <- matrix(complex(real = M[1:k^2], imaginary = M[(k^2 + 1):(2 * k^2)]), k, k)
    H <- (H + Conj(t(H))) / 2
    v <- eigen(H, symmetric = TRUE)$vectors[, 1]
    cbind(Re(v), Im(v))
  }
  pred_at <- function(i, h, excl) {
    idx <- setdiff(seq_len(n), excl); w <- dnorm((times[i] - times[idx]) / h)
    if (sum(w) < 1e-12) return(NULL)
    proj(geomed(idx, w))
  }
  best_h <- h_grid[1]; best_err <- Inf
  for (h in h_grid) {
    errs <- numeric(0)
    for (i in seq_len(n)) {
      excl <- if (block > 0) max(1, i - block):min(n, i + block) else i
      pr <- pred_at(i, h, excl); if (is.null(pr)) next
      errs <- c(errs, 2 * (1 - Mod(sum(Conj(cplx_pre(pr)) * Z[[i]]))^2))
    }
    if (length(errs)) { e <- median(errs); if (e < best_err) { best_err <- e; best_h <- h } }
  }
  lapply(seq_len(n), function(i) { pr <- pred_at(i, best_h, i); if (is.null(pr)) matrix(NA_real_, k, 2) else pr })
}

# ---------------------------------------------------------------------------
# Generic runner. method suffix "_b2" = bandwidth chosen leaving out +-2
# neighbouring time points (h-block cross-validation).
# ---------------------------------------------------------------------------
run_method_gen <- function(times, X_raw, delta_list, X_true, method,
                           h_grid = seq(0.02, 0.45, by = 0.03)) {
  n <- length(times); k <- nrow(X_raw[[1]])
  block <- if (grepl("_b[0-9]+$", method)) as.integer(sub(".*_b", "", method)) else 0
  base  <- sub("_b[0-9]+$", "", method)
  mean_true <- Reduce(`+`, X_true) / n
  all1 <- replicate(n, rep(1, k), simplify = FALSE)
  if (base == "ext_med") {
    preds <- ext_med_fit(times, mean_impute(X_raw, delta_list), h_grid, block)
    return(eval_detail(preds, X_true, mean_true))
  }
  # original bandwidth rule (mean LSCV) applied to the raw kernel smoother
  if (base == "orig_lscv") {
    Y <- mean_impute(X_raw, delta_list); W <- all1
    opa <- function(P, X) { a <- sweep(P, 2, colMeans(P)); b <- sweep(X, 2, colMeans(X))
      sv <- svd(crossprod(a, b)); d <- sv$d; J <- diag(c(1, sign(det(sv$u %*% t(sv$v)))))
      G <- sv$u %*% J %*% t(sv$v); beta <- sum(diag(J %*% diag(d))) / sum(a^2)
      sum((beta * a %*% G - b)^2) }
    crit <- sapply(h_grid, function(h) mean(sapply(seq_len(n), function(i) {
      p <- nw_predict_shape(times[i], times, Y, W, h, exclude = i); if (anyNA(p)) NA else opa(p, Y[[i]]) }), na.rm = TRUE))
    h <- h_grid[which.min(crit)]
    preds <- lapply(seq_len(n), function(i) nw_predict_shape(times[i], times, Y, W, h, exclude = i))
    return(eval_detail(preds, X_true, mean_true))
  }
  fitted <- switch(base,
    orig2         = list(Xtilde = mean_impute(X_raw, delta_list), weights = all1),
    naive         = fit_shape_model2(times, mean_impute(X_raw, delta_list), all1, robust = FALSE),
    aware         = fit_shape_model2(times, X_raw, delta_list, robust = FALSE),
    robust        = fit_shape_model2(times, X_raw, delta_list, robust = TRUE, pilot = "mean"),
    robust_med    = fit_shape_model2(times, X_raw, delta_list, robust = TRUE, pilot = "median"),
    config_robust = fit_shape_model_config_level(times, X_raw, delta_list, robust = TRUE),
    stop("unknown method ", method))
  Xtilde <- fitted$Xtilde; W <- fitted$weights
  best_h <- h_grid[1]; best_err <- Inf
  for (h in h_grid) {
    errs <- numeric(0)
    for (i in seq_len(n)) {
      excl <- if (block > 0) max(1, i - block):min(n, i + block) else i
      p_i <- nw_predict_shape(times[i], times, Xtilde, W, h, exclude = excl)
      wl <- W[[i]]
      if (!anyNA(p_i) && sum(wl) > 1e-8) errs <- c(errs, sum(wl * rowSums((p_i - Xtilde[[i]])^2)) / sum(wl))
    }
    if (length(errs)) { e <- median(errs); if (e < best_err) { best_err <- e; best_h <- h } }
  }
  preds <- lapply(seq_len(n), function(i) nw_predict_shape(times[i], times, Xtilde, W, best_h, exclude = i))
  eval_detail(preds, X_true, mean_true)
}

# ---------------------------------------------------------------------------
# Data generation: noise models and contamination / missingness mechanisms
# ---------------------------------------------------------------------------
make_noise <- function(n, k, p, sigma, type = "gauss", phi = 0) {
  E <- array(0, c(k, p, n))
  for (l in 1:k) for (cc in 1:p) {
    e <- switch(type,
      gauss = rnorm(n, 0, sigma),
      skew  = sigma * (rexp(n) - 1),                     # centred exponential: mean 0, sd sigma, skewness 2
      ar1   = { x <- numeric(n); x[1] <- rnorm(1, 0, sigma)
                for (i in 2:n) x[i] <- phi * x[i - 1] + sqrt(1 - phi^2) * rnorm(1, 0, sigma); x },
      stop("noise type"))
    E[l, cc, ] <- e
  }
  lapply(1:n, function(i) E[, , i])
}
sim_gen <- function(n = 30, sigma = 0.05, noise = "gauss", phi = 0) {
  s <- simulate_hexagon(n, sigma)
  if (noise != "gauss") {
    E <- make_noise(n, nrow(s$X_true[[1]]), 2, sigma, noise, phi)
    s$X_noisy <- Map(`+`, s$X_true, E)
  }
  s
}
contaminate_gen <- function(X_noisy, times01, outlier_prob = 0, shift_mean = c(0, 0), shift_sd = 3,
                            mech = "None", miss_prob = 0.15) {
  n <- length(X_noisy); k <- nrow(X_noisy[[1]]); p <- ncol(X_noisy[[1]])
  X_out <- X_noisy; is_out <- matrix(FALSE, n, k)
  for (i in 1:n) for (l in 1:k) if (runif(1) < outlier_prob) {
    X_out[[i]][l, ] <- X_out[[i]][l, ] + rnorm(p, shift_mean, shift_sd); is_out[i, l] <- TRUE
  }
  delta <- replicate(n, rep(1, k), simplify = FALSE)
  for (i in 1:n) for (l in 1:k) {
    pm <- switch(mech, None = 0, MCAR = miss_prob, MAR_time = 0.05 + 0.2 * times01[i],
                 MAR_other = if (is_out[i, ((l - 2) %% k) + 1]) 0.60 else 0.05, stop("mech"))
    if (runif(1) < pm) delta[[i]][l] <- 0
  }
  list(X = X_out, delta = delta, miss_rate = mean(1 - unlist(delta)))
}

# ---------------------------------------------------------------------------
# Summaries: Wilcoxon p-values, FS distance, bias / variance split
# ---------------------------------------------------------------------------
bias_var <- function(Alist_reps, X_true) {
  n <- length(X_true); k <- nrow(X_true[[1]]); b2 <- v <- numeric(0)
  for (i in 1:n) {
    Ai <- Filter(Negate(is.null), lapply(Alist_reps, function(A) if (is.null(A[[i]]) || anyNA(A[[i]])) NULL else A[[i]]))
    if (length(Ai) < 2) next
    Ab <- Reduce(`+`, Ai) / length(Ai)
    b2 <- c(b2, sum((Ab - X_true[[i]])^2))
    v  <- c(v, mean(vapply(Ai, function(A) sum((A - Ab)^2), 0)))
  }
  c(RB = 100 * sqrt(mean(b2) / k), RSD = 100 * sqrt(mean(v) / k), RMSE = 100 * sqrt(mean(b2 + v) / k))
}
summarise_cell <- function(cell, rep_list, methods, X_true_list, extra = list()) {
  # rep_list[[r]][[method]] = eval_detail output;  X_true_list[[r]]
  get <- function(m, f) vapply(rep_list, function(x) x[[m]][[f]], 0)
  do.call(rbind, lapply(methods, function(m) {
    R2 <- get(m, "R2")
    pv <- function(ref) if (m != ref && ref %in% methods) paired_method_test(R2, get(ref, "R2")) else NA_real_
    # bias/variance is computed per (replicate-independent) design: only for designs whose
    # noise-free truth is identical across replicates (always true here)
    bv <- bias_var(lapply(rep_list, function(x) x[[m]]$A), X_true_list[[1]])
    data.frame(cell = cell, as.data.frame(extra), method = m,
               RMSD = mean(get(m, "RMSD")), RMSD_med = median(get(m, "RMSD")),
               Sim = mean(get(m, "Sim")), rho = mean(get(m, "rho")),
               R2_mean = mean(R2), R2_median = median(R2), R2_min = min(R2),
               RB = bv["RB"], RSD = bv["RSD"], RMSE = bv["RMSE"],
               p_vs_naive = pv("naive"), p_vs_aware = pv("aware"), p_vs_robust = pv("robust"),
               ident_err = max(get(m, "ident_err")), row.names = NULL)
  }))
}
rep_table <- function(cell, rep_list, methods) {
  do.call(rbind, lapply(seq_along(rep_list), function(r) do.call(rbind, lapply(methods, function(m) {
    o <- rep_list[[r]][[m]]
    data.frame(cell = cell, rep = r, method = m, R2 = o$R2, RMSD = o$RMSD, Sim = o$Sim, rho = o$rho)
  }))))
}
run_cell <- function(cell, gen, methods, n_rep, h_grid = seq(0.02, 0.45, by = 0.03), extra = list(), rng = NULL) {
  # gen(): returns list(times, X_true, X, delta, miss_rate)
  if (!is.null(rng)) rng()
  reps <- vector("list", n_rep); truths <- vector("list", n_rep); mr <- numeric(n_rep)
  for (r in 1:n_rep) {
    d <- gen(); mr[r] <- if (is.null(d$miss_rate)) NA else d$miss_rate
    truths[[r]] <- d$X_true
    reps[[r]] <- setNames(lapply(methods, function(m) run_method_gen(d$times, d$X, d$delta, d$X_true, m, h_grid)), methods)
  }
  s <- summarise_cell(cell, reps, methods, truths, c(extra, list(miss_rate = mean(mr))))
  cat("done", cell, "\n"); flush.console()
  list(summary = s, reps = rep_table(cell, reps, methods))
}
save_out <- function(res, name) {
  write.csv(do.call(rbind, lapply(res, `[[`, "summary")), sprintf("rev_%s_summary.csv", name), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "reps")),    sprintf("rev_%s_reps.csv", name), row.names = FALSE)
}

# ===========================================================================
if (study == "F") {
  # Table-2 design, same seed and draw order as run_simulation(n_rep = 40)
  set.seed(1)
  scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
  res <- list()
  for (sc in names(scA)) {
    ms <- if (sc %in% c("Clean", "OutliersOnly"))
      c("naive", "robust", "robust_med", "config_robust", "ext_med") else
      c("naive", "aware", "robust", "robust_med", "config_robust", "ext_med")
    gen <- function() { s <- simulate_hexagon(); co <- contaminate(s$X_noisy, scA[[sc]][1], scA[[sc]][2])
                        list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta,
                             miss_rate = mean(1 - unlist(co$delta))) }
    res[[sc]] <- run_cell(paste0("F_", sc), gen, ms, n_rep, extra = list(scenario = sc))
    save_out(res, "F")
  }
}

if (study == "G") {
  # asymmetric contamination, skewed noise, MAR-in-time (hexagon, n = 30)
  cells <- list(
    list(noise = "gauss", cont = "onesided", pi = 0.08, miss = "None"),
    list(noise = "gauss", cont = "onesided", pi = 0.08, miss = "MAR_time"),
    list(noise = "gauss", cont = "onesided", pi = 0.20, miss = "None"),
    list(noise = "gauss", cont = "onesided", pi = 0.20, miss = "MAR_time"),
    list(noise = "skew",  cont = "none",     pi = 0,    miss = "None"),
    list(noise = "skew",  cont = "none",     pi = 0,    miss = "MCAR"),
    list(noise = "skew",  cont = "none",     pi = 0,    miss = "MAR_time"),
    list(noise = "skew",  cont = "sym",      pi = 0.08, miss = "None"),
    list(noise = "skew",  cont = "sym",      pi = 0.08, miss = "MAR_time"))
  ms <- c("naive", "aware", "robust", "robust_med", "ext_med")
  do1 <- function(j) {
    if (file.exists(sprintf("cell_G_%d.rds", j))) return(readRDS(sprintf("cell_G_%d.rds", j)))
    cl <- cells[[j]]; nm <- sprintf("G_%s_%s%.2f_%s", cl$noise, cl$cont, cl$pi, cl$miss)
    gen <- function() {
      s <- sim_gen(30, 0.05, cl$noise)
      sm <- if (cl$cont == "onesided") c(3, 3) else c(0, 0); ss <- if (cl$cont == "onesided") 1 else 3
      co <- contaminate_gen(s$X_noisy, s$times, cl$pi, sm, ss, cl$miss)
      list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta, miss_rate = co$miss_rate)
    }
    o <- run_cell(nm, gen, ms, n_rep, extra = cl, rng = function() set.seed(20261201 + j))
    saveRDS(o, sprintf("cell_G_%d.rds", j)); o
  }
  res <- parallel::mclapply(seq_along(cells), do1, mc.cores = 2)
  save_out(res, "G")
}

if (study == "H") {
  # AR(1) errors (hexagon, n = 30), Table-2 contamination scenarios
  scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
  cells <- expand.grid(phi = c(0.5, 0.8), sc = names(scA), stringsAsFactors = FALSE)
  do1 <- function(j) {
    if (file.exists(sprintf("cell_H_%d.rds", j))) return(readRDS(sprintf("cell_H_%d.rds", j)))
    phi <- cells$phi[j]; sc <- cells$sc[j]
    ms <- if (sc %in% c("Clean", "OutliersOnly"))
      c("naive", "robust", "robust_med", "ext_med", "naive_b2", "robust_b2") else
      c("naive", "aware", "robust", "robust_med", "ext_med", "aware_b2", "robust_b2")
    gen <- function() {
      s <- sim_gen(30, 0.05, "ar1", phi)
      co <- contaminate_gen(s$X_noisy, s$times, scA[[sc]][1], c(0, 0), 3, if (scA[[sc]][2] > 0) "MCAR" else "None", 0.15)
      list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta, miss_rate = co$miss_rate)
    }
    o <- run_cell(sprintf("H_phi%.1f_%s", phi, sc), gen, ms, n_rep, extra = list(phi = phi, scenario = sc),
             rng = function() set.seed(20261300 + j))
    saveRDS(o, sprintf("cell_H_%d.rds", j)); o
  }
  res <- parallel::mclapply(seq_len(nrow(cells)), do1, mc.cores = 2)
  save_out(res, "H")
}

if (study == "I") {
  # rat-skull data, representative rat (ID 2)
  suppressMessages({library(shapes); data(rats)})
  idx <- which(rats$no == 2); idx <- idx[order(rats$time[idx])]
  times <- rats$time[idx]; X_list <- lapply(idx, function(i) rats$x[, , i])
  t01 <- (times - min(times)) / diff(range(times))
  cs <- contamination_scale(X_list, 3); typ <- cs$typical_scale; osd <- cs$outlier_sd
  span <- diff(range(times)); h_grid <- seq(span / 40, span / 2, length.out = 12)
  res <- list()
  # (a) the four Table-3 scenarios, same seed / draw order as run_real_data_contamination_study()
  set.seed(1)
  scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
  for (sc in names(scA)) {
    ms <- if (sc %in% c("Clean", "OutliersOnly"))
      c("naive", "robust", "robust_med", "config_robust", "ext_med") else
      c("naive", "aware", "robust", "robust_med", "config_robust", "ext_med")
    gen <- function() { co <- contaminate(X_list, scA[[sc]][1], scA[[sc]][2], osd)
                        list(times = times, X_true = X_list, X = co$X, delta = co$delta,
                             miss_rate = mean(1 - unlist(co$delta))) }
    res[[sc]] <- run_cell(paste0("I_", sc), gen, ms, n_rep, h_grid, extra = list(scenario = sc))
  }
  # (b) new scenarios: one-sided contamination and MAR-in-time missingness
  set.seed(2)
  scB <- list(OneSided      = list(0.08, "None"),
              MAR_time      = list(0,    "MAR_time"),
              OneSided_MAR  = list(0.08, "MAR_time"))
  for (sc in names(scB)) {
    ms <- if (scB[[sc]][[2]] == "None") c("naive", "robust", "robust_med", "config_robust", "ext_med") else
      c("naive", "aware", "robust", "robust_med", "config_robust", "ext_med")
    gen <- function() { co <- contaminate_gen(X_list, t01, scB[[sc]][[1]], c(3, 3) * typ, typ, scB[[sc]][[2]])
                        list(times = times, X_true = X_list, X = co$X, delta = co$delta, miss_rate = co$miss_rate) }
    res[[sc]] <- run_cell(paste0("I_", sc), gen, ms, n_rep, h_grid, extra = list(scenario = sc))
  }
  save_out(res, "I")
}
cat("ALL DONE", study, "\n")


# ===========================================================================
# Studies J, K, L and M
# ===========================================================================
if (study == "J") {
  # sensitivity to the outlier magnitude (shift SD), full pipeline; noise SD 0.05, pi = 0.08
  sds <- c(0.1, 0.25, 0.5, 1, 3)
  cells <- expand.grid(sd = sds, sc = c("OutliersOnly", "Both"), stringsAsFactors = FALSE)
  do1 <- function(j) {
    f <- sprintf("cell_J_%d.rds", j); if (file.exists(f)) return(readRDS(f))
    sd1 <- cells$sd[j]; sc <- cells$sc[j]
    ms <- if (sc == "OutliersOnly") c("naive", "robust", "robust_med", "config_robust", "ext_med") else
      c("naive", "aware", "robust", "robust_med", "config_robust", "ext_med")
    gen <- function() {
      s <- simulate_hexagon(30, 0.05)
      co <- contaminate_gen(s$X_noisy, s$times, 0.08, c(0, 0), sd1, if (sc == "Both") "MCAR" else "None", 0.15)
      list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta, miss_rate = co$miss_rate)
    }
    o <- run_cell(sprintf("J_sd%.2f_%s", sd1, sc), gen, ms, n_rep, extra = list(sd = sd1, scenario = sc),
                  rng = function() set.seed(20261400 + j))
    saveRDS(o, f); o
  }
  res <- parallel::mclapply(seq_len(nrow(cells)), do1, mc.cores = 2)
  save_out(res, "J")
}

# Contamination with errors that are correlated across adjacent landmarks, and
# missingness driven by the error of the previous landmark (not of the landmark itself).
contaminate_corr <- function(X_noisy, outlier_prob = 0.05, r = 0.7, shift_sd = 3,
                             mech = "indep", miss_prob = 0.15) {
  n <- length(X_noisy); k <- nrow(X_noisy[[1]]); p <- ncol(X_noisy[[1]])
  ev <- matrix(FALSE, n, k); sh <- array(0, c(n, k, p))
  for (i in 1:n) for (l in 1:k) if (runif(1) < outlier_prob) { ev[i, l] <- TRUE; sh[i, l, ] <- rnorm(p, 0, shift_sd) }
  prv <- function(l) ((l - 2) %% k) + 1
  X_out <- X_noisy
  for (i in 1:n) for (l in 1:k) X_out[[i]][l, ] <- X_out[[i]][l, ] + sh[i, l, ] + r * sh[i, prv(l), ]
  delta <- replicate(n, rep(1, k), simplify = FALSE)
  for (i in 1:n) for (l in 1:k) {
    pm <- switch(mech,
      indep         = miss_prob,
      other_abs     = if (ev[i, prv(l)]) 0.60 else 0.05,
      other_signed  = if (ev[i, prv(l)] && sh[i, prv(l), 1] > 0) 0.60 else 0.05,
      other_keep    = if (ev[i, prv(l)]) 0.02 else 0.30,   # contaminated neighbourhoods are (almost) always observed
      stop("mech"))
    if (runif(1) < pm) delta[[i]][l] <- 0
  }
  list(X = X_out, delta = delta, miss_rate = mean(1 - unlist(delta)))
}

if (study %in% c("K", "K2")) {
  cells <- expand.grid(r = c(0.5, 0.9), mech = c("indep", "other_abs", "other_signed"), stringsAsFactors = FALSE)
  if (study == "K2") cells <- expand.grid(r = c(0.5, 0.9), mech = "other_keep", stringsAsFactors = FALSE)
  tag <- if (study == "K2") "K2" else "K"
  ms <- c("naive", "aware", "robust", "robust_med", "ext_med")
  do1 <- function(j) {
    f <- sprintf("cell_%s_%d.rds", tag, j); if (file.exists(f)) return(readRDS(f))
    r <- cells$r[j]; mech <- cells$mech[j]
    gen <- function() {
      s <- simulate_hexagon(30, 0.05)
      co <- contaminate_corr(s$X_noisy, 0.05, r, 3, mech, 0.15)
      list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta, miss_rate = co$miss_rate)
    }
    o <- run_cell(sprintf("K_r%.1f_%s", r, mech), gen, ms, n_rep, extra = list(r = r, mech = mech),
                  rng = function() set.seed(20261500 + j + if (tag == "K2") 50 else 0))
    saveRDS(o, f); o
  }
  res <- parallel::mclapply(seq_len(nrow(cells)), do1, mc.cores = 2)
  save_out(res, tag)
}

if (study == "M") {
  # (i) original-type raw kernel smoother (eq. (2), no landmark-wise alignment), Table-2 draws;
  # (ii) the same with a random similarity transformation applied to every configuration
  scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
  rand_sim <- function(X) {
    th <- rnorm(1, 0, 0.3); R <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
    b <- exp(rnorm(1, 0, 0.1)); g <- rnorm(2, 0, 0.2)
    sweep(b * (X %*% R), 2, g, "+")
  }
  jobs <- c(lapply(names(scA), function(sc) list(sc = sc, sim = FALSE)),
            lapply(c("Clean", "OutliersOnly"), function(sc) list(sc = sc, sim = TRUE)))
  do1 <- function(j) {
    f <- sprintf("cell_M_%d.rds", j); if (file.exists(f)) return(readRDS(f))
    sc <- jobs[[j]]$sc; sm <- jobs[[j]]$sim
    ms <- if (sc %in% c("Clean", "OutliersOnly")) c("naive", "robust", "orig2", "orig_lscv") else c("naive", "aware", "robust", "orig2", "orig_lscv")
    gen <- function() {
      s <- simulate_hexagon(); co <- contaminate(s$X_noisy, scA[[sc]][1], scA[[sc]][2])
      X <- if (sm) lapply(co$X, rand_sim) else co$X
      list(times = s$times, X_true = s$X_true, X = X, delta = co$delta, miss_rate = mean(1 - unlist(co$delta)))
    }
    o <- run_cell(sprintf("M_%s%s", if (sm) "sim_" else "", sc), gen, ms, n_rep, extra = list(scenario = sc, sim = sm),
                  rng = function() set.seed(if (sm) 20261600 + j else 1))
    saveRDS(o, f); o
  }
  res <- parallel::mclapply(seq_along(jobs), do1, mc.cores = 2)
  save_out(res, "M")
}

if (study == "L") {
  # Fully refitted leave-one-out: for every held-out time point the whole pipeline (weighted GPA,
  # pilot, scale, biweights, bandwidth selection) is recomputed from the other n - 1 configurations
  # only. Compared, on the same replications, with the conditional criterion used elsewhere.
  scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
  h_grid <- seq(0.02, 0.45, by = 0.03)
  fit_one <- function(base, times, X_raw, delta) {
    k <- nrow(X_raw[[1]]); all1 <- replicate(length(times), rep(1, k), simplify = FALSE)
    switch(base,
      naive      = fit_shape_model2(times, mean_impute(X_raw, delta), all1, robust = FALSE),
      aware      = fit_shape_model2(times, X_raw, delta, robust = FALSE),
      robust     = fit_shape_model2(times, X_raw, delta, robust = TRUE, pilot = "mean"),
      robust_med = fit_shape_model2(times, X_raw, delta, robust = TRUE, pilot = "median"))
  }
  select_h <- function(times, Xtilde, W) {
    n <- length(times); best_h <- h_grid[1]; best_err <- Inf
    for (h in h_grid) {
      errs <- numeric(0)
      for (i in seq_len(n)) {
        p_i <- nw_predict_shape(times[i], times, Xtilde, W, h, exclude = i); wl <- W[[i]]
        if (!anyNA(p_i) && sum(wl) > 1e-8) errs <- c(errs, sum(wl * rowSums((p_i - Xtilde[[i]])^2)) / sum(wl))
      }
      if (length(errs)) { e <- median(errs); if (e < best_err) { best_err <- e; best_h <- h } }
    }
    best_h
  }
  T_hold <- seq(2, 30, by = 3)    # held-out time points (every third), identical for both criteria
  refit_loo <- function(times, X_raw, delta, X_true, base) {
    n <- length(times); mean_true <- Reduce(`+`, X_true) / n
    preds <- lapply(seq_len(n), function(i) {
      if (!(i %in% T_hold)) return(NA)
      tr <- setdiff(seq_len(n), i)
      ft <- fit_one(base, times[tr], X_raw[tr], delta[tr])
      h  <- select_h(times[tr], ft$Xtilde, ft$weights)
      nw_predict_shape(times[i], times[tr], ft$Xtilde, ft$weights, h)
    })
    eval_detail(preds, X_true, mean_true)
  }
  do1 <- function(j) {
    f <- sprintf("cell_L_%d.rds", j); if (file.exists(f)) return(readRDS(f))
    sc <- names(scA)[j]
    base <- if (sc %in% c("Clean", "OutliersOnly")) c("naive", "robust") else c("naive", "aware", "robust")
    ms <- c(base, paste0(base, "_refit"))
    gen <- function() { s <- simulate_hexagon(); co <- contaminate(s$X_noisy, scA[[sc]][1], scA[[sc]][2])
                        list(times = s$times, X_true = s$X_true, X = co$X, delta = co$delta,
                             miss_rate = mean(1 - unlist(co$delta))) }
    pf <- sprintf("part_L_%d.rds", j)
    reps <- vector("list", n_rep); truths <- vector("list", n_rep); mr <- numeric(n_rep); r0 <- 1
    if (file.exists(pf)) { st <- readRDS(pf); reps <- st$reps; truths <- st$truths; mr <- st$mr; r0 <- st$next_r }
    for (r in r0:n_rep) {
      set.seed(20261700 + 1000 * j + r)     # per-replication seed: runs can be resumed
      d <- gen(); mr[r] <- d$miss_rate; truths[[r]] <- d$X_true
      cond <- function(m) { det <- run_method_gen(d$times, d$X, d$delta, d$X_true, m)
        eval_detail(lapply(seq_len(length(d$times)), function(i) if (i %in% T_hold) det$A[[i]] else NA), d$X_true, Reduce(`+`, d$X_true) / length(d$times)) }
      reps[[r]] <- c(setNames(lapply(base, cond), base),
                     setNames(lapply(base, function(m) refit_loo(d$times, d$X, d$delta, d$X_true, m)), paste0(base, "_refit")))
      saveRDS(list(reps = reps, truths = truths, mr = mr, next_r = r + 1), pf)
      cat("L", sc, "rep", r, "\n"); flush.console()
    }
    s <- summarise_cell(paste0("L_", sc), reps, ms, truths, list(scenario = sc, miss_rate = mean(mr)))
    o <- list(summary = s, reps = rep_table(paste0("L_", sc), reps, ms)); saveRDS(o, f); o
  }
  res <- parallel::mclapply(seq_along(scA), do1, mc.cores = 2)
  save_out(res, "L")
}
