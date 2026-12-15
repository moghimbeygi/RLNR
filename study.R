source("robust_shape_regression.R"); source("ext.R")
summ <- function(name, scen, methods, R2m, RMSDm, Simm, extra = NA) {
  do.call(rbind, lapply(methods, function(m) {
    pv <- function(b) if (m != b && b %in% methods) paired_method_test(R2m[, m], R2m[, b]) else NA_real_
    data.frame(Study = name, Scenario = scen, Method = m, RMSD_mean = mean(RMSDm[, m]), RMSD_median = median(RMSDm[, m]),
      Sim_mean = mean(Simm[, m]), R2_mean = mean(R2m[, m]), R2_median = median(R2m[, m]), R2_min = min(R2m[, m]),
      p_vs_naive = pv("naive"), p_vs_aware = pv("aware"), p_vs_robust = pv("robust"), miss_rate = extra, row.names = NULL)
  }))
}
res <- list()
# ---- Study A: Table 2 scenarios + median pilot (same seed/draw order as run_simulation)
set.seed(1)
scA <- list(Clean = c(0, 0), OutliersOnly = c(0.08, 0), MissingOnly = c(0, 0.15), Both = c(0.08, 0.15))
for (sc in names(scA)) {
  ms <- if (sc %in% c("Clean", "OutliersOnly")) c("naive", "robust", "robust_med") else c("naive", "aware", "robust", "robust_med")
  R2m <- RMSDm <- Simm <- matrix(NA_real_, 40, length(ms), dimnames = list(NULL, ms))
  for (r in 1:40) {
    sim <- simulate_hexagon(); cont <- contaminate(sim$X_noisy, outlier_prob = scA[[sc]][1], missing_prob = scA[[sc]][2])
    for (m in ms) { o <- run_method_once2(sim$times, cont$X, cont$delta, sim$X_true, m); R2m[r, m] <- o$R2; RMSDm[r, m] <- o$RMSD; Simm[r, m] <- o$Sim }
  }
  res[[paste("A", sc)]] <- summ("A_table2", sc, ms, R2m, RMSDm, Simm)
  cat("done A", sc, "\n"); write.csv(do.call(rbind, res), "study_results.csv", row.names = FALSE)
}
# ---- Study B: missingness mechanisms in the FULL pipeline
set.seed(2026)
mechs <- c("MCAR", "MAR_time", "MAR_other", "MNAR_norm", "MNAR_signed")
for (op in c(0.08, 0)) for (mech in mechs) {
  ms <- c("naive", "aware", "robust", "robust_med")
  R2m <- RMSDm <- Simm <- matrix(NA_real_, 40, 4, dimnames = list(NULL, ms)); mr <- numeric(40)
  for (r in 1:40) {
    sim <- simulate_hexagon(); cont <- contaminate_mech(sim$X_true, sim$X_noisy, sim$times, outlier_prob = op, mech = mech)
    mr[r] <- cont$miss_rate
    for (m in ms) { o <- run_method_once2(sim$times, cont$X, cont$delta, sim$X_true, m); R2m[r, m] <- o$R2; RMSDm[r, m] <- o$RMSD; Simm[r, m] <- o$Sim }
  }
  res[[paste("B", op, mech)]] <- summ(paste0("B_outlier", op), mech, ms, R2m, RMSDm, Simm, mean(mr))
  cat("done B", op, mech, "\n"); write.csv(do.call(rbind, res), "study_results.csv", row.names = FALSE)
}
cat("ALL DONE\n")
