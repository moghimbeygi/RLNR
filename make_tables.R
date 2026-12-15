# make_tables.R -- LaTeX tabular bodies for the local-check tables (Appendix C),
# generated from rlnr_local_checks_results.csv. Writes local_tables.tex.
d <- read.csv("rlnr_local_checks_results.csv", stringsAsFactors = FALSE)
fn <- function(x, k) sprintf("$%s$%.*f", ifelse(x >= 0, "+", "-"), k, abs(x))
MS <- c(None = "None", MCAR = "MCAR", MAR_time = "MAR (time)", MNAR_signed = "MNAR (signed)", MNAR_norm = "MNAR ($\\|\\xi\\|$)")
CN <- c(none = "None", sym = "Symmetric", onesided = "One-sided")
meth <- c("aware", "robust_mean", "robust_med")
g <- function(tb, n, cn, ms, pi = NA, shift = NA) {
  x <- d[d$table == tb & d$n == n & d$contam == cn & d$miss == ms, ]
  if (!is.na(pi)) x <- x[abs(x$pi - pi) < 1e-9, ]
  if (!is.na(shift)) x <- x[abs(x$shift - shift) < 1e-9, ]
  x[match(meth, x$method), ]
}
out <- character(0)
# masking
out <- c(out, "% masking", "\\begin{tabular}{rrrrr}", "\\toprule",
  "$\\pi$ & shift $m$ & aware & robust, mean pilot & robust, median pilot \\\\", "\\midrule")
for (pi in c(0.08, 0.30, 0.40)) {
  for (m in c(0.5, 2, 10)) { x <- g("masking", 400, "nc", "None", pi, m)
    out <- c(out, sprintf("%.2f & %g & %s \\\\", pi, m, paste(fn(x$bias, 3), collapse = " & "))) }
  if (pi < 0.4) out <- c(out, "\\midrule")
}
out <- c(out, "\\bottomrule", "\\end{tabular}", "")
# missing
out <- c(out, "% missing", "\\begin{tabular}{rllccc}", "\\toprule",
  "$n$ & contamination & missingness & aware & robust, mean pilot & robust, median pilot \\\\", "\\midrule")
for (n in c(30, 400)) {
  for (cn in names(CN)) for (ms in names(MS)) { x <- g("missing", n, cn, ms); if (any(is.na(x$bias))) next
    out <- c(out, sprintf("%d & %s & %s & %s \\\\", n, CN[cn], MS[ms], paste(sprintf("%s / %.3f", fn(x$bias, 3), x$rmsd), collapse = " & "))) }
  if (n == 30) out <- c(out, "\\midrule")
}
out <- c(out, "\\bottomrule", "\\end{tabular}", "")
# n400
out <- c(out, "% n400", "\\begin{tabular}{llccc}", "\\toprule",
  "contamination & missingness & aware & robust, mean pilot & robust, median pilot \\\\", "\\midrule")
for (cn in c("none", "sym")) for (ms in names(MS)) { x <- g("n400", 400, cn, ms)
  out <- c(out, sprintf("%s & %s & %s \\\\", CN[cn], MS[ms], paste(sprintf("%s / %.3f", fn(x$bias, 4), x$rmsd), collapse = " & "))) }
out <- c(out, "\\bottomrule", "\\end{tabular}", "")
# scaling
out <- c(out, "% scaling", "\\begin{tabular}{rrrr}", "\\toprule", "$n$ & no missingness & MAR (time) & MNAR (signed) \\\\", "\\midrule")
for (n in c(400, 1600, 6400)) {
  v <- sapply(c("None", "MAR_time", "MNAR_signed"), function(ms) { x <- d[d$table == "scaling" & d$n == n & d$miss == ms, ]; sprintf("%s (%.4f)", fn(x$bias, 4), x$se) })
  out <- c(out, sprintf("%d & %s \\\\", n, paste(v, collapse = " & ")))
}
out <- c(out, "\\bottomrule", "\\end{tabular}")
writeLines(out, "local_tables.tex")
