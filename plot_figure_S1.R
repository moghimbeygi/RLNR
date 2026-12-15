# Figure S1: landmark-level contamination in the hexagon design (t = 0.5).
# Base R only. Run from the folder containing robust_shape_regression.R:
#   Rscript plot_figure_S1.R        -> Figure_S1.pdf
source("robust_shape_regression.R")

sigma    <- 0.05
s_values <- c(3, 0.5, 0.1)   # outlier-shift SD
shifted  <- c(2, 5)          # the two landmarks shown as contaminated

set.seed(1)
sim   <- simulate_hexagon(n = 3, sigma_noise = sigma)   # times 0, 0.5, 1
truth <- sim$X_true[[2]]
obs   <- sim$X_noisy[[2]]
# the same standard normal draws in all panels, so that only s changes
z <- matrix(rnorm(2 * length(shifted)), length(shifted), 2)

closed <- function(X) rbind(X, X[1, ])

draw_panel <- function(s) {
  out <- obs[shifted, ] + s * z
  all <- rbind(truth, obs, out)
  r <- apply(all, 2, range)
  half <- 0.58 * max(r[2, ] - r[1, ])
  mid <- colMeans(r)
  plot(NA, xlim = mid[1] + c(-half, half), ylim = mid[2] + c(-half, half),
       asp = 1, xlab = "x", ylab = "y", main = paste0("s = ", s))
  lines(closed(truth), col = "grey60", lwd = 2)
  points(obs[-shifted, ], pch = 16, col = "steelblue4", cex = 1.3)
  segments(obs[shifted, 1], obs[shifted, 2], out[, 1], out[, 2],
           col = "firebrick", lty = 3)
  points(obs[shifted, ], pch = 1, col = "firebrick", cex = 1.5, lwd = 2)
  points(out, pch = 17, col = "firebrick", cex = 1.4)
}

make_figure <- function() {
  layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.13))
  par(mar = c(4, 4, 2.5, 0.8), pty = "s")
  for (s in s_values) draw_panel(s)
  par(mar = c(0, 0, 0, 0), pty = "m")
  plot.new()
  legend("center", horiz = TRUE, bty = "n",
         legend = c("noise-free shape", "observed landmark",
                    "position without contamination", "contaminated position"),
         col = c("grey60", "steelblue4", "firebrick", "firebrick"),
         lty = c(1, NA, NA, NA), lwd = c(2, NA, 2, NA), pch = c(NA, 16, 1, 17))
}

pdf("Figure_S1.pdf", width = 9, height = 3.8)
make_figure()
invisible(dev.off())
cat("shift lengths (rows: s, columns: landmarks", shifted, ")\n")
print(round(outer(s_values, sqrt(rowSums(z^2))), 3))
