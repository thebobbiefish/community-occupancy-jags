# Figures for the community occupancy demo.
# Colors are Okabe-Ito blue and orange, which stay distinct in common
# forms of color blindness. Red and green are not used.

COL_BLUE <- "#0072B2"
COL_ORANGE <- "#E69F00"
COL_ORANGE_DK <- "#A86800"
COL_INK <- "#1A1A1A"
COL_MUTED <- "#5E5E5E"
COL_GRID <- "#E6E6E6"

open_png <- function(path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(capabilities("cairo"))) {
    grDevices::png(path, width = width, height = height, units = "in", res = 160, type = "cairo")
  } else {
    grDevices::png(path, width = width, height = height, units = "in", res = 160)
  }
  invisible(path)
}

finish_png <- function() {
  grDevices::dev.off()
  invisible(NULL)
}

base_par <- function(mar) {
  par(
    mar = mar,
    mgp = c(2.35, 0.65, 0),
    las = 1,
    bty = "o",
    family = "sans",
    cex.axis = 0.95,
    cex.lab = 1.05,
    col.axis = COL_INK,
    col.lab = COL_INK,
    col.main = COL_INK,
    fg = COL_INK
  )
}

h_interval <- function(lcl, ucl, y, col) {
  arrows(
    lcl, y, ucl, y,
    angle = 90, code = 3, length = 0.035,
    col = col, lwd = 2.2, lend = 1
  )
}

# Fraction of sites where the species was seen at least once, beside the
# occupancy that generated the data. Imperfect detection puts the orange
# point to the left of the black tick.
plot_naive_occupancy <- function(species, path) {
  open_png(path, width = 8.2, height = 6.4)
  on.exit(finish_png(), add = TRUE)
  base_par(c(4.6, 5.2, 3.6, 1.3))
  n <- nrow(species)
  y <- seq(n, 1, by = -1)
  plot(
    NA,
    xlim = c(0, 1), ylim = c(0.4, n + 0.6),
    xlab = "Probability",
    ylab = "",
    yaxt = "n",
    panel.first = abline(v = seq(0, 1, 0.25), col = COL_GRID)
  )
  axis(2, at = y, labels = species$species, tick = FALSE, cex.axis = 0.95)
  segments(
    species$naive_occupancy, y, species$true_psi0, y,
    col = COL_MUTED, lwd = 1.6
  )
  points(
    species$naive_occupancy, y,
    pch = 21, bg = COL_ORANGE, col = COL_INK, cex = 1.45, lwd = 0.7
  )
  segments(
    species$true_psi0, y - 0.22, species$true_psi0, y + 0.22,
    col = COL_INK, lwd = 1.8
  )
  title(main = "Seeing a species less often than it is present", cex.main = 1.15)
  mtext(
    "Orange circles: sites with at least one detection. Black ticks: simulated occupancy.",
    side = 3, line = 0.25, cex = 0.82, col = COL_MUTED
  )
}

# Community-model occupancy against the simulated truth.
plot_occupancy_vs_truth <- function(species, path) {
  open_png(path, width = 7.6, height = 6.6)
  on.exit(finish_png(), add = TRUE)
  base_par(c(4.6, 4.8, 3.4, 1.4))
  plot(
    NA,
    xlim = c(0, 1), ylim = c(-0.02, 1.08),
    xlab = "Simulated occupancy at average conditions",
    ylab = "Community-model estimate",
    panel.first = {
      abline(h = seq(0, 1, 0.25), v = seq(0, 1, 0.25), col = COL_GRID)
      abline(0, 1, col = COL_MUTED, lty = 2, lwd = 1.2)
    }
  )
  arrows(
    species$true_psi0, species$comm_lcl,
    species$true_psi0, species$comm_ucl,
    angle = 90, code = 3, length = 0.04,
    col = COL_BLUE, lwd = 2.2, lend = 1
  )
  points(
    species$true_psi0, species$comm_median,
    pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.55, lwd = 0.8
  )
  text(
    species$true_psi0, species$comm_ucl,
    labels = species$species,
    pos = 3, cex = 0.72, col = COL_INK, offset = 0.25
  )
  title(main = "Species occupancy against the simulated truth", cex.main = 1.15)
  mtext(
    "Points are posterior medians. Lines are 95% credible intervals.",
    side = 3, line = 0.25, cex = 0.85, col = COL_MUTED
  )
  legend(
    "bottomright",
    legend = c("Community model", "Equal to the simulation"),
    pch = c(21, NA), lty = c(NA, 2), lwd = c(NA, 1.2),
    pt.bg = c(COL_BLUE, NA), col = c(COL_INK, COL_MUTED),
    pt.cex = 1.3, pt.lwd = 0.8, bty = "n", text.col = COL_INK
  )
}

# Forest plot of the community mean slopes.
plot_effects_forest <- function(effects, path) {
  open_png(path, width = 8.4, height = 5.4)
  on.exit(finish_png(), add = TRUE)
  base_par(c(4.8, 12.2, 3.6, 1.3))
  n <- nrow(effects)
  # First covariate at the top, so the plot reads in the same order as the table.
  y <- rev(seq_len(n))
  xmin <- min(c(0, effects$lcl, effects$truth), na.rm = TRUE)
  xmax <- max(c(0, effects$ucl, effects$truth), na.rm = TRUE)
  pad <- 0.18 * (xmax - xmin + 0.2)
  plot(
    NA,
    xlim = c(xmin - pad, xmax + pad),
    ylim = c(0.4, n + 0.6),
    xlab = "Community mean effect (log-odds per 1 SD)",
    ylab = "",
    yaxt = "n",
    panel.first = {
      abline(v = 0, col = COL_MUTED, lty = 2, lwd = 1.2)
    }
  )
  axis(2, at = y, labels = effects$label, tick = FALSE, cex.axis = 0.95)
  h_interval(effects$lcl, effects$ucl, y, COL_BLUE)
  points(effects$median, y, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.7, lwd = 0.8)
  points(effects$truth, y, pch = 23, bg = COL_ORANGE, col = COL_INK, cex = 1.55, lwd = 0.8)
  title(main = "Community covariate effects", cex.main = 1.15)
  mtext(
    "Circles: posterior median and 95% interval. Diamonds: values used to simulate the data.",
    side = 3, line = 0.25, cex = 0.82, col = COL_MUTED
  )
}

# Community intervals beside single-species intervals.
plot_model_comparison <- function(species, path) {
  open_png(path, width = 8.6, height = 7.2)
  on.exit(finish_png(), add = TRUE)
  base_par(c(4.6, 8.4, 3.6, 5.6))
  n <- nrow(species)
  # Common species at the top.
  y <- seq(n, 1, by = -1)
  labels <- sprintf("%s  (%s)", species$species, species$group)
  plot(
    NA,
    xlim = c(-0.02, 1.02), ylim = c(0.4, n + 0.6),
    xlab = "Occupancy probability at average conditions",
    ylab = "",
    yaxt = "n",
    panel.first = abline(v = seq(0, 1, 0.25), col = COL_GRID)
  )
  axis(2, at = y, labels = labels, tick = FALSE, cex.axis = 0.9)
  axis(
    4, at = y,
    labels = sprintf("%d sites", species$n_sites_detected),
    tick = FALSE, cex.axis = 0.8, col.axis = COL_MUTED
  )
  h_interval(species$single_lcl, species$single_ucl, y - 0.16, COL_ORANGE_DK)
  h_interval(species$comm_lcl, species$comm_ucl, y + 0.16, COL_BLUE)
  points(species$single_median, y - 0.16, pch = 24, bg = COL_ORANGE, col = COL_INK, cex = 1.15, lwd = 0.7)
  points(species$comm_median, y + 0.16, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.25, lwd = 0.7)
  segments(species$true_psi0, y - 0.34, species$true_psi0, y + 0.34, col = COL_INK, lwd = 1.4)
  title(main = "Community model and single-species models", cex.main = 1.15)
  mtext(
    "Black ticks are the simulated occupancy. Labels on the right are sites with at least one detection.",
    side = 3, line = 0.25, cex = 0.8, col = COL_MUTED
  )
  # Top-left is empty: common species sit at high occupancy, on the right.
  legend(
    "topleft",
    legend = c("Community model", "Single-species model"),
    pch = c(21, 24), lty = c(1, 1), lwd = c(2.2, 2.2),
    pt.bg = c(COL_BLUE, COL_ORANGE),
    col = c(COL_BLUE, COL_ORANGE_DK),
    pt.cex = c(1.2, 1.15), pt.lwd = 0.7,
    bty = "n", text.col = COL_INK, cex = 0.9, inset = c(0.01, 0.01)
  )
}

plot_convergence <- function(hyper, species, path) {
  open_png(path, width = 9.2, height = 8.4)
  on.exit(finish_png(), add = TRUE)
  layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE), heights = c(1, 1.25))

  # Community hyperparameters: R-hat and effective sample size.
  base_par(c(4.4, 11.4, 3.0, 1.0))
  n_h <- nrow(hyper)
  y_h <- seq_len(n_h)
  rhat_hi <- max(hyper$rhat, species$comm_rhat, species$single_rhat, na.rm = TRUE)
  rhat_max <- max(1.07, rhat_hi + 0.015)
  plot(NA, xlim = c(0.98, rhat_max), ylim = c(0.4, n_h + 0.6),
       xlab = "R-hat", ylab = "", yaxt = "n")
  axis(2, at = y_h, labels = hyper$label, tick = FALSE, cex.axis = 0.85)
  abline(v = 1.05, col = COL_ORANGE_DK, lty = 2, lwd = 1.3)
  points(hyper$rhat, y_h, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.35, lwd = 0.7)
  title(main = "Community hyperparameters", cex.main = 1.05)
  mtext("Dashed line is R-hat = 1.05", side = 3, line = 0.15, cex = 0.75, col = COL_MUTED)

  base_par(c(4.4, 11.4, 3.0, 1.0))
  plot(NA, xlim = c(0, max(hyper$n_eff, na.rm = TRUE) * 1.08),
       ylim = c(0.4, n_h + 0.6),
       xlab = "Effective sample size", ylab = "", yaxt = "n")
  axis(2, at = y_h, labels = hyper$label, tick = FALSE, cex.axis = 0.85)
  points(hyper$n_eff, y_h, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.35, lwd = 0.7)
  title(main = "Community hyperparameters", cex.main = 1.05)

  # Species occupancy, both models.
  base_par(c(4.4, 6.2, 3.0, 1.0))
  n <- nrow(species)
  y <- seq(n, 1, by = -1)
  plot(NA, xlim = c(0.98, rhat_max), ylim = c(0.4, n + 0.6),
       xlab = "R-hat for species occupancy", ylab = "", yaxt = "n")
  axis(2, at = y, labels = species$species, tick = FALSE, cex.axis = 0.85)
  abline(v = 1.05, col = COL_MUTED, lty = 2, lwd = 1.2)
  points(species$single_rhat, y - 0.14, pch = 24, bg = COL_ORANGE, col = COL_INK, cex = 1.15, lwd = 0.6)
  points(species$comm_rhat, y + 0.14, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.2, lwd = 0.6)
  title(main = "Species occupancy", cex.main = 1.05)
  legend(
    "bottomright",
    legend = c("Community", "Single-species"),
    pch = c(21, 24), pt.bg = c(COL_BLUE, COL_ORANGE), col = COL_INK,
    pt.cex = 1.15, pt.lwd = 0.6, bty = "n", text.col = COL_INK, cex = 0.85
  )

  base_par(c(4.4, 6.2, 3.0, 1.0))
  neff_max <- max(species$comm_neff, species$single_neff, na.rm = TRUE)
  plot(NA, xlim = c(0, neff_max * 1.08), ylim = c(0.4, n + 0.6),
       xlab = "Effective sample size for species occupancy", ylab = "", yaxt = "n")
  axis(2, at = y, labels = species$species, tick = FALSE, cex.axis = 0.85)
  points(species$single_neff, y - 0.14, pch = 24, bg = COL_ORANGE, col = COL_INK, cex = 1.15, lwd = 0.6)
  points(species$comm_neff, y + 0.14, pch = 21, bg = COL_BLUE, col = COL_INK, cex = 1.2, lwd = 0.6)
  title(main = "Species occupancy", cex.main = 1.05)
}
