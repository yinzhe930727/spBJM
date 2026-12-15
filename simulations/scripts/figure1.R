# Section 4.2. At V = 0.5, event time U is exponential with rate exp(0.3 V) / 6.
# Y(t) = 1 + 0.5 V + {0.15 + 0.075 a (U - 4)} t + b0 + b1 t + e(t).
# Independent normal terms b0, b1 and e(t) have SDs 0.6, 0.12 and 0.6.
# Return the density of Y(6) given the fixed history and U > lower.
# The 160 nodes for this integral are separate from the fitting quadrature.
# The five history values follow 1.25 + 0.15 * time, the mean at a = 0.
# With lower = 6 we condition on survival to prediction time. With lower = 2
# we include extrapolated values for events between years 2 and 6.
target_density <- function(a, lower, grid, nodes = 160L) {
  time <- seq(0, 2, by = 0.5)
  history <- c(1.25, 1.325, 1.4, 1.475, 1.55)
  v <- 0.5
  target <- 6
  design <- cbind(1, time)
  future <- c(1, target)
  G <- diag(c(0.6^2, 0.12^2))
  noise <- 0.6^2
  covariance <- design %*% G %*% t(design) + diag(noise, length(time))
  precision <- solve(covariance)
  # Conditional Gaussian regression of the year-6 value on earlier measurements.
  # The covariance is common across event times, so we compute this only once.
  gain <- drop(future %*% G %*% t(design) %*% precision)
  variance <- drop(future %*% G %*% future + noise - gain %*% design %*% G %*% future)

  # Transform the quadrature interval (0, 1) to (lower, infinity).
  # The log weights combine the event density, Jacobian and history likelihood.
  q <- statmod::gauss.quad(nodes, kind = "legendre")
  x <- (q$nodes + 1) / 2
  u <- lower + x / (1 - x)
  slope <- 0.15 + 0.075 * a * (u - 4)
  intercept <- 1 + 0.5 * v
  residual <- history - (intercept + outer(time, slope))
  log_weight <- log(q$weights / 2) - exp(0.3 * v) * u / 6 - 2 * log1p(-x) -
    colSums(residual * (precision %*% residual)) / 2
  # Shift before exponentiating to avoid underflow. Constants common to all
  # event times cancel when the mixture weights are normalized below.
  weight <- exp(log_weight - max(log_weight))
  means <- intercept + target * slope + drop(gain %*% residual)
  components <- outer(grid, means, function(y, mu) dnorm(y, mu, sqrt(variance)))
  drop(components %*% (weight / sum(weight)))
}

# Plot one fitted density per replicate. A marker's later measurements never
# enter the conditioning history, which always ends at study year 2.
biomarker_figure <- function(f, dest) {
  strengths <- c(0, 0.5, 1, 2)
  grid <- (-300:900) / 50
  oracle <- rbindlist(lapply(strengths, function(aa) {
    rbind(
      data.table(
        a = aa, conditioning = "proposed", y = grid,
        density = target_density(aa, 6, grid)
      ),
      data.table(
        a = aa, conditioning = "extrapolation", y = grid,
        density = target_density(aa, 2, grid)
      )
    )
  }))
  # Both modes use the same generating model, so check its targets in both.
  historical <- fread("reference_results/future/oracle.csv")[arm == "original"]
  historical[, y := round(y, 2)]
  joined <- merge(oracle, historical, by = c("a", "conditioning", "y"))
  message(
    "Largest difference from archived target densities: ",
    signif(max(abs(joined$density.x - joined$density.y)), 4)
  )
  stopifnot(
    nrow(joined) == 8 * length(grid),
    max(abs(joined$density.x - joined$density.y)) < 1e-8
  )
  fwrite(oracle, file.path(dest, "figure1_targets.csv"))
  stopifnot(nrow(f) == 800L * length(grid), all(is.finite(f$density)), all(f$density >= 0))
  setorder(f, a, n, replicate, y)
  stopifnot(all(abs(f$y - rep(grid, times = 800)) < 1e-10))
  counts <- f[, .N, by = .(a, n, replicate)]
  stopifnot(nrow(counts) == 800, all(counts$N == length(grid)))
  fwrite(counts, file.path(dest, "figure1_grid_counts.csv"))
  curves <- list()
  for (aa in strengths) {
    for (nn in c(500, 2000)) {
      cell <- f[a == aa & n == nn]
      stopifnot(identical(sort(unique(as.integer(cell$replicate))), 1:100))
      curves[[paste(aa, nn)]] <- split(cell$density, cell$replicate)
    }
  }
  draw <- function() {
    par(
      family = "sans", oma = c(0, 0, 0, 0), mgp = c(1.65, .45, 0), tcl = -.22, las = 1,
      cex.axis = .8, cex.lab = .85, xaxs = "i", yaxs = "i", lwd = .65
    )
    layout(matrix(c(1, 1, 2, 3, 4, 5), 3, 2, byrow = TRUE), heights = c(.62, 2.12, 2.12))
    par(mar = c(0, 0, 0, 0))
    plot.new()
    legend("center",
      legend = c(
        "Future at risk (ground-truth density)", "Landmark at risk",
        "spBJM: 100 individual fits, n = 500", "spBJM: 100 individual fits, n = 2000"
      ),
      col = c("#0072B2", "#D55E00", "#CC79A7", "#009E73"), lty = c(1, 2, 1, 1),
      lwd = c(1.5, 1.5, .8, .8), bty = "n", cex = .78, ncol = 2, x.intersp = .7, y.intersp = 1.05, seg.len = 2.4
    )
    for (ii in seq_along(c(0, .5, 1, 2))) {
      aa <- c(0, .5, 1, 2)[ii]
      par(mar = c(2.95, 3.25, 1.9, .75))
      plot(NA, xlim = c(-2, 11), ylim = c(0, .5), xlab = "Future biomarker value at t = 6", ylab = "Density", axes = FALSE)
      axis(1, at = seq(-2, 10, 2))
      axis(2, at = seq(0, .5, .1))
      box(bty = "l")
      mtext(sprintf("%s  Association strength a = %g", LETTERS[ii], aa), side = 3, line = .45, adj = 0, font = 2, cex = .85)
      for (nn in c(500, 2000)) {
        col <- if (nn == 500) "#CC79A7" else "#009E73"
        alpha <- if (nn == 500) .18 else .22
        for (yy in curves[[paste(aa, nn)]]) lines(grid, yy, col = adjustcolor(col, alpha.f = alpha), lwd = .45)
      }
      tr <- oracle[a == aa & conditioning == "proposed"][order(y)]
      ex <- oracle[a == aa & conditioning == "extrapolation"][order(y)]
      lines(tr$y, tr$density, col = "#0072B2", lwd = 1.5)
      lines(ex$y, ex$density, col = "#D55E00", lwd = 1.5, lty = 2)
    }
  }
  pdf(file.path(dest, "figure1_density.pdf"), width = 7, height = 5.2, useDingbats = FALSE)
  draw()
  dev.off()
  ragg::agg_png(file.path(dest, "figure1_density.png"), width = 2100, height = 1560, res = 300)
  draw()
  dev.off()
}
