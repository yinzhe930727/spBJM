# Panel B varies sample size. Panel C varies effect strength. The ten
# moderate settings at n = 200 appear in both panels.
screening_figure <- function(rates, dest) {
  root <- file.path(dest, "plot_checks")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  cowplot::set_null_device("agg")
  null <- as.data.frame(rates[is.na(mechanism)])
  sample <- as.data.frame(rates[level == "moderate"])
  effect <- as.data.frame(rates[n == 200 & !is.na(mechanism)])
  stopifnot(nrow(null) == 2, nrow(sample) == 30, nrow(effect) == 30)
  order <- c("nu0", "nu1", "gamma", "delta", "combined")
  headings <- c(
    nu0 = "Mean\nintercept", nu1 = "Mean\nslope",
    gamma = "Random effect\nscale", delta = "Residual\nvariance",
    combined = "Combined\nalternative"
  )
  colours <- c(standard = "#0072B2", heavy = "#D55E00")
  legend_labels <- c(standard = "Standard censoring (~28%)", heavy = "Heavy censoring (~50%)")
  scales <- function(p, palette, lines = TRUE) {
    p <- p + scale_colour_manual(values = palette, labels = legend_labels) +
      scale_shape_manual(values = c(standard = 21, heavy = 24), labels = legend_labels) +
      scale_fill_manual(values = palette, labels = legend_labels)
    if (lines) {
      p <- p + scale_linetype_manual(
        values = c(standard = "solid", heavy = "22"), labels = legend_labels
      )
    }
    p
  }
  power_row <- function(z, kind, palette) {
    z$mechanism <- factor(z$mechanism, order)
    z$censoring <- factor(z$censoring, c("standard", "heavy"))
    z$x <- if (kind == "sample_size") z$n else z$strength_order
    z <- z[order(z$mechanism, z$censoring, z$x), ]
    is_sample <- kind == "sample_size"
    middle <- if (is_sample) 200 else 2
    band <- if (is_sample) 15 else .30
    p <- ggplot(z, aes(x, rate, group = censoring)) +
      annotate("rect",
        xmin = middle - band, xmax = middle + band,
        ymin = -Inf, ymax = Inf, fill = "#F0F0F0", colour = NA
      ) +
      geom_hline(yintercept = .05, linewidth = .28, linetype = "dashed", colour = "#888888") +
      geom_line(aes(colour = censoring, linetype = censoring), linewidth = .22) +
      geom_errorbar(
        aes(
          ymin = mc_lower, ymax = mc_upper, colour = censoring,
          linewidth = I(ifelse(censoring == "standard", .25, .14))
        ),
        width = if (is_sample) 24 else .15, show.legend = FALSE
      ) +
      geom_point(aes(fill = censoring, shape = censoring),
        size = ifelse(z$censoring == "standard", 1.8, 1.6), colour = "white", stroke = .20
      ) +
      facet_grid(cols = vars(mechanism), labeller = labeller(mechanism = headings)) +
      scale_x_continuous(
        breaks = if (is_sample) c(100, 200, 500) else c(1, 2, 3),
        labels = if (is_sample) c("100", "200", "500") else c("Mild", "Mod.", "Strong"),
        limits = if (is_sample) c(85, 515) else c(.75, 3.25),
        expand = expansion(mult = 0)
      ) +
      scale_y_continuous(
        breaks = c(0, .25, .5, .75, 1),
        labels = c("0", "0.25", "0.5", "0.75", "1"),
        limits = c(0, 1.03), expand = expansion(mult = 0)
      ) +
      labs(
        x = if (is_sample) "Sample size, n" else "Effect strength (mechanism-specific)",
        y = "Rejection proportion", colour = NULL, fill = NULL, shape = NULL, linetype = NULL
      ) +
      theme_manuscript(base_size = 9) +
      theme(
        axis.text = element_text(size = 9, family = "sans"), axis.title = element_text(size = 9),
        axis.title.x = element_text(margin = margin(t = 5)),
        axis.title.y = element_text(margin = margin(r = 5)),
        panel.spacing.x = grid::unit(16, "pt"),
        strip.background = element_blank(),
        strip.text.x = element_text(
          size = 9, family = "sans", face = "bold", lineheight = .95,
          margin = margin(b = 7, t = 3)
        ),
        legend.position = "bottom", legend.text = element_text(size = 9),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(0, 7, 2, 3)
      )
    if (is_sample) p <- p + theme(axis.text.x = element_text(size = 9, family = "sans", angle = 90, hjust = 1, vjust = .5))
    if (!is_sample) p <- p + theme(strip.text.x = element_blank())
    p <- scales(p, palette)
    built <- ggplot_build(p)$data
    points <- built[[5]]
    bars <- built[[4]]
    stopifnot(
      identical(as.numeric(points$x), as.numeric(z$x)),
      identical(as.numeric(points$y), as.numeric(z$rate)),
      identical(as.numeric(bars$ymin), as.numeric(z$mc_lower)),
      identical(as.numeric(bars$ymax), as.numeric(z$mc_upper)),
      all(points$shape == ifelse(z$censoring == "standard", 21, 24))
    )
    if (identical(palette, colours)) {
      write.csv(
        cbind(
          z[c(
            "scenario_id", "mechanism", "n", "level", "censoring",
            "rejections", "requested", "evaluable", "unresolved"
          )],
          points[c("x", "y", "shape", "fill")],
          mc_lower = bars$ymin, mc_upper = bars$ymax
        ),
        file.path(root, paste0("built_", kind, "_points.csv")),
        row.names = FALSE
      )
    }
    p
  }
  null_strip <- function(palette) {
    z <- null
    z$censoring <- factor(z$censoring, c("standard", "heavy"))
    z$y <- ifelse(z$censoring == "standard", 1.30, .70)
    p <- ggplot(z, aes(rate, y)) +
      geom_vline(xintercept = .05, linewidth = .3, linetype = "dashed", colour = "#888888") +
      geom_segment(aes(x = mc_lower, xend = mc_upper, yend = y, colour = censoring), linewidth = .45) +
      geom_point(aes(fill = censoring, shape = censoring),
        size = 2.3, colour = "white", stroke = .20
      ) +
      geom_text(aes(x = .005, label = sprintf("%d/500 = %.3f", rejections, rate)),
        hjust = 0, family = "sans", size = 9 / 2.845, colour = "#333333"
      ) +
      scale_x_continuous(
        breaks = c(0, .025, .05, .075, .10),
        labels = c("0", "0.025", "0.050", "0.075", "0.100"),
        limits = c(0, .1), expand = expansion(mult = .015)
      ) +
      scale_y_continuous(limits = c(.35, 1.65), breaks = NULL, expand = expansion(mult = 0)) +
      labs(x = "Null rejection proportion (zoomed scale)", y = NULL) +
      theme_manuscript(base_size = 9) +
      theme(
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(), axis.text = element_text(size = 9, family = "sans"),
        axis.title.x = element_text(size = 9, margin = margin(t = 4)),
        legend.position = "none", plot.margin = margin(0, 7, 2, 3)
      )
    p <- scales(p, palette, FALSE)
    b <- ggplot_build(p)$data
    stopifnot(
      identical(as.numeric(b[[3]]$x), as.numeric(z$rate)),
      identical(as.numeric(b[[2]]$x), as.numeric(z$mc_lower)),
      identical(as.numeric(b[[2]]$xend), as.numeric(z$mc_upper))
    )
    if (identical(palette, colours)) {
      write.csv(
        cbind(z[c("scenario_id", "censoring", "rejections")],
          b[[3]][c("x", "y", "shape", "fill")],
          mc_lower = b[[2]]$x, mc_upper = b[[2]]$xend
        ),
        file.path(root, "built_null_points.csv"),
        row.names = FALSE
      )
    }
    p
  }
  row_heading <- function(text) {
    ggdraw() + draw_label(text,
      x = .008, y = .55,
      hjust = 0, size = 9, fontface = "bold", fontfamily = "sans", colour = "#222222"
    )
  }
  make_figure <- function(palette = colours) {
    b <- power_row(sample, "sample_size", palette)
    c <- power_row(effect, "effect_strength", palette)
    legend <- get_plot_component(b, "guide-box-bottom")
    aligned <- align_plots(null_strip(palette), b + theme(legend.position = "none"),
      c + theme(legend.position = "none"),
      align = "v", axis = "lr"
    )
    note <- ggdraw() + draw_label("500 scheduled simulations per setting | 95% Monte Carlo intervals\nNominal level 0.05",
      x = .008, y = .55, hjust = 0, size = 9, fontfamily = "sans", colour = "#666666"
    )
    plot_grid(row_heading("A  Null calibration, n = 200"), aligned[[1]],
      row_heading("B  Power by sample size, moderate effects"), aligned[[2]],
      row_heading("C  Power by effect strength, n = 200"), aligned[[3]],
      legend, note,
      ncol = 1,
      rel_heights = c(.24, .86, .25, 2.05, .25, 1.8, .40, .42)
    )
  }
  figure <- make_figure()
  save_manuscript_figure(figure, "figure2_screening", dest, 6.5, 6.1)
}
