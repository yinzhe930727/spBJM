# Reusable style for manuscript figures. All sizes are specified at print size.
# This file controls presentation only; it never estimates a statistical model.
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

FIGURE_COLOURS <- c(
  blue = "#0072B2", orange = "#D55E00", ink = "#222222",
  secondary = "#666666", guide = "#B5B5B5", grid = "#E7E7E7"
)

theme_manuscript <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(colour = FIGURE_COLOURS[["ink"]]),
      axis.text = element_text(size = 9, colour = FIGURE_COLOURS[["ink"]]),
      axis.title = element_text(size = 9),
      axis.line = element_line(linewidth = 0.25, colour = "#666666"),
      axis.ticks = element_line(linewidth = 0.25, colour = "#666666"),
      axis.ticks.length = grid::unit(2.5, "pt"),
      panel.grid.major.y = element_line(linewidth = 0.20, colour = FIGURE_COLOURS[["grid"]]),
      plot.title = element_text(size = 9, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 9, colour = FIGURE_COLOURS[["secondary"]]),
      legend.title = element_blank(),
      legend.text = element_text(size = 9),
      legend.key.size = grid::unit(11, "pt"),
      plot.margin = margin(5, 5, 3, 3)
    )
}

save_manuscript_figure <- function(plot, stem, out_dir, width, height) {
  # Cairo preserves text and paths as vector objects; ragg supplies raster previews.
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot,
    width = width, height = height, units = "in", bg = "white",
    device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf, family = "sans"
  )
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot,
    width = width, height = height, units = "in", bg = "white",
    dpi = 600, device = ragg::agg_png
  )
}
