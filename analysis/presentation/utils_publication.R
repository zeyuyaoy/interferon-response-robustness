suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

PAL <- c(mono = "#0072B2", nk = "#D55E00", ifnb = "#009E73", ifng = "#CC79A7", r848 = "#E69F00", ifnl = "#56B4E9",
         untreated = "#999999", reference = "#B8B8B8", primary = "#222222", secondary = "#737373",
         measured = "#222222", simulated = "#737373", grid = "#EBEBEB", decrease = "#5E3C99", increase = "#E66101")
FONT <- "Arial"
MM <- 1 / 25.4
WIDTH <- c(single = 89, mid = 120, double = 183)
LINEAGE <- c(mono = "Classical monocytes", nk = "NK cells")
STIM <- c(untreated = "Untreated", ifnb = "IFN-β", r848 = "R848", ifng = "IFN-γ")
LINEAGE_COLOURS <- setNames(PAL[c("mono", "nk")], LINEAGE)
STIM_COLOURS <- setNames(PAL[c("untreated", "ifnb", "r848", "ifng")], STIM)
SIGN_COLOURS <- c("Monocyte > NK" = PAL[["mono"]], "NK > monocyte" = PAL[["nk"]])
sign_label <- function(x) factor(ifelse(x > 0, "Monocyte > NK", "NK > monocyte"), names(SIGN_COLOURS))
AXIS <- list(
  contrast = "Monocyte − NK induction (log₂)",
  convergence = "Variance reduction (log₂ untreated / stimulated)",
  stimulus_ratio = "Variance ratio (log₂ R848 / IFN-β)",
  score = "ISG programme score (log₂ CPM)"
)

theme_publication <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) + theme(
    text = element_text(colour = PAL[["primary"]]),
    axis.text = element_text(size = base, colour = PAL[["primary"]]),
    axis.title = element_text(size = base + 1),
    axis.line = element_line(linewidth = 0.3, colour = PAL[["primary"]]),
    axis.ticks = element_line(linewidth = 0.3, colour = PAL[["primary"]]),
    axis.ticks.length = unit(1.5, "pt"),
    strip.background = element_blank(),
    strip.text = element_text(size = base, hjust = 0, margin = margin(b = 2)),
    legend.title = element_blank(),
    legend.text = element_text(size = base),
    legend.key.size = unit(8, "pt"),
    legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(3, "pt"),
    panel.spacing = unit(6, "pt"),
    plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
    plot.tag = element_text(size = base + 2, face = "bold"),
    plot.tag.position = "topleft",
    plot.margin = margin(3, 4, 3, 3),
    plot.background = element_rect(fill = "white", colour = NA)
  )
}

ref_line <- function(at = 0, axis = "x") {
  if (axis == "x") geom_vline(xintercept = at, linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]])
  else geom_hline(yintercept = at, linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]])
}

format_interval <- function(estimate, lo, hi, digits = 2) {
  f <- paste0("%.", digits, "f")
  sprintf(paste0(f, " (", f, " to ", f, ")"), estimate, lo, hi)
}

pdf_device <- if (capabilities("aqua")) {
  function(filename, width, height, bg, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg, ...)
} else grDevices::cairo_pdf

save_publication_figure <- function(plot, path, width_mm, height_mm, dpi = 600) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  w <- width_mm * MM
  h <- height_mm * MM
  ggsave(paste0(path, ".svg"), plot, width = w, height = h, device = svglite::svglite, bg = "white")
  ggsave(paste0(path, ".pdf"), plot, width = w, height = h, device = pdf_device, bg = "white")
  ggsave(paste0(path, ".png"), plot, width = w, height = h, dpi = dpi, device = ragg::agg_png, bg = "white")
  invisible(paste0(path, c(".svg", ".pdf", ".png")))
}

assemble_collection <- function(panels, ...) {
  wrap_plots(panels, ...) +
    plot_annotation(tag_levels = "a", theme = theme(plot.background = element_rect(fill = "white", colour = NA))) &
    theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
}
