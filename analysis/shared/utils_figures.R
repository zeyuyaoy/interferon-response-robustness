suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

PAL <- c(mono = "#0072B2", nk = "#D55E00", ifnb = "#009E73", ifng = "#CC79A7", r848 = "#E69F00", ifnl = "#56B4E9",
         untreated = "#999999", reference = "#B8B8B8", primary = "#222222", secondary = "#737373",
         measured = "#222222", simulated = "#737373", grid = "#EBEBEB", decrease = "#5E3C99", increase = "#E66101")
FONT <- "Helvetica"
MM <- 1 / 25.4
LINEAGE <- c(mono = "Classical monocytes", nk = "NK cells")
STIM <- c(untreated = "Untreated", ifnb = "IFN-β", r848 = "R848", ifng = "IFN-γ")
LINEAGE_COLOURS <- setNames(PAL[c("mono", "nk")], LINEAGE)
CD14_COLOURS <- setNames(PAL[c("mono", "nk")], c("CD14⁺ monocytes", "NK cells"))
STIM_COLOURS <- setNames(PAL[c("untreated", "ifnb", "r848", "ifng")], STIM)
SIGN_COLOURS <- c("Monocyte > NK" = PAL[["mono"]], "NK > monocyte" = PAL[["nk"]])
sign_label <- function(x) factor(ifelse(x > 0, "Monocyte > NK", "NK > monocyte"), names(SIGN_COLOURS))
AXIS <- list(
  contrast = "Monocyte − NK induction (log₂)",
  convergence = "Variance reduction (log₂ untreated / stimulated)",
  stimulus_ratio = "Variance ratio (log₂ R848 / IFN-β)",
  score = "ISG programme score (log₂ CPM)"
)
DELTA_D <- quote(italic("δ")[italic(d)])
THETA <- quote(italic("θ"))
contrast_axis <- function(symbol) bquote("Monocyte − NK induction," ~ .(symbol) ~ "(log₂)")

pretty_label <- function(x) gsub("log2", "log₂", gsub("logCPM", "log₂ CPM", x))
minus_sign <- function(x) sub("-", "−", x, fixed = TRUE)
minus <- function(x) {
  out <- minus_sign(format(x, trim = TRUE, scientific = FALSE))
  out[is.na(x)] <- NA
  out
}
scale_x_continuous <- function(..., labels = minus) ggplot2::scale_x_continuous(..., labels = labels)
scale_y_continuous <- function(..., labels = minus) ggplot2::scale_y_continuous(..., labels = labels)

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

pdf_device <- if (capabilities("aqua")) {
  function(filename, width, height, bg, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg, ...)
} else grDevices::cairo_pdf

save_publication_figure <- function(plot, path, width_mm, height_mm, dpi = 600, export_path = path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  w <- width_mm * MM
  h <- height_mm * MM
  ggsave(paste0(path, ".svg"), plot, width = w, height = h, device = svglite::svglite, bg = "white")
  if (!is.null(export_path)) {
    dir.create(dirname(export_path), recursive = TRUE, showWarnings = FALSE)
    ggsave(paste0(export_path, ".pdf"), plot, width = w, height = h, device = pdf_device, bg = "white")
    ggsave(paste0(export_path, ".png"), plot, width = w, height = h, dpi = dpi, device = ragg::agg_png, bg = "white")
  }
}

assemble_collection <- function(panels, ...) {
  wrap_plots(panels, ...) +
    plot_annotation(tag_levels = "a", theme = theme(plot.background = element_rect(fill = "white", colour = NA))) &
    theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
}

save_png <- function(plot, path, w, h) ggsave(path, plot, width = w, height = h, dpi = 300, device = ragg::agg_png, bg = "white")

styled <- function(g, base) {
  g$theme <- theme_publication(base) + g$theme
  g
}

save_fig <- function(g, name, w, h, dir = CFG$figures_dir) {
  save_png(styled(g, 8), file.path(dir, paste0(name, ".png")), w, h)
  ST$figs[[name]] <- g
  ST$dims[[name]] <- c(w, h)
}

combine_figs <- function(gs, out, ncol = 2) {
  d <- ST$dims[names(gs)]
  rows <- split(seq_along(gs), (seq_along(gs) - 1) %/% ncol)
  row_width <- sapply(rows, function(r) sum(sapply(d[r], `[`, 1)))
  width <- max(row_width)
  gs <- Map(function(g, tag) styled(g, max(8, round(0.8 * width))) + labs(tag = tag), gs, letters[seq_along(gs)])
  heights <- sapply(seq_along(rows), function(k) max(sapply(d[rows[[k]]], `[`, 2)) * width / row_width[k])
  stacked <- lapply(rows, function(r) wrap_elements(full = wrap_plots(gs[r], nrow = 1, widths = sapply(d[r], `[`, 1))))
  save_png(wrap_plots(stacked, ncol = 1, heights = heights), out, width, sum(heights))
}
