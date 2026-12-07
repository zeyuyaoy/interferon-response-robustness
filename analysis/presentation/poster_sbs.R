AUTHOR <- "Zeyu Yao"
AFFILIATION <- "[Affiliation]"
ZOOM <- 2.7
PAGE <- c(594, 841) / ZOOM
M <- 6
FULL <- PAGE[1] - 2 * M
COL <- (FULL - 6) / 2
LEFT <- M
RIGHT <- M + COL + 6

pt <- function(a1) a1 / ZOOM
mm <- function(x) grid::unit(x, "mm")

box <- function(x, y, w, h, fill) grid::grid.rect(mm(x), mm(PAGE[2] - y), mm(w), mm(h), just = c("left", "top"), gp = grid::gpar(fill = fill, col = NA))

write_text <- function(text, x, y, w, size = 24, col = PAL[["primary"]], face = "plain", gap = 1.15) {
  gp <- grid::gpar(fontfamily = FONT, fontsize = pt(size), col = col, fontface = face)
  width <- function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "mm", valueOnly = TRUE)
  step <- pt(size) * 0.3528 * gap
  for (paragraph in text) {
    words <- strsplit(paragraph, " ")[[1]]
    line <- words[1]
    lines <- character()
    for (word in words[-1]) {
      if (width(paste(line, word)) > w) {
        lines <- c(lines, line)
        line <- word
      } else line <- paste(line, word)
    }
    for (l in c(lines, line)) {
      grid::grid.text(l, mm(x), mm(PAGE[2] - y), just = c("left", "top"), gp = gp)
      y <- y + step
    }
    y <- y + step * 0.25
  }
  y
}

heading <- function(text, x, y, w, size = 34) {
  box(x, y, w, 0.8, PAL[["nk"]])
  write_text(text, x, y + 2.2, w, size, face = "bold", gap = 1.05)
}

place <- function(plot, x, y, w, h) {
  print(plot + theme(plot.margin = margin(1, 1, 1, 1)), vp = grid::viewport(mm(x), mm(PAGE[2] - y), mm(w), mm(h), just = c("left", "top")))
}

panel_contrast <- function(x, y) {
  place(figure$monocyte_nk_contrast + labs(x = "Monocyte − NK induction (log2)"), x, y, 121, 66)
  place(figure$lineage_difference_decomposition + theme(axis.text.y = element_blank(), axis.title.x = element_text(hjust = 0.5)) + labs(x = "Monocyte − NK difference (log2 CPM)"), x + 122, y, FULL - 122, 66)
}

panel_spread <- function(x, y) {
  place(figure$donor_scores_untreated_ifnb + labs(y = "ISG score (log2 CPM)"), x, y, 64, 60)
  place(figure$whole_blood_scores + labs(y = "NanoString score (log2)", subtitle = NULL), x + 65, y, COL - 65, 60)
  write_text("PBMC, GSE181897 (n = 39)", x + 8, y + 60.5, 58, 20, face = "bold")
  write_text("Whole blood (n = 25)", x + 70, y + 60.5, 32, 20, face = "bold")
}

panel_stimuli <- function(x, y) {
  place(figure$nk_ifnb_r848_scores + labs(y = "NK ISG score (log2 CPM)"), x, y, COL, 53)
  place(figure$ifnb_r848_variance_ratio + labs(x = "NK variance ratio (log2 R848 / IFN-β)"), x, y + 54, COL, 28)
}

draw_poster <- function() {
  box(0, 0, PAGE[1], 38, PAL[["primary"]])
  box(0, 38, PAGE[1], 1.5, PAL[["nk"]])
  write_text(c("Analytical robustness and context dependence of", "cell-type-specific interferon-β responses"), M, 5, FULL, 58, "white", "bold", 1.1)
  write_text(paste0(AUTHOR, "  ·  ", AFFILIATION, "  ·  Singapore Bioscience Symposium 2026"), M, 30, FULL, 24, "white")

  y <- heading("Research questions", LEFT, 43, COL, 32)
  write_text("Interferon-β (IFN-β) induces a shared set of interferon-stimulated genes (ISGs) across the peripheral blood mononuclear cell (PBMC) types evaluated by Rigby et al. (2026). We asked whether classical monocytes show greater induction than natural killer (NK) cells across analytical specifications and experimental contexts, and whether IFN-β changes the spread of ISG expression across donors.", LEFT, y, COL, 22)
  y <- heading("Study design and measurement", RIGHT, 43, COL, 32)
  write_text(c("We summed single-cell counts within donor, lineage and condition and treated donors as the units of replication. We averaged normalised log2 counts per million (CPM) over ten ISGs (TMM factors fitted by lineage, prior count 2).",
               "Induction R = stimulated score − untreated score. The monocyte-minus-NK induction contrast is the difference in R between lineages."), RIGHT, y, COL, 22)

  y <- heading("The lineage contrast depended on the experimental setting", M, 77, FULL)
  write_text("Points represent donors; diamonds give means with 95% donor t-intervals. Positive values denote greater induction in monocytes.", M, y, FULL, 22)
  panel_contrast(M, y + 5)
  y <- write_text("Untreated lineage differences varied more across the studied settings than stimulated differences on their respective assay scales. A ceiling on stimulated levels alone would produce this pattern, so it is not evidence of baseline biology. In HIRISA, preparation and Flex batch were confounded.", M, y + 72, FULL, 22)

  top <- y + 1
  y <- heading("IFN-β reduced observed donor dispersion in two PBMC cohorts", LEFT, top, COL, 30)
  panel_spread(LEFT, y)
  write_text(c("C = log2[Var(untreated) / Var(IFN-β)], with 95% paired donor bootstrap intervals. Positive C denotes lower variance after IFN-β.",
               "GSE181897: C = 4.36 (3.49 to 5.32) in classical monocytes and 3.87 (3.08 to 4.72) in NK cells.",
               "Human Cytokine Dictionary (n = 12): C = 5.63 (4.18 to 7.15) and 6.61 (4.87 to 8.70), respectively.",
               "Whole blood (GSE85176): C = 0.27 (−1.00 to 1.39).",
               "Measurement-aware validation was confined to GSE181897. In NK cells, the count model failed its stability rules."), LEFT, y + 65, COL, 20)

  y <- heading("Equivalent NK means accompanied different variances after IFN-β and R848", RIGHT, top, COL, 30)
  panel_stimuli(RIGHT, y)
  write_text(c("Among 37 GSE181897 donors, the R848-minus-IFN-β mean NK score difference was −0.071 (−0.205 to 0.063), within the prespecified equivalence margin of ±0.5 log2 units.",
               "The observed R848 variance was 7.45-fold higher: L = log2[Var(R848) / Var(IFN-β)] = 2.90 (1.56 to 4.04). The locked transfer criteria were unmet in whole blood: L = −0.10 (−1.16 to 1.09)."), RIGHT, y + 83, COL, 20)

  foot <- PAGE[2] - 35
  box(0, foot, PAGE[1], 35, "#EEF2F8")
  box(0, foot, PAGE[1], 1, PAL[["nk"]])
  y <- write_text("Conclusions", LEFT, foot + 3, COL, 30, face = "bold")
  write_text(c("The untreated transcriptional state contributed to the size and direction of measured lineage differences.",
               "IFN-β reduced observed donor dispersion in two PBMC cohorts.",
               "Two stimuli can yield equivalent group mean ISG scores and different between-donor variances."), LEFT, y, COL, 22)
  y <- write_text("Limitations", RIGHT, foot + 3, COL, 26, face = "bold")
  y <- write_text("This is an exploratory secondary analysis. Across cohorts, health status, preparation, exposure and assay differed together. GSE96583 pooled samples by condition, confounding stimulation with processing. The RNA endpoints cannot distinguish heterogeneity in upstream cytokine exposure from heterogeneity in cellular sensitivity.", RIGHT, y, COL, 18)
  write_text("Data: GSE96583 (Kang et al. 2018), GSE181897, GSE226572, GSE85176, HIRISA GSE306664, Human Cytokine Dictionary (doi:10.64898/2025.12.12.693897). Code: github.com/zeyuyaoy/interferon-response-robustness", RIGHT, y + 0.5, COL, 16)
}

poster_dir <- file.path(OUT, "collections", "poster")
small <- tempfile(fileext = ".pdf")
pdf_device(small, PAGE[1] * MM, PAGE[2] * MM, "white")
grid::grid.newpage()
draw_poster()
invisible(grDevices::dev.off())
a1 <- file.path(poster_dir, "sbs2026.pdf")
stopifnot(system2("pdftocairo", c("-pdf", "-paperw", "1684", "-paperh", "2384", "-expand", shQuote(small), shQuote(a1))) == 0)
stopifnot(system2("pdftocairo", c("-png", "-singlefile", "-r", "300", shQuote(a1), shQuote(sub("\\.pdf$", "", a1)))) == 0)
stopifnot(system2("pdftocairo", c("-svg", shQuote(a1), shQuote(sub("pdf$", "svg", a1)))) == 0)

panels <- list(
  poster_1_contrast_by_setting = list(draw = panel_contrast, size = c(FULL, 66)),
  poster_2_donor_spread = list(draw = panel_spread, size = c(COL, 65)),
  poster_3_nk_ifnb_r848 = list(draw = panel_stimuli, size = c(COL, 82))
)
for (name in names(panels)) {
  k <- panels[[name]]
  PAGE <- k$size + 4
  path <- file.path(OUT, "sbs", name)
  svglite::svglite(paste0(path, ".svg"), width = PAGE[1] * MM, height = PAGE[2] * MM, bg = "white")
  grid::grid.newpage()
  k$draw(2, 2)
  invisible(grDevices::dev.off())
  ragg::agg_png(paste0(path, ".png"), width = PAGE[1], height = PAGE[2], units = "mm", res = 300 * ZOOM, background = "white")
  grid::grid.newpage()
  k$draw(2, 2)
  invisible(grDevices::dev.off())
}
