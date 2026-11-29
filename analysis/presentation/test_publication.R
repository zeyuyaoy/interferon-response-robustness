src <- readLines("analysis/presentation/fig_publication.R")
m <- utils::read.csv("results/presentation/figure_manifest.csv", stringsAsFactors = FALSE)
files <- unlist(lapply(sub("\\.\\{svg,pdf,png\\}$", "", m$path), paste0, c(".svg", ".pdf", ".png")))
svg <- grep("\\.svg$", files, value = TRUE)
checks <- c(
  "every manifest asset exists" = all(file.exists(files) & file.size(files) > 0),
  "no colour literals outside utils_publication.R" = !any(grepl("#[0-9A-Fa-f]{6}", src)),
  "no titles, subtitles or captions" = !any(grepl("ggtitle|labs\\([^)]*(title|subtitle|caption) *=|plot_annotation\\([^)]*(title|caption)", src)),
  "every collection panel is an individual figure" = all(unlist(lapply(strsplit(gsub("[a-z]=", "", m$panels[m$panels != ""]), "; "), function(p) p %in% m$name))),
  "jitter is seeded" = all(grepl("seed", grep("position_jitter", src, value = TRUE))),
  "PNG exported at 600 dpi" = all(vapply(seq_len(nrow(m)), function(i) abs(ncol(png::readPNG(paste0(sub("\\.\\{svg,pdf,png\\}$", "", m$path[i]), ".png"))) - m$width_mm[i] / 25.4 * 600) < 2, TRUE)),
  "SVG text uses Arial" = all(vapply(svg, function(f) !any(grepl("font-family", readLines(f, warn = FALSE))) || any(grepl("Arial", readLines(f, warn = FALSE))), TRUE))
)
print(checks)
stopifnot(all(checks))
