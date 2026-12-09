src <- readLines("analysis/figures/figures.R")
m <- utils::read.csv("results/figures/manifest.csv", stringsAsFactors = FALSE)
individual <- m$tier == "individual"
collections <- sub("\\.\\{svg,pdf,png\\}$", "", m$path[!individual])
svg <- c(m$path[individual], paste0(collections, ".svg"))
png <- paste0(collections, ".png")
files <- c(svg, png, paste0(collections, ".pdf"))
checks <- c(
  "every manifest asset exists" = all(file.exists(files) & file.size(files) > 0),
  "no colour literals outside shared/utils_figures.R" = !any(grepl("#[0-9A-Fa-f]{6}", unlist(lapply(setdiff(list.files("analysis", "\\.R$", recursive = TRUE, full.names = TRUE), "analysis/shared/utils_figures.R"), readLines)))),
  "no titles, subtitles or captions" = !any(grepl("ggtitle|labs\\([^)]*(title|subtitle|caption) *=|plot_annotation\\([^)]*(title|caption)", src)),
  "every collection panel is an individual figure" = all(unlist(lapply(strsplit(gsub("[a-z]=", "", m$panels[m$panels != ""]), "; "), function(p) p %in% m$name))),
  "jitter is seeded" = all(grepl("seed", grep("position_jitter", src, value = TRUE))),
  "collection PNGs exported at 600 dpi" = all(vapply(seq_along(png), function(i) abs(ncol(png::readPNG(png[i])) - m$width_mm[!individual][i] / 25.4 * 600) < 2, TRUE)),
  "SVG text uses Helvetica" = all(vapply(svg, function(f) !any(grepl("font-family", readLines(f, warn = FALSE))) || any(grepl("Helvetica", readLines(f, warn = FALSE))), TRUE))
)
print(checks)
stopifnot(all(checks))
