base_f <- "release/checksums.sha256"
f <- "release/checksums_stimulated_state.sha256"
b <- read.table(base_f, col.names = c("h", "p"), colClasses = "character")
b <- b[file.exists(b$p), ]
shared <- c("README.md", "analysis/inputs/manifest.txt", "release/software_versions.tsv",
            "analysis/primary-contrast/normalisation_diagnostics.R")
k <- b$p %in% shared
b$h[k] <- unname(tools::sha256sum(b$p[k]))
writeLines(paste0(b$h, "  ", b$p), base_f)
p <- sort(unique(c(".gitignore", "LICENSE", "README.md",
                   unlist(lapply(c("analysis", "results", "references", "release", "reports"), list.files,
                                 recursive = TRUE, full.names = TRUE)))))
p <- setdiff(p, c(base_f, f))
h <- unname(tools::sha256sum(p))
stopifnot(!anyNA(h))
keep <- !(p %in% b$p) | h != b$h[match(p, b$p)]
writeLines(paste0(h[keep], "  ", p[keep]), f)
cat(sum(keep), "post-v1.5.0 files checksummed;", sum(k), "shared files refreshed in", base_f, "\n")
