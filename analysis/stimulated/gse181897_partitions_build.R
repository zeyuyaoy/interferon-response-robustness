suppressPackageStartupMessages(library(rhdf5))
F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"
OUT <- "cache/stimulated_state/gse181897_partitions.rds"
CHUNK <- 4000L
CONDS <- c("C", "B", "R")
LAYOUTS <- expand.grid(seed = 1:3, frac = c(0.5, 0.3))

cats <- h5ls(F)$name[h5ls(F)$group == "/obs/__categories"]
rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
o <- data.frame(lapply(setNames(nm = c("cond", "ct2", "exp_id", "batch")), rd))
genes <- as.character(h5read(F, "var/_index"))
ip <- as.numeric(h5read(F, "X/indptr"))

sel <- which(o$ct2 %in% c("cM", "NK") & o$cond %in% CONDS)
key <- paste(o$exp_id[sel], c(cM = "mono", NK = "nk")[o$ct2[sel]], o$cond[sel], sep = "|")
cols <- list()
for (i in seq_len(nrow(LAYOUTS))) {
  set.seed(20261127L + 1000L * LAYOUTS$seed[i] + round(100 * LAYOUTS$frac[i]))
  part <- integer(length(sel))
  for (k in split(seq_along(sel), key)) {
    n1 <- max(1L, round(LAYOUTS$frac[i] * length(k)))
    part[k] <- sample(c(rep(1L, n1), rep(2L, length(k) - n1)))[seq_along(k)]
  }
  pk <- factor(paste(key, part, sep = "|"))
  ci <- integer(nrow(o)); ci[sel] <- as.integer(pk)
  cols[[i]] <- list(index = ci, levels = levels(pk), n_cells = as.integer(table(pk)[levels(pk)]))
}
sel2 <- which(o$cond %in% CONDS & !o$ct2 %in% c("Mitotic", "PB", "HSC", "M_cDC_PMA/I"))
pk2 <- factor(paste(o$exp_id[sel2], o$ct2[sel2], o$cond[sel2], sep = "|"))
ci2 <- integer(nrow(o)); ci2[sel2] <- as.integer(pk2)
cols[[length(cols) + 1]] <- list(index = ci2, levels = levels(pk2), n_cells = as.integer(table(pk2)[levels(pk2)]))

mats <- lapply(cols, function(cl) matrix(0, length(genes), length(cl$levels), dimnames = list(genes, cl$levels)))
for (s in seq(1L, nrow(o), by = CHUNK)) {
  e <- min(s + CHUNK - 1L, nrow(o))
  a <- ip[s] + 1; b <- ip[e + 1]
  if (b < a) next
  ii <- h5read(F, "X/indices", index = list(a:b)) + 1L
  xx <- h5read(F, "X/data", index = list(a:b))
  cell <- rep(s:e, diff(ip[s:(e + 1)]))
  for (k in seq_along(cols)) {
    cc <- cols[[k]]$index[cell]; keep <- cc > 0
    if (!any(keep)) next
    agg <- rowsum(xx[keep], (cc[keep] - 1) * length(genes) + ii[keep])
    idx <- as.numeric(rownames(agg))
    mats[[k]][idx] <- mats[[k]][idx] + agg[, 1]
  }
}
for (k in seq_along(mats)) { stopifnot(max(abs(mats[[k]] - round(mats[[k]]))) == 0); storage.mode(mats[[k]]) <- "integer" }
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(layouts = LAYOUTS, partitions = lapply(seq_len(nrow(LAYOUTS)), function(i) list(counts = mats[[i]], n_cells = cols[[i]]$n_cells)),
             all_lineages = list(counts = mats[[length(mats)]], n_cells = cols[[length(cols)]]$n_cells),
             sample_pool = unique(o[o$cond %in% CONDS, c("exp_id", "cond", "batch")])), OUT)
cat("layouts", nrow(LAYOUTS), "profiles per layout", sapply(cols, function(x) length(x$levels)), "\n")
