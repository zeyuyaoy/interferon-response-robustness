suppressPackageStartupMessages(library(rhdf5))
F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"
ADT <- "cache/gse181897/GSM5513968_well1_raw_feature_bc_matrix.h5"
OUT <- "cache/stimulated_state/gse181897_all_conditions.rds"
SEED <- 20261127L
CHUNK <- 4000L

cats <- h5ls(F)$name[h5ls(F)$group == "/obs/__categories"]
rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
o <- data.frame(lapply(setNames(nm = c("cond", "ct1", "ct2", "ct3", "exp_id", "free_id", "batch", "pool_code", "viability_sample", "viability_eq_ctrl", "mrna_n_counts", "percent_mito", "NUM.SNPS", "NUM.READS")), rd))
o$barcode <- as.character(h5read(F, "obs/_index"))
genes <- as.character(h5read(F, "var/_index"))
ip <- as.numeric(h5read(F, "X/indptr"))

set.seed(SEED)
sel <- which(o$ct2 %in% c("cM", "NK") & o$cond != "0")
key <- paste(o$exp_id[sel], c(cM = "mono", NK = "nk")[o$ct2[sel]], o$cond[sel], sep = "|")
half <- integer(length(sel))
for (k in split(seq_along(sel), key)) half[k] <- sample(rep(1:2, length.out = length(k)))
pk <- factor(paste(key, half, sep = "|"))
col_of <- integer(nrow(o)); col_of[sel] <- as.integer(pk)

pb <- matrix(0, length(genes), nlevels(pk), dimnames = list(genes, levels(pk)))
ngen <- integer(nrow(o))
for (s in seq(1L, nrow(o), by = CHUNK)) {
  e <- min(s + CHUNK - 1L, nrow(o))
  a <- ip[s] + 1; b <- ip[e + 1]
  if (b < a) next
  ii <- h5read(F, "X/indices", index = list(a:b)) + 1L
  xx <- h5read(F, "X/data", index = list(a:b))
  cell <- rep(s:e, diff(ip[s:(e + 1)]))
  ngen[s:e] <- tabulate(cell - s + 1L, e - s + 1L)
  keep <- col_of[cell] > 0
  if (!any(keep)) next
  agg <- rowsum(xx[keep], (col_of[cell[keep]] - 1) * length(genes) + ii[keep])
  idx <- as.numeric(rownames(agg))
  pb[idx] <- pb[idx] + agg[, 1]
}
o$n_genes <- ngen

parts <- do.call(rbind, strsplit(levels(pk), "|", fixed = TRUE))
meta <- data.frame(profile = levels(pk), donor = parts[, 1], lineage = parts[, 2], cond = parts[, 3], half = as.integer(parts[, 4]),
                   n_cells = as.integer(table(pk)[levels(pk)]))
sm <- unique(o[o$cond != "0", c("exp_id", "cond", "batch", "pool_code", "viability_sample", "viability_eq_ctrl")])
names(sm)[1:2] <- c("donor", "cond")
meta <- merge(meta, sm, by = c("donor", "cond"), sort = FALSE)
meta <- meta[match(colnames(pb), meta$profile), ]
stopifnot(identical(meta$profile, colnames(pb)), sum(meta$n_cells) == length(sel))

ab <- h5read(ADT, "matrix/barcodes"); af <- h5read(ADT, "matrix/features/name")
p0 <- which(o$batch == "0")
bc0 <- sub("-0-0$", "-1", o$barcode[p0])
m <- match(bc0, ab)
aip <- as.numeric(h5read(ADT, "matrix/indptr"))
adt <- matrix(0, length(p0), length(af), dimnames = list(o$barcode[p0], af))
for (k in which(!is.na(m))) {
  a <- aip[m[k]] + 1; b <- aip[m[k] + 1]
  if (b < a) next
  adt[k, h5read(ADT, "matrix/indices", index = list(a:b)) + 1L] <- h5read(ADT, "matrix/data", index = list(a:b))
}

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(counts = pb, meta = meta, obs = o, adt_pool0 = adt, adt_matched = sum(!is.na(m)), seed = SEED), OUT)
cat("profiles", ncol(pb), "cells", length(sel), "adt matched", sum(!is.na(m)), "of", length(p0), "\n")
