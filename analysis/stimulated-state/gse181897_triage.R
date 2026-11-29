suppressPackageStartupMessages(library(rhdf5))
F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"
OUT <- "results/stimulated-state/gse181897-triage"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(x, n) utils::write.csv(x, file.path(OUT, paste0(n, ".csv")), row.names = FALSE)
cats <- h5ls(F)$name[h5ls(F)$group == "/obs/__categories"]
rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
o <- data.frame(lapply(setNames(nm = c("cond", "ct2", "exp_id", "batch", "viability_sample", "mrna_n_counts")), rd))
o$cell <- seq_len(nrow(o))

lay <- aggregate(cbind(cells = cell) ~ cond + batch, o, length)
lay$donors <- aggregate(exp_id ~ cond + batch, o, function(x) length(unique(x)))$exp_id
wr(lay, "condition_by_pool")
pools_per_sample <- tapply(o$batch, paste(o$exp_id, o$cond), function(x) length(unique(x)))
stopifnot(all(pools_per_sample == 1))

cnt <- as.data.frame(table(donor = o$exp_id, cond = o$cond, ct2 = o$ct2))
cnt <- cnt[cnt$ct2 %in% c("cM", "NK") & cnt$cond %in% c("C", "B", "G"), ]
via <- aggregate(viability_sample ~ exp_id + cond, o, function(x) x[1])
names(via) <- c("donor", "cond", "viability")
cnt <- merge(cnt, via, all.x = TRUE)
wr(cnt, "cells_per_donor_condition")

el <- do.call(rbind, lapply(c(5, 10, 20), function(k) {
  m <- xtabs(Freq ~ donor + interaction(ct2, cond), cnt) >= k
  data.frame(min_cells = k,
             donors_C_B_both_lineages = sum(m[, "cM.C"] & m[, "cM.B"] & m[, "NK.C"] & m[, "NK.B"]),
             donors_C_B_G_both_lineages = sum(apply(m[, c("cM.C", "cM.B", "cM.G", "NK.C", "NK.B", "NK.G")], 1, all)))
}))
wr(el, "eligible_donors")

v <- h5read(F, "var/_index")
g <- c("ISG15", "IFIT1", "MX1", "RSAD2", "IFI44L", "CXCL10", "CXCL9", "GBP1", "IRF1", "IL1B", "CCL4")
ip <- as.numeric(h5read(F, "X/indptr"))
set.seed(20261127L)
idx <- sort(unlist(lapply(split(o$cell[o$ct2 == "cM"], o$cond[o$ct2 == "cM"]), function(x) if (length(x) > 800) sample(x, 800) else x)))
gi <- match(g, v) - 1
M <- matrix(0, length(idx), length(g), dimnames = list(NULL, g)); lib <- numeric(length(idx))
for (k in seq_along(idx)) {
  a <- ip[idx[k]] + 1; b <- ip[idx[k] + 1]
  if (b < a) next
  ii <- h5read(F, "X/indices", index = list(a:b)); xx <- h5read(F, "X/data", index = list(a:b))
  lib[k] <- sum(xx); M[k, ] <- xx[match(gi, ii)]
}
M[is.na(M)] <- 0
dec <- aggregate(log2(1 + 1e4 * M / lib), list(cond = o$cond[idx]), mean)
dec$cells <- as.vector(table(o$cond[idx])[dec$cond])
wr(dec, "condition_decoding_cm_markers")
print(lay[lay$cond %in% c("C", "B", "G"), ][1:3, ]); print(el); print(dec)
print(summary(via$viability[via$cond %in% c("C", "B", "G")]))
print(tapply(via$viability, via$cond, median))
