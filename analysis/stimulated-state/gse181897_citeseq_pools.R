suppressPackageStartupMessages({ library(rhdf5); library(Matrix) })
A <- readRDS("cache/stimulated_state/gse181897_all_conditions.rds")
OUTD <- "results/stimulated-state/gse181897-audit"
wr <- function(x, n) utils::write.csv(x, file.path(OUTD, paste0(n, ".csv")), row.names = FALSE)
G <- "cache/gse181897"
wells <- setNames(sprintf("%s/GSM%d_well%d_raw_feature_bc_matrix.h5", G, 5513967 + 1:12, 1:12), 0:11)
stopifnot(all(file.exists(wells)))

o <- A$obs
o$pool <- as.integer(o$batch)
core <- sub("-[0-9]+-[0-9]+$", "", o$barcode)

rdw <- function(f) {
  b <- h5read(f, "matrix/barcodes"); nm <- h5read(f, "matrix/features/name")
  sparseMatrix(i = as.integer(h5read(f, "matrix/indices")) + 1L, p = as.integer(h5read(f, "matrix/indptr")),
               x = as.numeric(h5read(f, "matrix/data")), dims = c(length(nm), length(b)), dimnames = list(nm, sub("-1$", "", b)))
}

feat <- NULL
tot <- matrix(NA_real_, 12, 12, dimnames = list(pool = 0:11, well_pool = 0:11))
adt <- vector("list", 12)
for (w in 0:11) {
  M <- rdw(wells[as.character(w)])
  if (is.null(feat)) feat <- rownames(M) else stopifnot(identical(feat, rownames(M)))
  cs <- colSums(M)
  for (p in 0:11) { m <- match(core[o$pool == p], colnames(M)); tot[p + 1, w + 1] <- stats::median(ifelse(is.na(m), 0, cs[m])) }
  k <- which(o$pool == w)
  m <- match(core[k], colnames(M))
  X <- matrix(0, length(k), length(feat), dimnames = list(o$barcode[k], feat))
  X[!is.na(m), ] <- as.matrix(t(M[, m[!is.na(m)], drop = FALSE]))
  adt[[w + 1]] <- list(X = X, matched = sum(!is.na(m)), n = length(k))
  rm(M); gc(verbose = FALSE)
}
map <- data.frame(pool = rep(0:11, 12), well_pool = rep(0:11, each = 12), median_adt_umi = as.vector(tot))
map$assumed <- map$pool == map$well_pool
wr(map, "citeseq_well_mapping_check")
diag_ok <- all(sapply(0:11, function(p) { z <- map[map$pool == p, ]; z$well_pool[which.max(z$median_adt_umi)] == p }))

X <- do.call(rbind, lapply(adt, `[[`, "X"))
X <- X[o$barcode, ]
stopifnot(identical(rownames(X), o$barcode))
X0 <- X[o$pool == 0, ]
stopifnot(max(abs(X0 - A$adt_pool0[rownames(X0), colnames(X0)])) == 0)

clr <- log1p(X) - rowMeans(log1p(X))
mk <- c(CD14 = "CD14|CD14", CD16 = "CD16|FCGR3A", CD56 = "CD56|NCAM1", CD335 = "CD335|NCR1", CD94 = "CD94|KLRD1", CD3 = "CD3|CD3E", CD33 = "CD33|CD33", CD11c = "CD11c|ITGAX",
        HLA_ABC = "HLA-ABC|HLA-A_B_C", CD274 = "CD274|CD274", CD54 = "CD54|ICAM1", CD69 = "CD69|CD69", CD38 = "CD38|CD38")
P <- clr[, mk]; colnames(P) <- names(mk)
o$multi <- ifelse(P[, "CD33"] + P[, "CD11c"] > P[, "CD56"] + P[, "CD335"] + P[, "CD94"] - 1, "multi_myeloid", "multi_nk")
o$adt_total <- rowSums(X)
o$prot <- NA_character_
for (p in 0:11) {
  k <- o$pool == p
  thr <- sapply(c("CD14", "CD56", "CD3"), function(m) { km <- stats::kmeans(P[k, m], centers = stats::quantile(P[k, m], c(.1, .9))); mean(range(km$centers)) })
  o$prot[k] <- ifelse(P[k, "CD14"] > thr["CD14"] & P[k, "CD56"] <= thr["CD56"] & P[k, "CD3"] <= thr["CD3"], "protein_mono",
                ifelse(P[k, "CD56"] > thr["CD56"] & P[k, "CD14"] <= thr["CD14"] & P[k, "CD3"] <= thr["CD3"], "protein_nk", "other"))
}

ct <- c("cM", "NK", "ncM", "T_Tox", "T4_Naive")
q <- o[o$ct2 %in% ct & o$adt_total > 0, ]
conc <- stats::aggregate(cbind(cells = 1, multi_myeloid = q$multi == "multi_myeloid", protein_mono = q$prot == "protein_mono", protein_nk = q$prot == "protein_nk", other = q$prot == "other") ~ ct2, q, sum)
conc$frac_multi_myeloid <- conc$multi_myeloid / conc$cells
wr(conc, "citeseq_all_pools_annotation_concordance")

r <- o[o$ct2 %in% c("cM", "NK") & o$cond != "0" & o$adt_total > 0, ]
r$agree <- ifelse(r$ct2 == "cM", r$multi == "multi_myeloid", r$multi == "multi_nk")
bp <- stats::aggregate(cbind(cells = 1, agree = r$agree) ~ pool + ct2, r, sum)
bp$frac_agree <- bp$agree / bp$cells
wr(bp, "citeseq_all_pools_concordance_by_pool")
bc <- stats::aggregate(cbind(cells = 1, agree = r$agree) ~ cond + ct2, r, sum)
bc$frac_agree <- bc$agree / bc$cells
wr(bc, "citeseq_all_pools_concordance_by_condition")

k <- o$ct2 %in% c("cM", "NK") & o$cond != "0" & o$adt_total > 0
ag <- stats::aggregate(P[k, ], list(ct2 = o$ct2[k], donor = o$exp_id[k], cond = o$cond[k]), mean)
ag$cells <- as.vector(table(paste(o$ct2[k], o$exp_id[k], o$cond[k]))[paste(ag$ct2, ag$donor, ag$cond)])
ag <- ag[ag$cells >= 5, ]
pa <- stats::aggregate(ag[, names(mk)], list(ct2 = ag$ct2, cond = ag$cond), mean)
pa$donors <- as.vector(table(paste(ag$ct2, ag$cond))[paste(pa$ct2, pa$cond)])
wr(pa, "citeseq_all_pools_protein_by_condition")

dv <- do.call(rbind, lapply(c("cM", "NK"), function(l) do.call(rbind, lapply(setdiff(unique(ag$cond), "C"), function(s) {
  b <- ag[ag$ct2 == l & ag$cond == "C", ]; t <- ag[ag$ct2 == l & ag$cond == s, ]; d <- intersect(b$donor, t$donor)
  b <- b[match(d, b$donor), ]; t <- t[match(d, t$donor), ]
  data.frame(ct2 = l, cond = s, marker = c("HLA_ABC", "CD274", "CD54", "CD69", "CD38"), donors = length(d),
             mean_shift = sapply(c("HLA_ABC", "CD274", "CD54", "CD69", "CD38"), function(m) mean(t[[m]] - b[[m]])),
             C = sapply(c("HLA_ABC", "CD274", "CD54", "CD69", "CD38"), function(m) log2(stats::var(b[[m]]) / stats::var(t[[m]]))))
}))))
wr(dv, "citeseq_all_pools_protein_convergence")

sm <- data.frame(statistic = c("pools", "cells", "cells_with_adt", "well_mapping_diagonal_max", "pool0_reproduces_09"),
                 value = c(12, nrow(o), sum(o$adt_total > 0), diag_ok, TRUE))
wr(sm, "citeseq_all_pools_summary")
cat("cells", nrow(o), "with adt", sum(o$adt_total > 0), "diag", diag_ok, "\n")
