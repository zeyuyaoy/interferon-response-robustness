for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "cache/stimulated_state"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv"); cand <- cand[cand$set == "core", ]
P <- list()

sce <- load_kang("cache/Kang18_8vs8.Rda")
cd <- as.data.frame(SummarizedExperiment::colData(sce)); cnt <- SingleCellExperiment::counts(sce)
lin <- c("CD14+ Monocytes" = MONO, "NK cells" = NK)[as.character(cd$cell)]
keep <- as.character(cd$multiplets) %in% "singlet" & !is.na(cd$ind) & as.character(cd$stim) %in% c("ctrl", "stim") &
  !is.na(cd$cell) & !is.na(lin) & Matrix::colSums(cnt) > 0 & Matrix::colSums(cnt > 0) >= 200
keep <- keep & as.character(cd$ind) %in% strsplit(utils::read.csv("results/primary-contrast/primary-estimate/analysis_set.csv")$donors, ";")[[1]]
pk <- pseudobulk(cnt[, keep], data.frame(donor = as.character(cd$ind[keep]), lineage = unname(lin[keep]), cond = as.character(cd$stim[keep])))
P$GSE96583 <- list(pb = pk, sym = rownames(pk$counts), conds = c("ctrl", "stim"))
rm(sce, cnt, cd); invisible(gc())

hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
pbc <- list(); ncl <- c(); Gh <- NULL
for (i in seq_len(nrow(hs))) {
  x <- read_hirisa_h5(hs$file[i])
  if (is.null(Gh)) Gh <- x$features
  stopifnot(identical(x$features$id, Gh$id))
  L <- hs$lineage[i]
  k <- (if (L == MONO) x$meta$celltype.l2 == "CD14 Mono" else x$meta$celltype.l1 == "NK") & x$meta$n_genes >= 200
  key <- paste(hs$donor[i], L, hs$cond[i], sep = "|")
  v <- Matrix::rowSums(x$counts[, k, drop = FALSE])
  pbc[[key]] <- if (is.null(pbc[[key]])) v else pbc[[key]] + v
  ncl[key] <- sum(ncl[key], sum(k), na.rm = TRUE)
  rm(x); invisible(gc())
}
Hc <- do.call(cbind, pbc); rownames(Hc) <- Gh$id
hm <- do.call(rbind, strsplit(colnames(Hc), "|", fixed = TRUE))
hmeta <- data.frame(profile = colnames(Hc), donor = hm[, 1], lineage = hm[, 2], cond = hm[, 3], n_cells = as.integer(ncl[colnames(Hc)]))
o <- order(hmeta$profile)
sym_h <- Gh$name; ens <- stats::setNames(cand$ENSEMBL[match(core, cand$symbol)], core)
sym_h[match(ens, Gh$id)] <- names(ens)
P$HIRISA_separated <- list(pb = list(counts = Hc[, o], meta = hmeta[o, ]), sym = sym_h, conds = c("ctrl", "stim"))
rm(pbc, Hc); invisible(gc())

sel <- readRDS("cache/gse226572/selected_cells.rds")
cm <- sel$meta; kk <- which(cm$label %in% c("CD14 Mono", "NK"))
pg <- pseudobulk(sel$counts[, kk], data.frame(donor = cm$donor[kk], lineage = c("CD14 Mono" = MONO, "NK" = NK)[cm$label[kk]], cond = cm$time[kk]))
sym_g <- sel$features$name; sym_g[match(ens, sel$features$id)] <- names(ens)
P$GSE226572 <- list(pb = pg, sym = sym_g, conds = sort(unique(cm$time[kk])))
rm(sel); invisible(gc())

DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
LIG <- c("PBS", "IFN-beta", "IFN-alpha1", "IFN-omega", "IFN-gamma")
types <- list(mono = "CD14_Mono", nk = c("NK_CD56hi", "NK_CD56low"))
X <- list(); M <- list()
for (L in names(types)) for (cy in LIG) {
  p <- lineage_profile(types[[L]], cy, DON)
  X[[length(X) + 1]] <- as.matrix(p$X)
  M[[length(M) + 1]] <- data.frame(donor = DON, lineage = L, cond = cy, n_cells = p$n_cells)
}
hc <- do.call(cbind, X); hmm <- do.call(rbind, M); hmm$profile <- paste(hmm$donor, hmm$lineage, hmm$cond, sep = "|"); colnames(hc) <- hmm$profile
o <- order(hmm$profile)
P$HCD <- list(pb = list(counts = hc[, o], meta = hmm[o, c("profile", "donor", "lineage", "cond", "n_cells")]), sym = rownames(hc), conds = LIG)

W <- list(); WM <- list()
for (L in names(types)) {
  parts <- lapply(types[[L]], function(ct) read_hcd(hcd_well_file(ct)))
  key <- lapply(parts, function(z) paste(z$obs$donor, z$obs$well))
  ks <- sort(Reduce(intersect, key))
  stopifnot(all(vapply(parts, function(z) identical(rownames(z$X), rownames(parts[[1]]$X)), logical(1))))
  W[[L]] <- Reduce(`+`, lapply(seq_along(parts), function(i) as.matrix(parts[[i]]$X[, match(ks, key[[i]]), drop = FALSE])))
  dw <- do.call(rbind, strsplit(ks, " "))
  WM[[L]] <- data.frame(donor = dw[, 1], well = dw[, 2], lineage = L,
                        n_cells = Reduce(`+`, lapply(seq_along(parts), function(i) parts[[i]]$obs$n_cells[match(ks, key[[i]])])))
  colnames(W[[L]]) <- paste(WM[[L]]$donor, L, WM[[L]]$well, sep = "|")
}
P$HCD_wells <- list(counts = cbind(W$mono, W$nk), meta = rbind(WM$mono, WM$nk))
P$HCD_wells$meta$profile <- colnames(P$HCD_wells$counts)

for (nm in setdiff(names(P), "HCD_wells")) stopifnot(counts_valid(P[[nm]]$pb$counts), all(core %in% P[[nm]]$sym))
stopifnot(counts_valid(P$HCD_wells$counts))
saveRDS(P, file.path(OUT, "pseudobulks.rds"))
cat(sapply(P, function(z) if (!is.null(z$pb)) ncol(z$pb$counts) else ncol(z$counts)), "\n")
