source("analysis/hcd/utils_hcd.R")
OUT <- "results/stimulated/ceiling"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
P <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
TYPES <- list(mono = "CD14_Mono", nk = c("NK_CD56hi", "NK_CD56low"))
CYS <- c("PBS", "IFN-beta", "IFN-omega", "IFN-alpha1", "IFN-gamma", "IFN-epsilon", "IFN-lambda1", "IFN-lambda2", "IFN-lambda3", "IL-15", "IL-6", "TNF-alpha")
DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
score <- function(X) colMeans(edgeR::cpm(as.matrix(X), log = TRUE, prior.count = 2)[P, , drop = FALSE])

wells <- do.call(rbind, lapply(unlist(TYPES), function(ct) do.call(rbind, lapply(CYS[-1], function(cy) {
  o <- read_hcd(hcd_file(ct, cy))$obs
  data.frame(cell_type = ct, cytokine = cy, n_donors = length(unique(o$donor)), n_wells = length(unique(o$well)), wells = paste(sort(unique(o$well)), collapse = ";"))
}))))
stopifnot(all(wells$n_wells == 1))
wr(wells, "ligand_wells")

off <- list(); summ <- list()
for (L in names(TYPES)) {
  ys <- lapply(TYPES[[L]], function(ct) read_hcd(hcd_well_file(ct)))
  o <- ys[[1]]$obs
  key <- paste(o$donor, o$well)
  X <- Reduce(`+`, lapply(ys, function(y) y$X[, match(key, paste(y$obs$donor, y$obs$well))]))
  nc <- Reduce(`+`, lapply(ys, function(y) y$obs$n_cells[match(key, paste(y$obs$donor, y$obs$well))]))
  d <- data.frame(donor = o$donor, well = o$well, score = score(X), n_cells = nc, umi_per_cell = Matrix::colSums(X) / nc)
  d$centred <- d$score - stats::ave(d$score, d$donor)
  a <- stats::aggregate(cbind(centred, n_cells, umi_per_cell) ~ well, d, mean)
  off[[L]] <- data.frame(lineage = L, well = a$well, offset = a$centred, mean_cells = a$n_cells, umi_per_cell = a$umi_per_cell)
  fit <- stats::lm(score ~ donor + well, d)
  summ[[L]] <- data.frame(lineage = L, n_donors = length(unique(d$donor)), n_wells = length(unique(d$well)), offset_range = diff(range(a$centred)),
    offset_sd = stats::sd(a$centred), well_F_p = stats::anova(fit)["well", "Pr(>F)"], residual_sd = summary(fit)$sigma)
}
wr(do.call(rbind, off), "pbs_well_offsets"); wr(do.call(rbind, summ), "pbs_well_summary")

sc <- list(); gg <- list()
for (L in names(TYPES)) {
  M <- lapply(stats::setNames(nm = CYS), function(cy) lineage_profile(TYPES[[L]], cy, DON))
  for (cy in CYS) sc[[length(sc) + 1]] <- data.frame(lineage = L, donor = DON, cytokine = cy, score = score(M[[cy]]$X), umi_per_cell = Matrix::colSums(M[[cy]]$X) / M[[cy]]$n_cells)
  cb <- edgeR::cpm(as.matrix(M[["IFN-beta"]]$X)); co <- edgeR::cpm(as.matrix(M[["IFN-omega"]]$X))
  gg[[L]] <- data.frame(lineage = L, gene = P, mean_log2_omega_over_beta = rowMeans(log2((co[P, ] + 1) / (cb[P, ] + 1))), row.names = NULL)
}
sc <- do.call(rbind, sc)
sc$minus_pbs <- sc$score - sc$score[match(paste(sc$lineage, sc$donor, "PBS"), paste(sc$lineage, sc$donor, sc$cytokine))]
wr(sc, "condition_scores"); wr(do.call(rbind, gg), "omega_beta_genes")
print(wells[wells$cell_type == "CD14_Mono", c("cytokine", "wells")]); print(do.call(rbind, summ), digits = 3)
print(sc[sc$donor == "Donor3" & sc$cytokine %in% c("IFN-beta", "IFN-omega", "IFN-epsilon", "IL-6"), ], digits = 3)
