source("analysis/stimulated-state/utils_state.R")
OUT <- "results/stimulated-state/ligands"
LIG <- c("IFN-beta", "IFN-alpha1", "IFN-omega", "IFN-gamma")
SIGG <- c("IFNAR1", "IFNAR2", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "TYK2", "STAT1", "STAT2", "IRF9", "IRF1", "USP18", "SOCS1", "SOCS3", "CIITA")
pb <- P$HCD$pb
sym <- rownames(pb$counts)
SETS <- list(panel_10 = CORE, hallmark_ifna_minus_panel = EL$symbol[!EL$in_core], hallmark_ifng_200 = IFNG,
             ifng_only = setdiff(IFNG, c(IFNA, CORE)), ifna_ifng_shared = setdiff(intersect(IFNA, IFNG), CORE))
SRC <- data.frame(gene_set = names(SETS), source = c("analysis/inputs/core_isgs.tsv (predefined)", "analysis/hallmark/eligible_genes.tsv (MSigDB Hallmark IFN-alpha, panel removed)",
                                                     "analysis/inputs/hallmark_ifng.tsv (MSigDB Hallmark IFN-gamma)", "Hallmark IFN-gamma minus Hallmark IFN-alpha and panel", "Hallmark IFN-gamma intersect IFN-alpha, panel removed"),
                  n_listed = lengths(SETS))

nz <- logcpm_by_lineage(pb, 2)
keep <- intersect(nz$keep[[MONO]], nz$keep[[NK]])
SETS <- lapply(SETS, function(s) intersect(intersect(s, sym), if (identical(s, CORE)) sym else keep))
SRC$n_used <- lengths(SETS)
wr(SRC, OUT, "gene_set_sources")

LV <- list()
for (lg in LIG) for (gs in names(SETS)) {
  d <- add_derived(levels_by_donor(nz$Y, pb$meta, SETS[[gs]], "PBS", lg))
  LV[[length(LV) + 1]] <- data.frame(ligand = lg, gene_set = gs, n_genes = length(SETS[[gs]]), d)
}
LV <- do.call(rbind, LV); wr(LV, OUT, "ligand_levels_by_donor")

canon <- utils::read.csv("results/stimulated-state/endpoints/levels_by_donor.csv")
canon <- canon[canon$context == "HCD" & canon$gene_set == "panel_10" & canon$transformation == "prior2", ]
jb <- LV[LV$ligand == "IFN-beta" & LV$gene_set == "panel_10", ]
CHK <- data.frame(check = c("IFN-beta panel theta, five-condition vs two-condition normalisation", "max |delta difference| per donor"),
                  value = c(mean(jb$delta) - mean(canon$delta), max(abs(jb$delta - canon$delta[match(jb$donor, canon$donor)]))))

SUM <- do.call(rbind, lapply(split(LV, list(LV$ligand, LV$gene_set), drop = TRUE), function(z) do.call(rbind, lapply(
  c("B_mono", "B_nk", "S_mono", "S_nk", "R_mono", "R_nk", "D_B", "D_S", "delta"), function(q) { ci <- ci_t(z[[q]])
    data.frame(ligand = z$ligand[1], gene_set = z$gene_set[1], n_genes = z$n_genes[1], quantity = q, n = nrow(z), mean = mean(z[[q]]),
               ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(z[[q]] > 0)) }))))
wr(SUM, OUT, "ligand_summary")

sf2 <- function(x) { S <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(x)))); T <- as.vector(S %*% x) / length(x); mean(abs(T) >= abs(mean(x)) - 1e-12) }
PQ <- list(); PD <- list()
for (lg in setdiff(LIG, "IFN-beta")) for (gs in names(SETS)) {
  a <- LV[LV$ligand == lg & LV$gene_set == gs, ]; b <- LV[LV$ligand == "IFN-beta" & LV$gene_set == gs, ]
  b <- b[match(a$donor, b$donor), ]
  Qd <- a$delta - b$delta; Qs <- a$D_S - b$D_S
  stopifnot(max(abs(a$B_mono - b$B_mono)) < 1e-12, max(abs(Qd - Qs)) < 1e-12)
  ci <- ci_t(Qd); lo <- loo(Qd, a$donor)
  PQ[[length(PQ) + 1]] <- data.frame(ligand = lg, reference = "IFN-beta", gene_set = gs, n = length(Qd), Q = mean(Qd), ci_lower = ci[1], ci_upper = ci[2],
                                     n_positive = sum(Qd > 0), signflip_p = sf2(Qd), loo_min = min(lo$theta_minus), loo_max = max(lo$theta_minus),
                                     mono_part = mean(a$R_mono - b$R_mono), nk_part = -mean(a$R_nk - b$R_nk), baseline_cancels = TRUE)
  PD[[length(PD) + 1]] <- data.frame(ligand = lg, gene_set = gs, donor = a$donor, Q = Qd, dR_mono = a$R_mono - b$R_mono, dR_nk = a$R_nk - b$R_nk)
}
PQ <- do.call(rbind, PQ); PD <- do.call(rbind, PD)
PQ$p_holm_within_set <- stats::ave(PQ$signflip_p, PQ$gene_set, FUN = function(p) stats::p.adjust(p, "holm"))
wr(PQ, OUT, "paired_vs_ifnb"); wr(PD, OUT, "paired_vs_ifnb_by_donor")

GE <- list()
for (lg in LIG) for (g in unique(unlist(SETS))) {
  d <- add_derived(levels_by_donor(nz$Y, pb$meta, g, "PBS", lg))
  GE[[length(GE) + 1]] <- data.frame(ligand = lg, gene = g, mean_R_mono = mean(d$R_mono), mean_R_nk = mean(d$R_nk), mean_delta = mean(d$delta),
                                     mean_B_mono = mean(d$B_mono), mean_B_nk = mean(d$B_nk), mean_S_mono = mean(d$S_mono), mean_S_nk = mean(d$S_nk))
}
GE <- do.call(rbind, GE)
GE$set <- sapply(GE$gene, function(g) paste(names(SETS)[sapply(SETS, function(s) g %in% s)], collapse = ";"))
gq <- merge(GE[GE$ligand == "IFN-gamma", c("gene", "set", "mean_delta", "mean_R_mono", "mean_R_nk")], GE[GE$ligand == "IFN-beta", c("gene", "mean_delta", "mean_R_mono", "mean_R_nk")],
            by = "gene", suffixes = c("_gamma", "_beta"))
gq$Q_gene <- gq$mean_delta_gamma - gq$mean_delta_beta
wr(GE, OUT, "gene_ligand_effects"); wr(gq[order(gq$Q_gene), ], OUT, "gene_Q_gamma_vs_beta")

GC <- do.call(rbind, lapply(names(SETS), function(gs) {
  z <- gq[gq$gene %in% SETS[[gs]], ]
  data.frame(gene_set = gs, n_genes = nrow(z), median_Q_gene = stats::median(z$Q_gene), genes_Q_negative = sum(z$Q_gene < 0),
             mean_Q_gene = mean(z$Q_gene), share_from_most_negative_3 = sum(sort(z$Q_gene)[1:min(3, nrow(z))]) / sum(z$Q_gene))
}))
wr(GC, OUT, "gene_Q_concentration")

cpm <- t(t(pb$counts) / colSums(pb$counts)) * 1e6
RC <- do.call(rbind, lapply(intersect(SIGG, sym), function(g) do.call(rbind, lapply(c("PBS", LIG), function(cd) {
  d <- levels_by_donor(nz$Y, pb$meta, g, "PBS", cd)
  pm <- pb$meta$profile[pb$meta$cond == cd & pb$meta$lineage == MONO]; pn <- pb$meta$profile[pb$meta$cond == cd & pb$meta$lineage == NK]
  ci <- ci_t(d$S_mono - d$S_nk)
  data.frame(gene = g, condition = cd, n = nrow(d), mono_logcpm = mean(d$S_mono), nk_logcpm = mean(d$S_nk), mono_minus_nk = mean(d$S_mono - d$S_nk),
             ci_lower = ci[1], ci_upper = ci[2], median_cpm_mono = stats::median(cpm[g, pm]), median_cpm_nk = stats::median(cpm[g, pn]))
}))))
wr(RC, OUT, "signalling_transcripts")
CV <- do.call(rbind, lapply(LIG, function(lg) { z <- LV[LV$ligand == lg & LV$gene_set == "panel_10", ]
  do.call(rbind, lapply(c(MONO, NK), function(L) { b <- z[[paste0("B_", L)]]; s <- z[[paste0("S_", L)]]; o <- ols(s, b)
    data.frame(ligand = lg, lineage = L, n = nrow(z), mean_S = mean(s), mean_R = mean(s - b), log2_V = log2(stats::var(s) / stats::var(b)),
               slope_S_on_B = o[["slope"]], ci_lower = o[["lo"]], ci_upper = o[["hi"]]) })) }))
wr(CV, OUT, "convergence_by_ligand")
wr(CHK, OUT, "checks")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
print(CHK); print(PQ[, c("ligand", "gene_set", "Q", "ci_lower", "ci_upper", "n_positive", "signflip_p", "p_holm_within_set", "mono_part", "nk_part")], digits = 3)
print(GC, digits = 3)
