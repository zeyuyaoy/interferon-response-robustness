for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "results/stimulated-state/cross-cytokine"
SEED <- 20261127L
NB <- 4000
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
NON <- utils::read.delim("analysis/inputs/hallmark_nonifn.tsv")
NONL <- setNames(lapply(split(NON$gene_symbol, NON$gs_name), setdiff, c(IFNA, IFNG, CORE)), c("il6_jak_stat3", "inflammatory_response", "tnfa_nfkb"))
LIG <- c("IFN-beta", "IFN-alpha1", "IFN-omega", "IFN-gamma", "TNF-alpha", "IL-6")
types <- list(mono = "CD14_Mono", nk = c("NK_CD56hi", "NK_CD56low"))
DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
X <- list(); MM <- list()
for (L in names(types)) for (cy in c("PBS", LIG)) {
  p <- lineage_profile(types[[L]], cy, DON)
  X[[length(X) + 1]] <- as.matrix(p$X)
  MM[[length(MM) + 1]] <- data.frame(donor = DON, lineage = L, cond = cy, n_cells = p$n_cells)
}
cnt <- do.call(cbind, X); meta <- do.call(rbind, MM); meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|"); colnames(cnt) <- meta$profile

pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }
lg <- function(a, b) if (a > 1e-6 && b > 1e-6) log2(a / b) else NA_real_
res <- list(); lvl <- list()
for (cy in LIG) {
  j <- meta$cond %in% c("PBS", cy) & meta$n_cells > 0
  pb <- list(counts = cnt[, j], meta = meta[j, ]); pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  nz <- logcpm_by_lineage(pb, 2); keep <- Reduce(intersect, nz$keep)
  S <- c(list(panel_10 = intersect(CORE, rownames(nz$Y)), hallmark_ifna_minus_panel = intersect(setdiff(IFNA, CORE), keep), hallmark_ifng_200 = intersect(IFNG, keep),
              ifng_only = intersect(setdiff(IFNG, c(IFNA, CORE)), keep)), lapply(NONL, intersect, keep))
  for (gs in names(S)) for (L in c("mono", "nk")) {
    pB <- paste(DON, L, "PBS", sep = "|"); pS <- paste(DON, L, cy, sep = "|")
    b <- colMeans(nz$Y[S[[gs]], pB]); s <- colMeans(nz$Y[S[[gs]], pS]); n <- length(b)
    set.seed(SEED); bs <- replicate(NB, { i <- sample.int(n, n, TRUE); lg(stats::var(b[i]), stats::var(s[i])) })
    sl <- summary(stats::lm(s ~ b))$coefficients
    res[[length(res) + 1]] <- data.frame(ligand = cy, gene_set = gs, lineage = L, n_genes = length(S[[gs]]), n = n, mean_R = mean(s - b), var_B = stats::var(b), var_S = stats::var(s),
                                         C = lg(stats::var(b), stats::var(s)), C_lower = stats::quantile(bs, .025, na.rm = TRUE, names = FALSE), C_upper = stats::quantile(bs, .975, na.rm = TRUE, names = FALSE),
                                         pitman_morgan_p = pm_p(s, b), slope = sl[2, 1], slope_se = sl[2, 2])
    lvl[[length(lvl) + 1]] <- data.frame(ligand = cy, gene_set = gs, lineage = L, donor = DON, B = b, S = s)
  }
}
R <- do.call(rbind, res)
wr(R, "convergence_matrix")
wr(do.call(rbind, lvl), "levels")
print(R[R$gene_set %in% c("panel_10", "tnfa_nfkb", "ifng_only", "il6_jak_stat3"), c("ligand", "gene_set", "lineage", "mean_R", "C", "C_lower", "C_upper", "slope")])
