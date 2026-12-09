source("analysis/stimulated/utils_gse181897.R")
OUT <- "results/stimulated/measurement"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
P <- readRDS("cache/stimulated_state/gse181897_partitions.rds")
NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
PANEL <- intersect(CORE, rownames(NZB$Y))
DR <- eligible(10, c("C", "B", "R"))
NZR <- norm_set(DR, c("C", "B", "R"))
NB <- 2000L

part_scores <- function(cnt, ncell, variant, L, cond, donors) {
  cn <- colnames(cnt); pm <- do.call(rbind, strsplit(cn, "|", fixed = TRUE))
  j <- pm[, 2] == L & pm[, 1] %in% D10 & pm[, 3] %in% c("C", "B")
  x <- cnt[, j]; pmj <- pm[j, , drop = FALSE]; base <- paste(pmj[, 1], pmj[, 2], pmj[, 3], sep = "|")
  lib <- colSums(x)
  nf <- switch(variant,
               shared_full_nf = NZB$nf[base],
               partition_tmm = { y <- edgeR::DGEList(x, lib.size = lib); k <- edgeR::filterByExpr(y, group = pmj[, 3]); edgeR::normLibSizes(y[k, , keep.lib.sizes = TRUE], method = "TMM")$samples$norm.factors },
               library_only = rep(1, ncol(x)))
  y <- edgeR::DGEList(x[PANEL, , drop = FALSE], lib.size = lib); y$samples$norm.factors <- nf
  sc <- colMeans(edgeR::cpm(y, log = TRUE, prior.count = 2)); names(sc) <- cn[j]
  nc <- setNames(ncell[match(cn[j], cn)], cn[j])
  pr <- function(part) paste(donors, L, cond, part, sep = "|")
  list(s1 = sc[pr(1)], s2 = sc[pr(2)], n1 = nc[pr(1)], n2 = nc[pr(2)])
}
PA <- list(); PB <- list()
for (i in seq_len(nrow(P$layouts))) {
  cnt <- P$partitions[[i]]$counts; ncl <- P$partitions[[i]]$n_cells
  for (L in c("mono", "nk")) for (v in c("shared_full_nf", "partition_tmm", "library_only")) {
    b <- part_scores(cnt, ncl, v, L, "C", D10); s <- part_scores(cnt, ncl, v, L, "B", D10)
    ok <- pmin(b$n1, b$n2, s$n1, s$n2, na.rm = FALSE) >= 3 & is.finite(b$s1) & is.finite(b$s2) & is.finite(s$s1) & is.finite(s$s2)
    ok[is.na(ok)] <- FALSE
    YB <- colMeans(NZB$Y[PANEL, prof(D10, L, "C")]); YS <- colMeans(NZB$Y[PANEL, prof(D10, L, "B")])
    KB <- stats::cov(b$s1[ok], b$s2[ok]); KS <- stats::cov(s$s1[ok], s$s2[ok])
    row <- data.frame(seed = P$layouts$seed[i], fraction = P$layouts$frac[i], lineage = L, normalisation = v, n_donors = sum(ok), donors_lost = sum(!ok),
                      K_ctrl = KB, K_stim = KS, C_shared = lgc(KB, KS), C_obs_same_donors = lg(stats::var(YB[ok]), stats::var(YS[ok])),
                      shared_fraction_ctrl = KB / stats::var(YB[ok]), shared_fraction_stim = KS / stats::var(YS[ok]),
                      partition_noise_ctrl = stats::var(b$s1[ok] - b$s2[ok]), partition_noise_stim = stats::var(s$s1[ok] - s$s2[ok]))
    if (P$layouts$seed[i] == 1 && v != "library_only") {
      set.seed(SEED); n <- sum(ok); d1 <- b$s1[ok]; d2 <- b$s2[ok]; e1 <- s$s1[ok]; e2 <- s$s2[ok]
      bs <- replicate(NB, { k <- sample.int(n, n, TRUE); c(stats::cov(d1[k], d2[k]), stats::cov(e1[k], e2[k])) })
      cr <- ifelse(bs[1, ] > 0 & bs[2, ] > 0, log2(bs[1, ] / bs[2, ]), NA)
      row$C_shared_lo <- qs(cr)[1]; row$C_shared_hi <- qs(cr)[2]; row$boot_undefined <- mean(is.na(cr))
      row$K_ctrl_lo <- qs(bs[1, ])[1]; row$K_ctrl_hi <- qs(bs[1, ])[2]; row$K_stim_lo <- qs(bs[2, ])[1]; row$K_stim_hi <- qs(bs[2, ])[2]
    } else { row$C_shared_lo <- row$C_shared_hi <- row$boot_undefined <- row$K_ctrl_lo <- row$K_ctrl_hi <- row$K_stim_lo <- row$K_stim_hi <- NA }
    PA[[length(PA) + 1]] <- row
  }
}
PA <- do.call(rbind, PA)
wr(PA, "phase4_partitions")
PAs <- do.call(rbind, lapply(split(PA, ~ lineage + normalisation + fraction, drop = TRUE), function(z) data.frame(z[1, c("lineage", "normalisation", "fraction")], seeds = nrow(z),
  C_shared_median = stats::median(z$C_shared, na.rm = TRUE), C_shared_min = min(z$C_shared, na.rm = TRUE), C_shared_max = max(z$C_shared, na.rm = TRUE), undefined = sum(is.na(z$C_shared)), donors_lost_max = max(z$donors_lost),
  shared_fraction_ctrl = stats::median(z$shared_fraction_ctrl), shared_fraction_stim = stats::median(z$shared_fraction_stim))))
wr(PAs, "phase4_partitions_summary")

lv <- levels_of(NZB, PANEL, "B", D10)
set.seed(SEED)
pool_boot <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  d <- lv[lv$lineage == L, ]; cl <- split(seq_len(nrow(d)), d$pool_S); G <- length(cl)
  bs <- replicate(NB, { k <- unlist(cl[sample.int(G, G, TRUE)]); c(lg(stats::var(d$B[k]), stats::var(d$S[k])), lgc(stats::cov(d$B1[k], d$B2[k]), stats::cov(d$S1[k], d$S2[k]))) })
  data.frame(lineage = L, clusters = G, C_obs = lg(stats::var(d$B), stats::var(d$S)), C_obs_lo = qs(bs[1, ])[1], C_obs_hi = qs(bs[1, ])[2],
             C_shared = lgc(stats::cov(d$B1, d$B2), stats::cov(d$S1, d$S2)), C_shared_lo = qs(bs[2, ])[1], C_shared_hi = qs(bs[2, ])[2], C_shared_undefined = mean(is.na(bs[2, ])))
}))
wr(pool_boot, "phase4_pool_cluster_bootstrap")

decomp <- function(Y, Y1, Y2, genes, p) {
  m <- length(genes); X <- t(Y[genes, p, drop = FALSE]); S <- stats::cov(X)
  K <- stats::cov(t(Y1[genes, p, drop = FALSE]), t(Y2[genes, p, drop = FALSE])); K <- (K + t(K)) / 2
  cr <- stats::cor(X); off <- upper.tri(cr)
  c(var_programme = sum(S) / m^2, genewise_term = sum(diag(S)) / m^2, covariance_term = (sum(S) - sum(diag(S))) / m^2,
    shared_programme = sum(K) / m^2, shared_genewise = sum(diag(K)) / m^2, shared_covariance = (sum(K) - sum(diag(K))) / m^2,
    mean_pairwise_cor = mean(cr[off]), covariance_share = (sum(S) - sum(diag(S))) / sum(S))
}
keepB <- Reduce(intersect, NZB$keep); keepR <- Reduce(intersect, NZR$keep)
progs <- c(list(panel_10 = PANEL, hallmark_ifna_minus_panel = intersect(setdiff(IFNA, CORE), keepB)), lapply(NONL, intersect, keepB))
DEC <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(names(progs), function(gs) do.call(rbind, list(
  data.frame(lineage = L, programme = gs, cond = "C", donors = "D10", t(decomp(NZB$Y, NZB$H1, NZB$H2, progs[[gs]], prof(D10, L, "C")))),
  data.frame(lineage = L, programme = gs, cond = "B", donors = "D10", t(decomp(NZB$Y, NZB$H1, NZB$H2, progs[[gs]], prof(D10, L, "B")))),
  data.frame(lineage = L, programme = gs, cond = "C", donors = "C+B+R common", t(decomp(NZR$Y, NZR$H1, NZR$H2, intersect(progs[[gs]], rownames(NZR$Y)), prof(DR, L, "C")))),
  data.frame(lineage = L, programme = gs, cond = "B", donors = "C+B+R common", t(decomp(NZR$Y, NZR$H1, NZR$H2, intersect(progs[[gs]], rownames(NZR$Y)), prof(DR, L, "B")))),
  data.frame(lineage = L, programme = gs, cond = "R", donors = "C+B+R common", t(decomp(NZR$Y, NZR$H1, NZR$H2, intersect(progs[[gs]], rownames(NZR$Y)), prof(DR, L, "R"))))))))))
wr(DEC, "phase6_decomposition")

pool_genes <- setdiff(keepB, IFNALL)
set.seed(SEED)
K1 <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
  mB <- rowMeans(NZB$Y[c(pool_genes, PANEL), pB])
  pick <- lapply(PANEL, function(g) pool_genes[abs(mB[pool_genes] - mB[g]) <= 0.25])
  dr <- t(replicate(2000, { gg <- unique(vapply(pick, function(p) p[sample.int(length(p), 1)], "")); c(decomp(NZB$Y, NZB$H1, NZB$H2, gg, pB), decomp(NZB$Y, NZB$H1, NZB$H2, gg, pS)) }))
  nm <- names(decomp(NZB$Y, NZB$H1, NZB$H2, PANEL, pB)); colnames(dr) <- c(paste0("C_", nm), paste0("B_", nm))
  ob <- c(decomp(NZB$Y, NZB$H1, NZB$H2, PANEL, pB), decomp(NZB$Y, NZB$H1, NZB$H2, PANEL, pS)); names(ob) <- colnames(dr)
  data.frame(lineage = L, quantity = colnames(dr), observed_panel = ob, K1_median = apply(dr, 2, stats::median), K1_q95 = apply(dr, 2, stats::quantile, .95),
             percentile_observed = colMeans(t(t(dr) < ob)), fold_over_K1_median = ob / apply(dr, 2, stats::median), row.names = NULL)
}))
wr(K1, "phase6_decomposition_vs_K1")

AL <- P$all_lineages; pm <- do.call(rbind, strsplit(colnames(AL$counts), "|", fixed = TRUE))
AM <- data.frame(profile = colnames(AL$counts), donor = pm[, 1], lineage = pm[, 2], cond = pm[, 3], n_cells = AL$n_cells)
XL <- list()
for (ct in sort(unique(AM$lineage))) {
  d <- intersect(D10, AM$donor[AM$lineage == ct & AM$cond == "C" & AM$n_cells >= 10]); d <- intersect(d, AM$donor[AM$lineage == ct & AM$cond == "B" & AM$n_cells >= 10])
  if (length(d) < 25) next
  j <- AM$lineage == ct & AM$donor %in% d & AM$cond %in% c("C", "B")
  pb <- list(counts = AL$counts[, j], meta = AM[j, ]); pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  storage.mode(pb$counts) <- "double"
  nz <- logcpm_by_lineage(pb, 2)
  g <- intersect(PANEL, rownames(nz$Y))
  XL[[ct]] <- data.frame(donor = d, lineage = ct, B = colMeans(nz$Y[g, paste(d, ct, "C", sep = "|")]), S = colMeans(nz$Y[g, paste(d, ct, "B", sep = "|")]))
}
XLd <- do.call(rbind, XL)
wide <- function(v) { w <- reshape(XLd[, c("donor", "lineage", v)], idvar = "donor", timevar = "lineage", direction = "wide"); rownames(w) <- w$donor; as.matrix(w[, -1]) }
WB <- wide("B"); WS <- wide("S"); colnames(WB) <- sub("^B\\.", "", colnames(WB)); colnames(WS) <- sub("^S\\.", "", colnames(WS))
cB <- stats::cor(WB, use = "pairwise.complete.obs"); cS <- stats::cor(WS, use = "pairwise.complete.obs")
ev <- function(r) { e <- eigen(r, symmetric = TRUE, only.values = TRUE)$values; e[1] / sum(e) }
up <- upper.tri(cB)
XLs <- data.frame(lineages = ncol(WB), lineage_list = paste(colnames(WB), collapse = ";"), donors = nrow(WB), median_pairwise_cor_untreated = stats::median(cB[up]), median_pairwise_cor_ifnb = stats::median(cS[up]),
                  first_eigen_share_untreated = ev(cB), first_eigen_share_ifnb = ev(cS), cor_cM_NK_untreated = cB["cM", "NK"], cor_cM_NK_ifnb = cS["cM", "NK"])
wr(XLs, "phase6_cross_lineage_summary")
wr(data.frame(lineage_a = rownames(cB)[row(cB)[up]], lineage_b = colnames(cB)[col(cB)[up]], cor_untreated = cB[up], cor_ifnb = cS[up],
              n_donors = sapply(which(up), function(k) sum(complete.cases(WB[, c(row(cB)[k], col(cB)[k])])))), "phase6_cross_lineage_pairs")
wr(data.frame(lineage = colnames(WB), donors = colSums(is.finite(WB)), var_untreated = apply(WB, 2, stats::var, na.rm = TRUE), var_ifnb = apply(WS, 2, stats::var, na.rm = TRUE),
              C_obs = log2(apply(WB, 2, stats::var, na.rm = TRUE) / apply(WS, 2, stats::var, na.rm = TRUE))), "phase6_cross_lineage_convergence")

INF <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  d <- lv[lv$lineage == L, ]; n <- nrow(d); C0 <- lg(stats::var(d$B), stats::var(d$S))
  dC <- sapply(seq_len(n), function(i) C0 - lg(stats::var(d$B[-i]), stats::var(d$S[-i])))
  share <- (d$B - mean(d$B))^2 / sum((d$B - mean(d$B))^2)
  data.frame(lineage = L, donor = d$donor, B = d$B, S = d$S, share_of_var_B = share, delta_C_leave_out = dC, flagged_share_gt_4_over_n = share > 4 / n)
}))
wr(INF, "phase6_influence")
wr(do.call(rbind, lapply(c("mono", "nk"), function(L) { z <- INF[INF$lineage == L, ]; o <- order(-z$share_of_var_B)
  data.frame(lineage = L, max_abs_delta_C = max(abs(z$delta_C_leave_out)), top3_share_var_B = sum(z$share_of_var_B[o[1:3]]), top5_share_var_B = sum(z$share_of_var_B[o[1:5]]), donors_flagged = sum(z$flagged_share_gt_4_over_n),
             C_without_top3 = lg(stats::var(z$B[-o[1:3]]), stats::var(z$S[-o[1:3]])), C_without_top5 = lg(stats::var(z$B[-o[1:5]]), stats::var(z$S[-o[1:5]]))) })), "phase6_influence_summary")

cov_tab <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  d <- lv[lv$lineage == L, ]; p <- prof(d$donor, L, "C"); mm <- M[match(p, M$profile), ]
  x <- list(control_viability = ctrl_via[d$donor], n_cells = mm$n_cells, library_size = mm$lib)
  r <- do.call(rbind, lapply(names(x), function(v) { t <- suppressWarnings(stats::cor.test(d$B, x[[v]], method = "spearman")); data.frame(lineage = L, covariate = v, test = "Spearman", estimate = unname(t$estimate), p = t$p.value) }))
  rbind(r, data.frame(lineage = L, covariate = "pool of control sample", test = "Kruskal-Wallis", estimate = NA, p = stats::kruskal.test(d$B, factor(d$pool_C))$p.value))
}))
cov_tab$p_BH <- stats::p.adjust(cov_tab$p, "BH")
wr(cov_tab, "phase6_covariates")

genes7 <- intersect(c(PANEL, setdiff(IFNA, CORE)), keepR)
set.seed(SEED); fold <- setNames(sample(rep(1:2, length.out = length(DR))), DR)
PC7 <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(1:2, function(f) {
  tr <- DR[fold == f]; te <- DR[fold != f]
  Xt <- t(NZR$Y[genes7, prof(tr, L, "C")]); mu <- colMeans(Xt); sdv <- apply(Xt, 2, stats::sd); sdv[sdv < 1e-6] <- 1e-6
  v1 <- stats::prcomp(scale(Xt, mu, sdv), center = FALSE)$rotation[, 1]
  if (sum(v1) < 0) v1 <- -v1
  do.call(rbind, lapply(c("C", "B", "R"), function(cnd) {
    Z <- scale(t(NZR$Y[genes7, prof(te, L, cnd)]), mu, sdv); s1 <- as.vector(Z %*% v1); res <- Z - outer(s1, v1)
    data.frame(lineage = L, train_fold = f, cond = cnd, n_test = length(te), var_pc1 = stats::var(s1), var_residual_total = sum(apply(res, 2, stats::var)), mean_pc1 = mean(s1))
  }))
}))))
PC7s <- aggregate(cbind(var_pc1, var_residual_total, mean_pc1) ~ lineage + cond, PC7, mean)
wr(PC7, "phase7_axis_by_fold"); wr(PC7s, "phase7_axis_summary")
print(PAs); print(pool_boot); print(DEC[DEC$programme == "panel_10", ]); print(K1); print(XLs); print(cov_tab); print(PC7s)
