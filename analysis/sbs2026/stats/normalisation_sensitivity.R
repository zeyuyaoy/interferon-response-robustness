for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R", "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) utils::write.csv(data.frame(df, label = "exploratory_post_hoc"), file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
DONORS <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
PB <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DONORS); PB$parts <- NULL
cnt <- PB$counts; m <- PB$meta; lib <- colSums(cnt); sym <- rownames(cnt)
ifn <- intersect(sym, union(core, union(hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"), hallmark_symbols("analysis/inputs/hallmark_ifng.tsv"))))

keep_lin <- lapply(c(MONO, NK), function(L) { j <- m$lineage == L; edgeR::filterByExpr(edgeR::DGEList(cnt[, j], lib.size = lib[j], group = factor(m$cond[j])), group = factor(m$cond[j])) }); names(keep_lin) <- c(MONO, NK)
grpJ <- factor(paste(m$lineage, m$cond)); keepJ <- edgeR::filterByExpr(edgeR::DGEList(cnt, group = grpJ), group = grpJ)
mr <- function(x) { x <- x[rowSums(x == 0) == 0, , drop = FALSE]; lg <- log(x); sf <- exp(apply(lg - rowMeans(lg), 2, stats::median)); sf / exp(mean(log(sf))) }
per_lineage <- function(fun) { nf <- stats::setNames(numeric(ncol(cnt)), colnames(cnt)); for (L in c(MONO, NK)) { j <- m$lineage == L; nf[j] <- fun(cnt[keep_lin[[L]], j, drop = FALSE], lib[j], rownames(cnt)[keep_lin[[L]]]) }; nf }
tmm <- function(x, l, g, drop = character()) { k <- !g %in% drop; edgeR::normLibSizes(x[k, , drop = FALSE], lib.size = l, method = "TMM") }
methods <- list(
  tmm_per_lineage_canonical = per_lineage(function(x, l, g) tmm(x, l, g)),
  no_tmm_raw_cpm = stats::setNames(rep(1, ncol(cnt)), colnames(cnt)),
  tmm_per_lineage_excl_ifn = per_lineage(function(x, l, g) tmm(x, l, g, ifn)),
  tmm_joint_count_model = stats::setNames(edgeR::normLibSizes(cnt[keepJ, ], lib.size = colSums(cnt[keepJ, ]), method = "TMM") * colSums(cnt[keepJ, ]) / lib, colnames(cnt)),
  tmm_joint_excl_ifn = { k <- keepJ & !sym %in% ifn; stats::setNames(edgeR::normLibSizes(cnt[k, ], lib.size = colSums(cnt[k, ]), method = "TMM") * colSums(cnt[k, ]) / lib, colnames(cnt)) },
  upper_quartile_per_lineage = per_lineage(function(x, l, g) edgeR::normLibSizes(x, lib.size = l, method = "upperquartile")),
  median_ratio_per_lineage = per_lineage(function(x, l, g) mr(x) / l * exp(mean(log(l)))),
  median_ratio_per_lineage_excl_ifn = per_lineage(function(x, l, g) { k <- !g %in% ifn; mr(x[k, , drop = FALSE]) / l * exp(mean(log(l))) }))
canon <- logcpm_by_lineage(PB, 2)$norm
stopifnot(max(abs(methods$tmm_per_lineage_canonical - stats::setNames(canon$norm_factor, canon$profile)[colnames(cnt)])) < 1e-8)

theta_of <- function(nf, tr) {
  eff <- lib * nf
  Y <- if (tr == "prior2") do.call(cbind, lapply(c(MONO, NK), function(L) { j <- m$lineage == L; logcpm_hand(cnt[, j, drop = FALSE], eff[j], 2 / mean(eff[j])) }))[, colnames(cnt)] else logcpm_fixed(cnt, eff, 1)
  donor_contrasts(induction(Y, m, core), MONO, NK)
}
res <- list(); fac <- list(); dd <- list()
for (nm in names(methods)) {
  nf <- methods[[nm]]
  for (tr in c("prior2", "log2_cpm1")) {
    d <- theta_of(nf, tr); ci <- ci_t(d$delta)
    res[[length(res) + 1]] <- data.frame(method = nm, transformation = tr, theta = mean(d$delta), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(d$delta > 0), sign = sign(mean(d$delta)),
                                         median_delta = stats::median(d$delta))
    if (tr == "prior2") dd[[length(dd) + 1]] <- data.frame(method = nm, d[, c("donor", "delta")])
  }
  x <- data.frame(method = nm, m[, c("profile", "donor", "lineage", "cond")], norm_factor = nf[m$profile])
  ratio <- sapply(DONORS, function(dn) sapply(c(MONO, NK), function(L) unname(log2(nf[m$profile[m$donor == dn & m$lineage == L & m$cond == "stim"]] / nf[m$profile[m$donor == dn & m$lineage == L & m$cond == "ctrl"]]))))
  fac[[length(fac) + 1]] <- do.call(rbind, lapply(split(x, list(x$lineage, x$cond)), function(z) data.frame(method = nm, lineage = z$lineage[1], cond = z$cond[1], n = nrow(z),
    nf_mean = mean(z$norm_factor), nf_min = min(z$norm_factor), nf_max = max(z$norm_factor),
    mean_log2_stim_over_ctrl_nf = mean(ratio[z$lineage[1], ]), mean_nf_interaction_log2 = mean(ratio[MONO, ] - ratio[NK, ]))))
}
res <- do.call(rbind, res); res$minus_canonical <- res$theta - res$theta[res$method == "tmm_per_lineage_canonical" & res$transformation == res$transformation]
for (tr in unique(res$transformation)) res$minus_canonical[res$transformation == tr] <- res$theta[res$transformation == tr] - res$theta[res$transformation == tr & res$method == "tmm_per_lineage_canonical"]
fac <- do.call(rbind, fac)
out(res, "e_normalisation_theta"); out(fac, "e_normalisation_factors_by_lineage_condition"); out(do.call(rbind, dd), "e_normalisation_donor_deltas")

ma <- do.call(rbind, lapply(c(MONO, NK), function(L) {
  k <- keep_lin[[L]]
  pc <- rowSums(cnt[k, m$profile[m$lineage == L & m$cond == "ctrl"]]); ps <- rowSums(cnt[k, m$profile[m$lineage == L & m$cond == "stim"]])
  lc <- log2(pc / sum(pc)); ls <- log2(ps / sum(ps)); M <- ls - lc; A <- (ls + lc) / 2; ok <- is.finite(M) & is.finite(A)
  n <- sum(ok); rM <- rank(M[ok]); rA <- rank(A[ok]); win <- rep(FALSE, length(M))
  win[ok] <- rM >= floor(n * 0.3) + 1 & rM <= n - floor(n * 0.3) & rA >= floor(n * 0.05) + 1 & rA <= n - floor(n * 0.05)
  data.frame(lineage = L, gene = rownames(cnt)[k], A = A, M = M, ifn_linked = rownames(cnt)[k] %in% ifn, panel = rownames(cnt)[k] %in% core, in_pooled_tmm_window = win,
             share_ctrl = pc / sum(pc), share_stim = ps / sum(ps))
}))
out(ma, "e_ma_pooled_stim_vs_ctrl")
ms <- do.call(rbind, lapply(split(ma, ma$lineage), function(z) data.frame(lineage = z$lineage[1], n_genes = nrow(z), n_ifn_linked = sum(z$ifn_linked),
  ifn_in_tmm_window = sum(z$ifn_linked & z$in_pooled_tmm_window), median_M_all = stats::median(z$M[is.finite(z$M)]),
  median_M_ifn = stats::median(z$M[z$ifn_linked & is.finite(z$M)]), median_M_non_ifn = stats::median(z$M[!z$ifn_linked & is.finite(z$M)]),
  ifn_share_ctrl = sum(z$share_ctrl[z$ifn_linked]), ifn_share_stim = sum(z$share_stim[z$ifn_linked]),
  frac_ifn_among_top100_M = mean(z$ifn_linked[order(-z$M)][1:100]),
  implied_log2_composition_factor_ifn = log2((1 - sum(z$share_stim[z$ifn_linked])) / (1 - sum(z$share_ctrl[z$ifn_linked]))),
  top_share_gain_genes = paste(utils::head(z$gene[order(-(z$share_stim - z$share_ctrl))], 10), collapse = ";"),
  top_share_loss_genes = paste(utils::head(z$gene[order(z$share_stim - z$share_ctrl)], 10), collapse = ";"),
  share_change_top20_gain = sum(utils::head(sort(z$share_stim - z$share_ctrl, decreasing = TRUE), 20)))))
out(ms, "e_ma_summary")
print(res, digits = 3); print(fac[fac$method %in% c("tmm_per_lineage_canonical", "tmm_joint_count_model", "median_ratio_per_lineage"), ], digits = 3); print(ms, digits = 3)
