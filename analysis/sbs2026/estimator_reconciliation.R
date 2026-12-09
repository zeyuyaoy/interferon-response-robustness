for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/hcd/utils_hcd.R", "analysis/synthesis/utils_count_model.R")) source(f)
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) utils::write.csv(data.frame(df, label = "exploratory_post_hoc"), file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
SEED <- 20261126
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene; panel <- stats::setNames(core, core)
DONORS <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
PB <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DONORS); PB$parts <- NULL
m <- PB$meta; cnt <- PB$counts
prof <- function(d, L, c) m$profile[m$donor == d & m$lineage == L & m$cond == c]

joint_nf <- function(cnt, m) {
  grp <- factor(paste(m$lineage, m$cond)); y <- edgeR::DGEList(cnt, group = grp)
  k <- edgeR::filterByExpr(y, group = grp)
  stats::setNames(edgeR::normLibSizes(y[k, , keep.lib.sizes = FALSE])$samples$norm.factors, colnames(cnt))
}
lineage_nf <- function(pb) { nm <- logcpm_by_lineage(pb, 2)$norm; stats::setNames(nm$norm_factor, nm$profile)[colnames(pb$counts)] }
theta_with <- function(cnt, m, eff, prior = 2, genes = core) {
  Y <- do.call(cbind, lapply(unique(m$lineage), function(L) { j <- m$lineage == L; logcpm_hand(cnt[, j, drop = FALSE], eff[j], prior / mean(eff[j])) }))[, colnames(cnt)]
  gc <- gene_contrasts(Y, m, genes); list(theta = mean(colMeans(gc$mono - gc$nk)), theta_g = rowMeans(gc$mono - gc$nk), delta = colMeans(gc$mono - gc$nk), D = gc$mono - gc$nk)
}
lib <- colSums(cnt)
nf_lin <- lineage_nf(PB); nf_joint <- joint_nf(cnt, m)
eff_lin <- lib * nf_lin; eff_joint <- lib * nf_joint
t_lin <- theta_with(cnt, m, eff_lin); t_joint <- theta_with(cnt, m, eff_joint); t_raw <- theta_with(cnt, m, lib)
t_joint0 <- theta_with(cnt, m, eff_joint, prior = 1e-9)
nfr <- function(nf) sapply(DONORS, function(d) log2(nf[prof(d, MONO, "stim")] / nf[prof(d, MONO, "ctrl")]) - log2(nf[prof(d, NK, "stim")] / nf[prof(d, NK, "ctrl")]))
nf_term <- data.frame(donor = DONORS, nf_interaction_lineageTMM = nfr(nf_lin), nf_interaction_jointTMM = nfr(nf_joint),
                      delta_lineageTMM = t_lin$delta, delta_jointTMM = t_joint$delta, delta_rawCPM = t_raw$delta)
out(nf_term, "c_normalisation_factor_interaction_by_donor")

grp <- factor(paste(m$lineage, m$cond)); y <- edgeR::DGEList(cnt, group = grp)
keep <- edgeR::filterByExpr(y, group = grp); y <- y[keep, , keep.lib.sizes = FALSE]; y <- edgeR::normLibSizes(y)
block <- factor(paste(m$donor, m$lineage, sep = ":")); s <- as.numeric(m$cond == "stim")
X <- cbind(stats::model.matrix(~ 0 + block), stim = s, stim_mono = s * (m$lineage == MONO))
Xp <- cbind(stats::model.matrix(~ 0 + block), stats::model.matrix(~ 0 + factor(m$donor)) * s, stim_mono = s * (m$lineage == MONO))
t0 <- Sys.time(); y <- edgeR::estimateDisp(y, X, robust = TRUE); fit <- edgeR::glmQLFit(y, X, robust = TRUE); fit_secs <- as.numeric(Sys.time() - t0, units = "secs")
gam_full <- fit$coefficients[core, "stim_mono"] / log(2)
disp_used <- if (length(fit$dispersion) == 1) stats::setNames(rep(fit$dispersion, nrow(y)), rownames(y)) else stats::setNames(fit$dispersion, rownames(y))
off <- log(y$samples$lib.size * y$samples$norm.factors)
glm_g <- function(design, disp, coef = "stim_mono") {
  f <- edgeR::glmFit(y$counts[core, ], design, dispersion = disp, offset = matrix(off, length(core), ncol(y), byrow = TRUE))
  f$coefficients[, coef] / log(2)
}
gam_rep <- glm_g(X, disp_used[core])
gam_pois <- glm_g(X, 1e-8); gam_hi <- glm_g(X, 1)
fitp <- edgeR::glmQLFit(edgeR::estimateDisp(y, Xp, robust = TRUE), Xp, robust = TRUE)
gam_paired <- fitp$coefficients[core, "stim_mono"] / log(2)
yl <- y; for (L in unique(m$lineage)) { j <- m$lineage == L; yl$samples$norm.factors[j] <- edgeR::normLibSizes(y[, j])$samples$norm.factors }
fitpl <- edgeR::glmQLFit(edgeR::estimateDisp(yl, Xp, robust = TRUE), Xp, robust = TRUE)
gam_paired_lin <- fitpl$coefficients[core, "stim_mono"] / log(2)

u <- function(d, L, eff) log(cnt[core, prof(d, L, "stim")] / eff[prof(d, L, "stim")]) - log(cnt[core, prof(d, L, "ctrl")] / eff[prof(d, L, "ctrl")])
U <- lapply(c(MONO, NK), function(L) sapply(DONORS, u, L = L, eff = eff_joint)); names(U) <- c(MONO, NK)
mloc <- function(x) stats::uniroot(function(L) sum(tanh((x - L) / 2)), range(x) + c(-1, 1))$root
gam_logistic <- sapply(core, function(g) (mloc(U$mono[g, ]) - mloc(U$nk[g, ])) / log(2))
gam_unpaired_mean <- (rowMeans(U$mono) - rowMeans(U$nk)) / log(2)
pooled <- function(L, c, eff) rowSums(cnt[core, m$profile[m$lineage == L & m$cond == c]]) / sum(eff[m$profile[m$lineage == L & m$cond == c]])
gam_logofmean <- log2(pooled(MONO, "stim", eff_joint) / pooled(MONO, "ctrl", eff_joint)) - log2(pooled(NK, "stim", eff_joint) / pooled(NK, "ctrl", eff_joint))
mw <- lapply(c(MONO, NK), function(L) t(sapply(core, function(g) { r <- U[[L]][g, ] - mloc(U[[L]][g, ]); w <- ifelse(abs(r) < 1e-8, 1, tanh(r / 2) / (r / 2)); w / sum(w) }))); names(mw) <- c(MONO, NK)
wts <- sapply(DONORS, function(d) 1 / rowSums(sapply(c(prof(d, MONO, "ctrl"), prof(d, MONO, "stim"), prof(d, NK, "ctrl"), prof(d, NK, "stim")), function(p) 1 / pmax(cnt[core, p], 0.5) + disp_used[core])))
theta_w <- rowSums(wts * t_joint0$D) / rowSums(wts)
wtsn <- wts / rowSums(wts)

per_gene <- data.frame(gene = core, theta_g_lineageTMM_prior2 = t_lin$theta_g, theta_g_jointTMM_prior2 = t_joint$theta_g, theta_g_jointTMM_noprior = t_joint0$theta_g,
                       theta_g_jointTMM_precision_weighted = theta_w, unpaired_mean_jointTMM = gam_unpaired_mean,
                       logistic_M_unpaired_jointTMM = gam_logistic, log_of_pooled_mean_jointTMM = gam_logofmean,
                       gamma_NB_poisson_limit = gam_pois, gamma_NB_disp1 = gam_hi, gamma_NB_refit_same_disp = gam_rep,
                       gamma_QL_full = gam_full, gamma_QL_paired_design = gam_paired, gamma_QL_paired_design_lineageTMM = gam_paired_lin, dispersion_used = disp_used[core],
                       max_donor_weight_share = apply(wtsn, 1, max), donor9_weight_share = wtsn[, "Donor9"])
out(per_gene, "c_per_gene_estimators")
out(data.frame(donor = rep(DONORS, each = length(core)), gene = core, d_dg_jointTMM_log2 = as.vector(t_joint0$D),
               u_mono_log2 = as.vector(U$mono) / log(2), u_nk_log2 = as.vector(U$nk) / log(2), glm_like_weight_share = as.vector(wtsn)), "c_per_donor_gene_interactions")

steps <- data.frame(step = c("theta canonical: per-lineage TMM, prior 2, paired donor mean",
                             "theta raw CPM (no TMM), prior 2",
                             "theta joint TMM (count-model factors), prior 2",
                             "theta joint TMM, no prior (pure log ratio)",
                             "theta joint TMM, precision-weighted donors (w = 1/sum(1/y + phi))",
                             "unpaired difference of lineage means of log stim/ctrl ratios (identical to paired mean)",
                             "log of pooled (summed) counts: log-of-mean (Jensen)",
                             "logistic M-estimator: large-count limit of NB score, unpaired lineage locations",
                             "NB GLM, unpaired design, Poisson limit (phi -> 0)",
                             "NB GLM, unpaired design, phi = 1",
                             "NB GLM, unpaired design, refit with QL dispersions",
                             "NB QL Gamma as reported (joint TMM, unpaired design)",
                             "NB QL, paired design (donor-specific stim effects; block + donor:stim + stim:mono)",
                             "NB QL Gamma reported, lineage TMM spec (unpaired design)",
                             "NB QL, paired design, lineage TMM"),
                    value = c(t_lin$theta, t_raw$theta, t_joint$theta, t_joint0$theta, mean(theta_w), mean(gam_unpaired_mean), mean(gam_logofmean),
                              mean(gam_logistic), mean(gam_pois), mean(gam_hi), mean(gam_rep), mean(gam_full), mean(gam_paired),
                              utils::read.csv("results/synthesis/counts/panel_interactions.csv")$Gamma_panel[utils::read.csv("results/synthesis/counts/panel_interactions.csv")$cohort == "HCD" & utils::read.csv("results/synthesis/counts/panel_interactions.csv")$spec == "lineage"], mean(gam_paired_lin)))
steps$minus_theta_canonical <- steps$value - t_lin$theta
out(steps, "c_decomposition_steps")

thin <- function(cnt, target, seed) { set.seed(seed); z <- cnt; for (j in seq_len(ncol(z))) { p <- min(1, target[j] / sum(z[, j])); z[, j] <- stats::rbinom(nrow(z), z[, j], p) }; z }
tgt_group <- stats::ave(lib, paste(m$lineage, m$cond), FUN = min)
tgt_ctrl <- lib; for (d in DONORS) for (L in c(MONO, NK)) tgt_ctrl[prof(d, L, "ctrl")] <- lib[prof(d, L, "stim")]
variants <- list(original = cnt, thinned_equal_depth_per_group = thin(cnt, tgt_group, SEED), thinned_ctrl_to_stim_depth = thin(cnt, tgt_ctrl, SEED + 1))
rf <- do.call(rbind, lapply(names(variants), function(v) {
  pb <- list(counts = variants[[v]], meta = m)
  f <- if (v == "original") list(Gamma = mean(gam_full)) else fit_cm(pb, panel, "ctrl", "stim")
  th <- mean(donor_contrasts(induction(logcpm_by_lineage(pb, 2)$Y, m, core), MONO, NK)$delta)
  thj <- theta_with(pb$counts, m, colSums(pb$counts) * joint_nf(pb$counts, m))$theta
  data.frame(variant = v, total_umis = sum(pb$counts), Gamma = f$Gamma, theta_lineageTMM_prior2 = th, theta_jointTMM_prior2 = thj, gap = f$Gamma - th)
}))
k9 <- m$donor != "Donor9"; pb9 <- list(counts = cnt[, k9], meta = m[k9, ])
rf <- rbind(rf, data.frame(variant = "donor9_excluded", total_umis = sum(pb9$counts),
                           Gamma = utils::read.csv("results/synthesis/counts/leave_one_donor_out.csv")$Gamma_minus[utils::read.csv("results/synthesis/counts/leave_one_donor_out.csv")$donor == "Donor9"],
                           theta_lineageTMM_prior2 = mean(donor_contrasts(induction(logcpm_by_lineage(pb9, 2)$Y, pb9$meta, core), MONO, NK)$delta),
                           theta_jointTMM_prior2 = theta_with(pb9$counts, pb9$meta, colSums(pb9$counts) * joint_nf(pb9$counts, pb9$meta))$theta, gap = NA))
rf$gap <- rf$Gamma - rf$theta_lineageTMM_prior2
out(rf, "c_targeted_refits")

dl <- data.frame(donor = DONORS, delta = t_lin$delta,
                 eff_lib_harmonic = sapply(DONORS, function(d) 4 / sum(1 / lib[c(prof(d, MONO, "ctrl"), prof(d, MONO, "stim"), prof(d, NK, "ctrl"), prof(d, NK, "stim"))])),
                 nk_stim_lib = sapply(DONORS, function(d) lib[prof(d, NK, "stim")]),
                 mean_induction_log2 = sapply(DONORS, function(d) mean(c(U$mono[, d], U$nk[, d])) / log(2)),
                 mean_precision_weight_share = colMeans(wtsn), logistic_M_weight_share_mono = colMeans(mw$mono), logistic_M_weight_share_nk = colMeans(mw$nk))
out(data.frame(dl, spearman_delta_vs_eff_lib = stats::cor(dl$delta, dl$eff_lib_harmonic, method = "spearman"),
               spearman_delta_vs_mean_R = stats::cor(dl$delta, dl$mean_induction_log2, method = "spearman")), "c_donor_delta_vs_depth_descriptive")
out(data.frame(item = c("one_HCD_estimateDisp_plus_glmQLFit_seconds", "qldisp_type"), value = c(round(fit_secs, 1), if (length(fit$dispersion) == 1) "common" else "per_gene")), "c_timing")
print(steps[, -1], digits = 3); print(steps$step); print(rf, digits = 3); print(per_gene[, c(1:4, 8, 11:13, 15:16)], digits = 3)
