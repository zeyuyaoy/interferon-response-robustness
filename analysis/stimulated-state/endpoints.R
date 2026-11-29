source("analysis/stimulated-state/utils_state.R")
OUT <- "results/stimulated-state/endpoints"
CTX <- list(
  list(id = "GSE96583", nm = "GSE96583", conds = c("ctrl", "stim"), ctrl = "ctrl", stim = "stim", frozen = 1.834366),
  list(id = "HIRISA_separated", nm = "HIRISA_separated", conds = c("ctrl", "stim"), ctrl = "ctrl", stim = "stim", frozen = -4.608804),
  list(id = "GSE226572_4h", nm = "GSE226572", conds = c("0h", "4h", "24h"), ctrl = "0h", stim = "4h", frozen = -0.173377),
  list(id = "GSE226572_24h", nm = "GSE226572", conds = c("0h", "4h", "24h"), ctrl = "0h", stim = "24h", frozen = 0.381745),
  list(id = "HCD", nm = "HCD", conds = c("PBS", "IFN-beta"), ctrl = "PBS", stim = "IFN-beta", frozen = 0.097))
SETS <- c("panel_10", "h88")
Q <- c("B_mono", "B_nk", "S_mono", "S_nk", "R_mono", "R_nk", "D_B", "D_S", "delta")
NB <- 4000

LV <- list(); GL <- list(); chk <- list()
for (cx in CTX) {
  pb <- subset_pb(P[[cx$nm]]$pb, cx$conds)
  for (tr in c("prior2", "log2_cpm1")) {
    y <- norm_y(pb, tr)
    for (gs in SETS) {
      rows <- if (gs == "panel_10") rows_of(cx$nm, CORE) else rows_of(cx$nm, NULL, "h88")
      d <- add_derived(levels_by_donor(y$Y, pb$meta, rows, cx$ctrl, cx$stim))
      LV[[length(LV) + 1]] <- data.frame(context = cx$id, gene_set = gs, n_genes = length(rows), transformation = tr, d)
      if (gs == "panel_10" && tr == "prior2") {
        chk[[length(chk) + 1]] <- data.frame(check = paste("frozen theta", cx$id), value = mean(d$delta), target = cx$frozen,
                                             pass = abs(mean(d$delta) - cx$frozen) < ifelse(cx$id == "HCD", 0.0015, 1e-5))
        for (g in names(rows)) {
          dg <- add_derived(levels_by_donor(y$Y, pb$meta, rows[g], cx$ctrl, cx$stim))
          GL[[length(GL) + 1]] <- data.frame(context = cx$id, gene = g, dg)
        }
      }
    }
  }
}
LV <- do.call(rbind, LV); GL <- do.call(rbind, GL)
wr(LV, OUT, "levels_by_donor"); wr(GL, OUT, "gene_levels_by_donor")

key <- unique(LV[, c("context", "gene_set", "transformation")])
SUM <- list(); VR <- list(); SL <- list(); LOO <- list(); CR <- list()
set.seed(SEED)
for (i in seq_len(nrow(key))) {
  k <- key[i, ]; d <- LV[LV$context == k$context & LV$gene_set == k$gene_set & LV$transformation == k$transformation, ]
  n <- nrow(d)
  for (q in Q) {
    x <- d[[q]]; ci <- ci_t(x)
    SUM[[length(SUM) + 1]] <- data.frame(k, quantity = q, n = n, mean = mean(x), median = stats::median(x), sd = stats::sd(x), var = stats::var(x),
                                         iqr = stats::IQR(x), ci_lower = ci[1], ci_upper = ci[2])
  }
  ratio <- function(dd) c(V_mono = stats::var(dd$S_mono) / stats::var(dd$B_mono), V_nk = stats::var(dd$S_nk) / stats::var(dd$B_nk),
                          V_delta = stats::var(dd$D_S) / stats::var(dd$D_B))
  r0 <- ratio(d)
  bs <- if (n >= 5) t(replicate(NB, ratio(d[sample.int(n, n, TRUE), ]))) else NULL
  for (v in names(r0)) {
    num <- switch(v, V_mono = stats::var(d$S_mono), V_nk = stats::var(d$S_nk), V_delta = stats::var(d$D_S))
    den <- switch(v, V_mono = stats::var(d$B_mono), V_nk = stats::var(d$B_nk), V_delta = stats::var(d$D_B))
    bb <- if (is.null(bs)) NA else bs[is.finite(bs[, v]), v]
    VR[[length(VR) + 1]] <- data.frame(k, ratio = v, n = n, var_stim = num, var_base = den, estimate = r0[[v]], log2_ratio = log2(r0[[v]]),
                                       boot_lower = if (is.null(bs)) NA else stats::quantile(bb, .025, names = FALSE),
                                       boot_upper = if (is.null(bs)) NA else stats::quantile(bb, .975, names = FALSE),
                                       p_boot_ratio_ge_1 = if (is.null(bs)) NA else mean(bb >= 1),
                                       interval = if (is.null(bs)) "not computed (n < 5)" else "donor bootstrap percentile")
  }
  fits <- list(S_mono_on_B_mono = c("S_mono", "B_mono"), S_nk_on_B_nk = c("S_nk", "B_nk"), D_S_on_D_B = c("D_S", "D_B"),
               delta_on_D_B = c("delta", "D_B"), R_mono_on_B_mono = c("R_mono", "B_mono"), R_nk_on_B_nk = c("R_nk", "B_nk"))
  for (f in names(fits)) {
    y <- d[[fits[[f]][1]]]; x <- d[[fits[[f]][2]]]; o <- ols(y, x)
    lo <- sapply(seq_len(n), function(j) if (n > 3) ols(y[-j], x[-j])[["slope"]] else NA)
    SL[[length(SL) + 1]] <- data.frame(k, model = f, n = n, slope = o[["slope"]], se = o[["se"]], ci_lower = o[["lo"]], ci_upper = o[["hi"]],
                                       theil_sen = theil_sen(y, x), r = stats::cor(y, x), loo_min = if (n > 3) min(lo) else NA, loo_max = if (n > 3) max(lo) else NA,
                                       sd_x = stats::sd(x))
    if (n > 3) LOO[[length(LOO) + 1]] <- data.frame(k, model = f, dropped = d$donor, slope = lo)
  }
  CR[[length(CR) + 1]] <- data.frame(k, n = n, cor_B_mono_B_nk = stats::cor(d$B_mono, d$B_nk), cor_S_mono_S_nk = stats::cor(d$S_mono, d$S_nk),
                                     cor_R_mono_R_nk = stats::cor(d$R_mono, d$R_nk),
                                     var_S_mono_plus_var_S_nk = stats::var(d$S_mono) + stats::var(d$S_nk), var_D_S = stats::var(d$D_S),
                                     covariance_share_D_S = 2 * stats::cov(d$S_mono, d$S_nk) / (stats::var(d$S_mono) + stats::var(d$S_nk)))
}
SUM <- do.call(rbind, SUM); VR <- do.call(rbind, VR); SL <- do.call(rbind, SL); LOO <- do.call(rbind, LOO); CR <- do.call(rbind, CR)
idn <- merge(SL[SL$model == "delta_on_D_B", c("context", "gene_set", "transformation", "slope")],
             SL[SL$model == "D_S_on_D_B", c("context", "gene_set", "transformation", "slope")], by = c("context", "gene_set", "transformation"))
chk[[length(chk) + 1]] <- data.frame(check = "OLS identity slope(delta~D_B) = slope(D_S~D_B) - 1", value = max(abs(idn$slope.x - idn$slope.y + 1)), target = 0,
                                     pass = max(abs(idn$slope.x - idn$slope.y + 1)) < 1e-9)
wr(SUM, OUT, "endpoint_summary"); wr(VR, OUT, "variance_ratios"); wr(SL, OUT, "slopes"); wr(LOO, OUT, "slopes_leave_one_out"); wr(CR, OUT, "lineage_correlation")

GV <- do.call(rbind, lapply(split(GL, list(GL$context, GL$gene), drop = TRUE), function(z) data.frame(
  context = z$context[1], gene = z$gene[1], n = nrow(z),
  log2_V_mono = log2(stats::var(z$S_mono) / stats::var(z$B_mono)), log2_V_nk = log2(stats::var(z$S_nk) / stats::var(z$B_nk)),
  log2_V_delta = log2(stats::var(z$D_S) / stats::var(z$D_B)), slope_D_S_on_D_B = stats::coef(stats::lm(z$D_S ~ z$D_B))[[2]],
  mean_B_mono = mean(z$B_mono), mean_B_nk = mean(z$B_nk))))
wr(GV, OUT, "gene_variance_ratios")
GS <- do.call(rbind, lapply(split(GV, GV$context), function(z) data.frame(context = z$context[1], n_genes = nrow(z),
  median_log2_V_mono = stats::median(z$log2_V_mono), genes_V_mono_lt1 = sum(z$log2_V_mono < 0),
  median_log2_V_nk = stats::median(z$log2_V_nk), genes_V_nk_lt1 = sum(z$log2_V_nk < 0),
  median_log2_V_delta = stats::median(z$log2_V_delta), genes_V_delta_lt1 = sum(z$log2_V_delta < 0),
  median_gene_slope_D_S_on_D_B = stats::median(z$slope_D_S_on_D_B))))
wr(GS, OUT, "gene_variance_summary")

NC <- list()
for (cx in CTX[sapply(CTX, function(z) z$id %in% c("GSE96583", "HIRISA_separated", "HCD"))]) {
  pb <- subset_pb(P[[cx$nm]]$pb, cx$conds); nz <- logcpm_by_lineage(pb, 2); k <- intersect(nz$keep[[MONO]], nz$keep[[NK]])
  st <- pb$meta$cond == cx$stim; ct <- pb$meta$cond == cx$ctrl
  lfc <- rowMeans(nz$Y[k, st]) - rowMeans(nz$Y[k, ct]); unch <- names(lfc)[abs(lfc) < 0.2]
  set.seed(SEED)
  r <- t(replicate(500, { d <- levels_by_donor(nz$Y, pb$meta, sample(unch, 10), cx$ctrl, cx$stim)
    c(log2_V_mono = log2(stats::var(d$S_mono) / stats::var(d$B_mono)), log2_V_nk = log2(stats::var(d$S_nk) / stats::var(d$B_nk))) }))
  NC[[length(NC) + 1]] <- data.frame(context = cx$id, n_unchanged_genes = length(unch), draws = nrow(r),
    median_log2_V_mono = stats::median(r[, 1]), q05_log2_V_mono = stats::quantile(r[, 1], .05, names = FALSE),
    median_log2_V_nk = stats::median(r[, 2]), q05_log2_V_nk = stats::quantile(r[, 2], .05, names = FALSE))
}
wr(do.call(rbind, NC), OUT, "negative_control_unchanged_genes")

pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }
VR$pitman_morgan_p <- NA
for (i in which(VR$ratio != "V_delta" & VR$n > 3)) { d <- LV[LV$context == VR$context[i] & LV$gene_set == VR$gene_set[i] & LV$transformation == VR$transformation[i], ]
  L <- sub("V_", "", VR$ratio[i]); VR$pitman_morgan_p[i] <- pm_p(d[[paste0("S_", L)]], d[[paste0("B_", L)]]) }
wr(VR, OUT, "variance_ratios")

W <- P$HCD_wells; wm <- W$meta; wm$cond <- "PBS"
Yw <- logcpm_by_lineage(list(counts = W$counts, meta = wm), 2)$Y
pr <- rows_of("HCD", CORE); ph <- rows_of("HCD", NULL, "h88")
wl <- do.call(rbind, lapply(split(wm, paste(wm$donor, wm$well)), function(z) {
  if (nrow(z) != 2) return(NULL)
  pm <- z$profile[z$lineage == MONO]; pn <- z$profile[z$lineage == NK]
  data.frame(donor = z$donor[1], well = z$well[1], n_mono = z$n_cells[z$lineage == MONO], n_nk = z$n_cells[z$lineage == NK],
             panel_mono = mean(Yw[pr, pm]), panel_nk = mean(Yw[pr, pn]), h88_mono = mean(Yw[ph, pm]), h88_nk = mean(Yw[ph, pn]))
}))
wl$panel_DB <- wl$panel_mono - wl$panel_nk; wl$h88_DB <- wl$h88_mono - wl$h88_nk
wr(wl, OUT, "hcd_control_wells")
rel <- function(v) {
  dd <- split(wl[[v]], wl$donor); k <- min(lengths(dd)); dd <- lapply(dd, `[`, seq_len(k))
  sw <- mean(sapply(dd, stats::var)); m <- sapply(dd, mean)
  sp <- utils::combn(k, k %/% 2)
  rh <- apply(sp, 2, function(a) stats::cor(sapply(dd, function(x) mean(x[a])), sapply(dd, function(x) mean(x[-a]))))
  data.frame(quantity = v, n_donors = length(dd), wells_per_donor = k, within_donor_var_single_well = sw,
             between_donor_var_of_well_means = stats::var(m), error_var_of_mean = sw / k,
             reliability_variance_components = 1 - (sw / k) / stats::var(m),
             split_half_r = mean(rh), reliability_spearman_brown = 2 * mean(rh) / (1 + mean(rh)))
}
RL <- do.call(rbind, lapply(c("panel_mono", "panel_nk", "panel_DB", "h88_mono", "h88_nk", "h88_DB"), rel))
wr(RL, OUT, "hcd_control_reliability")
s <- SL[SL$context == "HCD" & SL$transformation == "prior2" & SL$model == "D_S_on_D_B", ]
AC <- do.call(rbind, lapply(c("panel_10", "h88"), function(gs) {
  lam <- RL[RL$quantity == ifelse(gs == "panel_10", "panel_DB", "h88_DB"), ]
  ss <- s[s$gene_set == gs, ]
  data.frame(gene_set = gs, observed_slope_D_S_on_D_B = ss$slope, ci_lower = ss$ci_lower, ci_upper = ss$ci_upper,
             reliability_vc = lam$reliability_variance_components, reliability_sb = lam$reliability_spearman_brown,
             corrected_slope_vc = ss$slope / lam$reliability_variance_components, corrected_slope_sb = ss$slope / lam$reliability_spearman_brown,
             corrected_ci_lower_sb = ss$ci_lower / lam$reliability_spearman_brown, corrected_ci_upper_sb = ss$ci_upper / lam$reliability_spearman_brown)
}))
wr(AC, OUT, "hcd_attenuation_correction")

chk[[length(chk) + 1]] <- data.frame(check = "HCD wells: 12 donors x 6 wells", value = nrow(wl), target = 72, pass = nrow(wl) == 72)
CHK <- do.call(rbind, chk); wr(CHK, OUT, "checks")
print(CHK); stopifnot(all(CHK$pass))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
