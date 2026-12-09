CORES <- as.integer(Sys.getenv("CM_CORES", "6"))

fit_cm <- function(pb, panel, ctrl, stim, norm = "joint", force = FALSE) {
  k <- pb$meta$cond %in% c(ctrl, stim)
  cnt <- pb$counts[, k, drop = FALSE]; m <- pb$meta[k, ]
  grp <- factor(paste(m$lineage, m$cond))
  y <- edgeR::DGEList(cnt, group = grp)
  keep <- edgeR::filterByExpr(y, group = grp)
  filt <- stats::setNames(keep[panel], names(panel))
  if (force) keep[panel] <- TRUE
  y <- y[keep, , keep.lib.sizes = FALSE]
  if (norm == "joint") y <- edgeR::normLibSizes(y) else for (L in unique(m$lineage)) {
    j <- m$lineage == L
    y$samples$norm.factors[j] <- edgeR::normLibSizes(y[, j])$samples$norm.factors
  }
  block <- factor(paste(m$donor, m$lineage, sep = ":"))
  s <- as.numeric(m$cond == stim)
  X <- cbind(stats::model.matrix(~ 0 + block), stim = s, stim_mono = s * (m$lineage == MONO))
  rk <- qr(X)$rank
  if (rk < ncol(X)) not_estimable("design not full rank")
  y <- edgeR::estimateDisp(y, X, robust = TRUE)
  fit <- edgeR::glmQLFit(y, X, robust = TRUE)
  res <- edgeR::glmQLFTest(fit, coef = "stim_mono")
  tt <- res$table
  pr <- unname(panel)
  g <- data.frame(gene = names(panel), row = pr, passed_filter = filt, in_fit = pr %in% rownames(tt))
  g$gamma <- ifelse(g$in_fit, tt[pr, "logFC"], NA)
  g$F <- ifelse(g$in_fit, tt[pr, "F"], NA)
  g$p <- ifelse(g$in_fit, tt[pr, "PValue"], NA)
  dft <- res$df.total[match(pr, rownames(tt))]
  g$se <- abs(g$gamma) / sqrt(g$F)
  g$ci_lower <- g$gamma - stats::qt(0.975, dft) * g$se
  g$ci_upper <- g$gamma + stats::qt(0.975, dft) * g$se
  g$df_total <- dft
  g$fdr_panel <- stats::p.adjust(g$p, "BH")
  diag <- data.frame(n_samples = ncol(cnt), n_coef = ncol(X), rank = rk, resid_df = ncol(cnt) - rk, genes_retained = nrow(y),
                     common_dispersion = y$common.dispersion, median_trended_disp = stats::median(y$trended.dispersion),
                     median_df_prior = stats::median(fit$df.prior), panel_in_fit = sum(g$in_fit))
  list(genes = g, Gamma = if (all(g$in_fit)) mean(g$gamma) else NA_real_, diag = diag)
}

boot_cm <- function(pb, panel, ctrl, stim, B) {
  donors <- sort(unique(pb$meta$donor))
  set.seed(SEED)
  plan <- lapply(seq_len(B), function(b) sample(donors, length(donors), TRUE))
  unlist(parallel::mclapply(plan, function(s) {
    idx <- unlist(lapply(seq_along(s), function(i) which(pb$meta$donor == s[i])))
    meta <- pb$meta[idx, ]; meta$donor <- paste0(meta$donor, "_b", rep(seq_along(s), times = sapply(s, function(d) sum(pb$meta$donor == d))))
    cnt <- pb$counts[, idx]; colnames(cnt) <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
    tryCatch(fit_cm(list(counts = cnt, meta = meta), panel, ctrl, stim)$Gamma, error = function(e) NA_real_)
  }, mc.cores = CORES))
}

lodo_cm <- function(pb, panel, ctrl, stim) {
  donors <- sort(unique(pb$meta$donor))
  data.frame(donor = donors, Gamma_minus = unlist(parallel::mclapply(donors, function(d) {
    k <- pb$meta$donor != d
    fit_cm(list(counts = pb$counts[, k], meta = pb$meta[k, ]), panel, ctrl, stim)$Gamma
  }, mc.cores = CORES)))
}

theta_g <- function(pb, panel, ctrl, stim) {
  k <- pb$meta$cond %in% c(ctrl, stim)
  sub <- list(counts = pb$counts[, k], meta = pb$meta[k, ])
  nm <- logcpm_by_lineage(sub, 2)
  eff <- stats::setNames(nm$norm$eff_lib_size, nm$norm$profile)[colnames(sub$counts)]
  do.call(rbind, lapply(list(prior2 = nm$Y, log2_cpm1 = logcpm_fixed(sub$counts, eff, 1)), function(Y) {
    gc <- gene_contrasts_cond(Y, sub$meta, panel, ctrl, stim)
    data.frame(gene = names(panel), theta_g = rowMeans(gc))
  })) |> transform(transformation = rep(c("prior2", "log2_cpm1"), each = length(panel)))
}

gene_contrasts_cond <- function(Y, pm, genes, ctrl, stim) {
  donors <- sort(unique(pm$donor))
  sapply(donors, function(d) {
    p <- function(L, c) pm$profile[pm$donor == d & pm$lineage == L & pm$cond == c]
    (Y[genes, p(MONO, stim)] - Y[genes, p(MONO, ctrl)]) - (Y[genes, p(NK, stim)] - Y[genes, p(NK, ctrl)])
  })
}
