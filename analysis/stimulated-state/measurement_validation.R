source("analysis/stimulated-state/utils_gse181897.R")
source("analysis/stimulated-state/utils_measurement.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "results/stimulated-state/measurement"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
NB <- 4000L; NBL <- 1000L; NSEED <- 20L; CORES <- 10L
PCS <- c(0.5, 1, 2)
RNGkind("L'Ecuyer-CMRG")

NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
PANEL <- intersect(CORE, rownames(NZB$Y))
HIFNA <- intersect(setdiff(IFNA, CORE), Reduce(intersect, NZB$keep))
DR <- eligible(10, c("C", "B", "R"))
NZR <- norm_set(DR, c("C", "B", "R"))
HIFNA_R <- intersect(setdiff(IFNA, CORE), Reduce(intersect, NZR$keep))

expo <- function(nz, p) { nf <- nz$nf[p]; cbind(M$lib1[match(p, M$profile)] * nf, M$lib2[match(p, M$profile)] * nf) }

lv_b <- levels_of(NZB, PANEL, "B", D10)
p0 <- do.call(rbind, lapply(c("mono", "nk"), function(L) { d <- lv_b[lv_b$lineage == L, ]; data.frame(lineage = L, t(conv_pair(d$B, d$S, d$B1, d$B2, d$S1, d$S2))) }))

lv_rb <- levels_of(NZR, PANEL, "B", DR); lv_rr <- levels_of(NZR, PANEL, "R", DR)
v2p <- utils::read.csv("results/stimulated-state/gse181897-audit/paired_ligand_vs_ifnb_common_donors.csv")
alg <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  b <- lv_rb[lv_rb$lineage == L, ]; r <- lv_rr[lv_rr$lineage == L, ]
  stopifnot(identical(b$donor, r$donor), max(abs(b$B - r$B)) < 1e-12)
  CB <- lg(stats::var(b$B), stats::var(b$S)); CR <- lg(stats::var(r$B), stats::var(r$S)); Lr <- log2(stats::var(r$S) / stats::var(b$S))
  v <- v2p[v2p$ligand == "R" & v2p$lineage == L, ]
  data.frame(lineage = L, n = nrow(b), normalisation = "joint C+B+R", C_beta = CB, C_R848 = CR, L = Lr, L_minus_CB_plus_CR = Lr - (CB - CR),
             v2_C_beta = v$C_beta, v2_C_R848 = v$C_ligand, v2_L = v$log2_varS_ligand_over_beta, v2_identity_gap = v$log2_varS_ligand_over_beta - (v$C_beta - v$C_ligand))
}))
wr(alg, "phase0_L_identity")

TB <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  p <- M$profile[M$donor %in% D10 & M$lineage == L & M$cond %in% c("C", "B")]
  data.frame(lineage = L, target = stats::quantile(M$lib[match(p, M$profile)], 0.1, names = FALSE))
}))
e1_once <- function(seed) {
  set.seed(seed)
  h1 <- H1; h2 <- H2
  for (L in c("mono", "nk")) for (p in M$profile[M$donor %in% D10 & M$lineage == L & M$cond %in% c("C", "B")]) {
    q <- min(1, TB$target[TB$lineage == L] / M$lib[M$profile == p])
    if (q < 1) { h1[, p] <- stats::rbinom(nrow(h1), h1[, p], q); h2[, p] <- stats::rbinom(nrow(h2), h2[, p], q) }
  }
  full <- h1 + h2
  mt <- M; mt$lib <- colSums(full); mt$lib1 <- colSums(h1); mt$lib2 <- colSums(h2)
  nz <- norm_set(D10, c("C", "B"), counts = full, h1 = h1, h2 = h2, meta = mt)
  lv <- levels_of(nz, PANEL, "B", D10)
  out <- list()
  for (L in c("mono", "nk")) {
    d <- lv[lv$lineage == L, ]
    out[[length(out) + 1]] <- data.frame(seed = seed, lineage = L, readout = "v2 pipeline (TMM re-estimated, prior 2)", pseudocount = 2, t(conv_pair(d$B, d$S, d$B1, d$B2, d$S1, d$S2)))
    pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
    for (c in PCS) {
      sc <- function(h, p, w) { E <- mt[[w]][match(p, mt$profile)] * NZB$nf[p]; expo_score(h[PANEL, p, drop = FALSE], E, 1, c) }
      out[[length(out) + 1]] <- data.frame(seed = seed, lineage = L, readout = "exposure-aware (thinned lib x original nf)", pseudocount = c,
                                           t(conv_pair(sc(full, pB, "lib"), sc(full, pS, "lib"), sc(h1, pB, "lib1"), sc(h2, pB, "lib2"), sc(h1, pS, "lib1"), sc(h2, pS, "lib2"))))
    }
  }
  do.call(rbind, out)
}
E1 <- do.call(rbind, mclapply(SEED + 1:10, e1_once, mc.cores = CORES, mc.set.seed = FALSE))
E1s <- do.call(rbind, lapply(split(E1, ~ lineage + readout + pseudocount, drop = TRUE), function(z) data.frame(z[1, c("lineage", "readout", "pseudocount")], seeds = nrow(z),
  C_obs_median = stats::median(z$C_obs), C_obs_min = min(z$C_obs), C_obs_max = max(z$C_obs), C_shared_median = stats::median(z$C_shared, na.rm = TRUE), C_shared_min = min(z$C_shared, na.rm = TRUE), C_shared_max = max(z$C_shared, na.rm = TRUE), C_shared_undefined = sum(is.na(z$C_shared)))))
wr(TB, "e1_targets"); wr(E1, "e1_by_seed"); wr(E1s, "e1_summary")

Q_TAB <- list()
q_for <- function(nz, L, stim, donors, genes, label) {
  qe <- q_est(nz, L, stim, donors, genes)
  Q_TAB[[length(Q_TAB) + 1]] <<- data.frame(case = label, lineage = L, stim = stim, qe)
  matrix(qe$q, length(genes), length(donors), dimnames = list(genes, donors))
}
q_est <- function(nz, L, stim, donors, genes) {
  pC <- prof(donors, L, "C"); pS <- prof(donors, L, stim)
  EC <- expo(nz, pC); yC <- cbind(H1[genes, pC, drop = FALSE], H2[genes, pC, drop = FALSE]); yS <- cbind(H1[genes, pS, drop = FALSE], H2[genes, pS, drop = FALSE])
  rate <- t(t(yC) / as.vector(EC))
  ctrl_expected <- apply(rate, 1, stats::median) * mean(EC)
  stim_median <- apply(yS, 1, stats::median)
  data.frame(gene = genes, ctrl_expected_per_half = ctrl_expected, stim_median_per_half = stim_median, q = pmin(1, ctrl_expected / pmax(stim_median, 1e-9)))
}
e2_scores <- function(nz, L, stim, donors, Qm, genes, seed, c, thin = TRUE) {
  set.seed(seed)
  pC <- prof(donors, L, "C"); pS <- prof(donors, L, stim)
  EC <- expo(nz, pC); ES <- expo(nz, pS)
  z1 <- H1[genes, pS, drop = FALSE]; z2 <- H2[genes, pS, drop = FALSE]
  if (thin) { z1[] <- stats::rbinom(length(z1), z1, Qm[genes, donors]); z2[] <- stats::rbinom(length(z2), z2, Qm[genes, donors]) }
  q <- if (thin) Qm[genes, donors] else 1
  sc <- function(y, E, qq) colMeans(log2((y + c) / (qq * rep(E, each = nrow(y))) * 1e6))
  list(B = sc(H1[genes, pC, drop = FALSE] + H2[genes, pC, drop = FALSE], EC[, 1] + EC[, 2], 1), B1 = sc(H1[genes, pC, drop = FALSE], EC[, 1], 1), B2 = sc(H2[genes, pC, drop = FALSE], EC[, 2], 1),
       S = sc(z1 + z2, ES[, 1] + ES[, 2], q), S1 = sc(z1, ES[, 1], q), S2 = sc(z2, ES[, 2], q), z1 = z1, z2 = z2)
}
e2_run <- function(nz, L, stim, donors, genes_all, label) {
  Qm <- q_for(nz, L, stim, donors, genes_all, label)
  ce <- Q_TAB[[length(Q_TAB)]]$ctrl_expected_per_half
  okg <- genes_all[ce >= 2]
  info <- data.frame(programme = label, lineage = L, stim = stim, gene = genes_all, ctrl_expected_count_half = ce, q = Qm[, 1], information_matchable = ce >= 2)
  res <- list()
  if (length(okg) < max(2, ceiling(0.6 * length(genes_all)))) return(list(info = info, res = NULL, Q = Qm, genes = okg))
  for (c in PCS) {
    u <- e2_scores(nz, L, stim, donors, Qm, okg, 0, c, thin = FALSE)
    un <- conv_pair(u$B, u$S, u$B1, u$B2, u$S1, u$S2)
    r <- t(sapply(SEED + seq_len(NSEED), function(s) { x <- e2_scores(nz, L, stim, donors, Qm, okg, s, c); conv_pair(x$B, x$S, x$B1, x$B2, x$S1, x$S2) }))
    x1 <- e2_scores(nz, L, stim, donors, Qm, okg, SEED + 1L, c); n <- length(donors)
    set.seed(SEED)
    bs <- replicate(NB, { i <- sample.int(n, n, TRUE); c(lg(stats::var(x1$B[i]), stats::var(x1$S[i])), lgc(stats::cov(x1$B1[i], x1$B2[i]), stats::cov(x1$S1[i], x1$S2[i]))) })
    res[[length(res) + 1]] <- data.frame(programme = label, lineage = L, stim = stim, pseudocount = c, n_genes = length(okg), n = n,
      C_obs_unthinned = un[["C_obs"]], C_shared_unthinned = un[["C_shared"]],
      C_obs_E2_median = stats::median(r[, "C_obs"]), C_obs_E2_seed_lo = qs(r[, "C_obs"])[1], C_obs_E2_seed_hi = qs(r[, "C_obs"])[2],
      C_obs_E2_boot_lo = qs(bs[1, ])[1], C_obs_E2_boot_hi = qs(bs[1, ])[2],
      C_shared_E2_median = stats::median(r[, "C_shared"], na.rm = TRUE), C_shared_E2_undefined = mean(is.na(r[, "C_shared"])), C_shared_E2_boot_lo = qs(bs[2, ])[1], C_shared_E2_boot_hi = qs(bs[2, ])[2], C_shared_E2_boot_undefined = mean(is.na(bs[2, ])),
      var_B = un[["var_B"]], noise_B = un[["noise_B"]], var_S_E2 = stats::median(r[, "var_S"]), noise_S_E2 = stats::median(r[, "noise_S"]), noise_S_unthinned = un[["noise_S"]],
      ceiling_C_obs_E2 = log2(un[["var_B"]] / stats::median(r[, "noise_S"])))
  }
  list(info = info, res = do.call(rbind, res), Q = Qm, genes = okg)
}
E2L <- list(); E2I <- list(); E2Q <- list()
for (L in c("mono", "nk")) {
  for (spec in list(list("panel_10", PANEL, NZB, "B", D10), list("hallmark_ifna_minus_panel", HIFNA, NZB, "B", D10),
                    list("panel_10", PANEL, NZR, "R", DR), list("panel_10_beta_on_R848_donors", PANEL, NZR, "B", DR))) {
    x <- e2_run(spec[[3]], L, spec[[4]], spec[[5]], spec[[2]], spec[[1]])
    E2L[[length(E2L) + 1]] <- x$res; E2I[[length(E2I) + 1]] <- x$info; E2Q[[paste(spec[[1]], L, spec[[4]])]] <- x
  }
}
wr(do.call(rbind, E2L), "e2_summary"); wr(do.call(rbind, E2I), "e2_information"); wr(do.call(rbind, Q_TAB), "e2_retention")

NONIFN <- setdiff(rownames(H1), IFNALL)
LIBX1 <- colSums(H1[NONIFN, ]); LIBX2 <- colSums(H2[NONIFN, ])
e3_fit_set <- function(nz, L, cond, donors, genes, use_nf = TRUE, X = NULL, thin = NULL, exposure = "lib_nf") {
  p <- prof(donors, L, cond)
  E <- if (!use_nf) cbind(M$lib1[match(p, M$profile)], M$lib2[match(p, M$profile)]) else if (exposure == "non_ifn") cbind(LIBX1[p], LIBX2[p]) else expo(nz, p)
  t(sapply(genes, function(g) {
    y <- cbind(H1[g, p], H2[g, p]); EE <- E
    if (!is.null(thin)) { y <- cbind(thin$z1[g, p], thin$z2[g, p]); EE <- E * thin$Q[g, donors] }
    fit_nbln(y, EE, X)
  }))
}
e3_summary <- function(fC, fS) {
  vC <- fC[, "sigma_b"]^2; vS <- fS[, "sigma_b"]^2
  bnd <- fC[, "boundary"] == 1 | fS[, "boundary"] == 1
  gl <- ifelse(bnd, NA, log2(vC / vS))
  c(C_count_sum = log2(sum(vC) / sum(vS)), C_count_gene_median = stats::median(gl, na.rm = TRUE), boundary_genes = sum(bnd), nonconverged = sum(fC[, "conv"] != 0 | fS[, "conv"] != 0))
}
genewise_shared <- function(nz, L, st, donors, genes) {
  k <- function(cond) { p <- prof(donors, L, cond); E <- expo(nz, p); a <- log((H1[genes, p, drop = FALSE] + 0.5) / rep(E[, 1], each = length(genes))); b <- log((H2[genes, p, drop = FALSE] + 0.5) / rep(E[, 2], each = length(genes))); sapply(genes, function(g) stats::cov(a[g, ], b[g, ])) }
  kc <- k("C"); ks <- k(st)
  c(C_shared_genewise = lgc(sum(kc), sum(ks)), genes_negative_cov = sum(kc <= 0 | ks <= 0))
}
E3G <- list(); E3S <- list(); E3FITS <- list()
e3_cases <- list(list("B", NZB, D10, PANEL, "panel_10"), list("B", NZB, D10, HIFNA, "hallmark_ifna_minus_panel"), list("R", NZR, DR, PANEL, "panel_10"), list("B", NZR, DR, PANEL, "panel_10_beta_on_R848_donors"))
for (cs in e3_cases) for (L in c("mono", "nk")) {
  st <- cs[[1]]; nz <- cs[[2]]; dd <- cs[[3]]; gg <- cs[[4]]; lab <- cs[[5]]
  fC <- e3_fit_set(nz, L, "C", dd, gg); fS <- e3_fit_set(nz, L, st, dd, gg)
  k <- paste(lab, st, L); stopifnot(is.null(E3FITS[[k]])); E3FITS[[k]] <- list(C = fC, S = fS)
  E3G[[length(E3G) + 1]] <- data.frame(programme = lab, lineage = L, stim = st, gene = gg, sigma_b_C = fC[, "sigma_b"], sigma_b_S = fS[, "sigma_b"], phi_C = fC[, "phi"], phi_S = fS[, "phi"],
                                       boundary_C = fC[, "boundary"], boundary_S = fS[, "boundary"], C_count_gene = log2(fC[, "sigma_b"]^2 / fS[, "sigma_b"]^2), alpha_C = fC[, "alpha"], alpha_S = fS[, "alpha"])
  pt <- e3_summary(fC, fS); n <- length(dd)
  bs <- do.call(rbind, mclapply(seq_len(NBL), function(b) {
    set.seed(SEED + b); i <- dd[sample.int(n, n, TRUE)]; u <- make.unique(i)
    sub <- function(cond) { p <- prof(i, L, cond); E <- expo(nz, p); t(sapply(gg, function(g) fit_nbln(cbind(H1[g, p], H2[g, p]), E))) }
    e3_summary(sub("C"), sub(st))
  }, mc.cores = CORES, mc.set.seed = FALSE))
  gws <- genewise_shared(nz, L, st, dd, gg)
  fCx <- e3_fit_set(nz, L, "C", dd, gg, exposure = "non_ifn"); fSx <- e3_fit_set(nz, L, st, dd, gg, exposure = "non_ifn")
  fCn <- e3_fit_set(nz, L, "C", dd, gg, use_nf = FALSE); fSn <- e3_fit_set(nz, L, st, dd, gg, use_nf = FALSE)
  XC <- stats::model.matrix(~ factor(M$batch[match(prof(dd, L, "C"), M$profile)])); XS <- stats::model.matrix(~ factor(M$batch[match(prof(dd, L, st), M$profile)]))
  fCp <- e3_fit_set(nz, L, "C", dd, gg, X = XC); fSp <- e3_fit_set(nz, L, st, dd, gg, X = XS)
  E3S[[length(E3S) + 1]] <- data.frame(programme = lab, lineage = L, stim = st, n = n, variant = c("primary", "nf = 1", "pool fixed effects", "exposure from non-IFN genes"),
    rbind(pt, e3_summary(fCn, fSn), e3_summary(fCp, fSp), e3_summary(fCx, fSx)),
    boot_lo = c(qs(bs[, "C_count_sum"])[1], NA, NA, NA), boot_hi = c(qs(bs[, "C_count_sum"])[2], NA, NA, NA), boot_failed = c(mean(!is.finite(bs[, "C_count_sum"])), NA, NA, NA),
    boot_any_boundary = c(mean(bs[, "boundary_genes"] > 0), NA, NA, NA),
    boot_median_lo = c(qs(bs[, "C_count_gene_median"])[1], NA, NA, NA), boot_median_hi = c(qs(bs[, "C_count_gene_median"])[2], NA, NA, NA),
    C_shared_genewise = c(gws[["C_shared_genewise"]], NA, NA, NA), genes_negative_cov = c(gws[["genes_negative_cov"]], NA, NA, NA))
}
for (L in c("mono", "nk")) {
  x <- E2Q[[paste("panel_10", L, "B")]]
  set.seed(SEED + 1L)
  pS <- prof(D10, L, "B"); z1 <- H1[x$genes, pS]; z2 <- H2[x$genes, pS]; Qm <- x$Q[x$genes, D10]
  z1[] <- stats::rbinom(length(z1), z1, Qm); z2[] <- stats::rbinom(length(z2), z2, Qm)
  colnames(z1) <- colnames(z2) <- pS
  fC <- e3_fit_set(NZB, L, "C", D10, x$genes); fS <- e3_fit_set(NZB, L, "B", D10, x$genes, thin = list(z1 = z1, z2 = z2, Q = x$Q))
  E3S[[length(E3S) + 1]] <- data.frame(programme = "panel_10", lineage = L, stim = "B", n = length(D10), variant = "E2-thinned stimulated counts, log q offset", t(e3_summary(fC, fS)), boot_lo = NA, boot_hi = NA, boot_failed = NA, boot_any_boundary = NA, boot_median_lo = NA, boot_median_hi = NA, C_shared_genewise = NA, genes_negative_cov = NA)
}
E3G <- do.call(rbind, E3G); E3S <- do.call(rbind, E3S)
wr(E3G, "e3_gene_level"); wr(E3S, "e3_summary")
saveRDS(E3FITS, file.path(OUT, "e3_fits.rds"))

stopifnot(length(E3FITS) == 2 * length(e3_cases))
fit <- function(k) { f <- E3FITS[[k]]; stopifnot(!is.null(f)); f }
ppc <- do.call(rbind, lapply(names(E3FITS), function(k) {
  L <- sub("^.* ", "", k); cs <- e3_cases[[match(sub(" (mono|nk)$", "", k), sapply(e3_cases, function(x) paste(x[[5]], x[[1]])))]]; lab <- cs[[5]]
  do.call(rbind, lapply(c("C", "S"), function(w) {
    cond <- if (w == "C") "C" else cs[[1]]; p <- prof(cs[[3]], L, cond); E <- expo(cs[[2]], p); f <- E3FITS[[k]][[w]]
    do.call(rbind, lapply(rownames(f), function(g) {
      y <- cbind(H1[g, p], H2[g, p]); mu <- E * exp(f[g, "alpha"])
      d_obs <- stats::var(log((y[, 1] + 0.5) / E[, 1]) - log((y[, 2] + 0.5) / E[, 2]))
      set.seed(SEED); sim <- replicate(200, { b <- stats::rnorm(nrow(y), 0, f[g, "sigma_b"]); yy <- matrix(stats::rnbinom(length(mu), mu = mu * exp(b), size = 1 / f[g, "phi"]), nrow(y)); stats::var(log((yy[, 1] + 0.5) / E[, 1]) - log((yy[, 2] + 0.5) / E[, 2])) })
      data.frame(case = k, programme = lab, lineage = L, cond = cond, gene = g, obs_halfdiff_var = d_obs, sim_median = stats::median(sim), sim_lo = qs(sim)[1], sim_hi = qs(sim)[2])
    }))
  }))
}))
wr(ppc, "e3_posterior_predictive_halfdiff")

cgm <- function(x, g1, g2) {
  n <- length(x); e <- x - mean(x)
  v <- function(g) { s <- tapply(e, g, sum); G <- length(s); G / (G - 1) * sum(s^2) / n^2 }
  V <- v(g1) + v(g2) - v(paste(g1, g2))
  if (V <= 0) V <- max(v(g1), v(g2))
  mean(x) + c(-1, 1) * stats::qt(.975, min(length(unique(g1)), length(unique(g2))) - 1) * sqrt(V)
}
set.seed(SEED)
ph5 <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(list(list("panel_10", PANEL), list("hallmark_ifna_minus_panel", HIFNA_R)), function(gs) {
  b <- levels_of(NZR, gs[[2]], "B", DR); r <- levels_of(NZR, gs[[2]], "R", DR); b <- b[b$lineage == L, ]; r <- r[r$lineage == L, ]
  n <- nrow(b); dlt <- r$S - b$S; ci <- ci_t(dlt); cg <- cgm(dlt, b$pool_S, r$pool_S)
  tost <- max(stats::t.test(dlt, mu = -0.5, alternative = "greater")$p.value, stats::t.test(dlt, mu = 0.5, alternative = "less")$p.value)
  bs <- replicate(NB, { i <- sample.int(n, n, TRUE); c(log2(stats::var(r$S[i]) / stats::var(b$S[i])), lgc(stats::cov(r$S1[i], r$S2[i]), stats::cov(b$S1[i], b$S2[i]))) })
  data.frame(programme = gs[[1]], lineage = L, n = n, mean_S_beta = mean(b$S), mean_S_R848 = mean(r$S), mean_diff_R_minus_beta = mean(dlt), diff_lo = ci[1], diff_hi = ci[2], diff_cgm_lo = cg[1], diff_cgm_hi = cg[2],
             donors_R_above_beta = sum(dlt > 0), tost_margin = 0.5, tost_p = tost,
             mean_R_beta = mean(b$S - b$B), mean_R_R848 = mean(r$S - r$B),
             var_S_beta = stats::var(b$S), var_S_R848 = stats::var(r$S), L = log2(stats::var(r$S) / stats::var(b$S)), L_lo = qs(bs[1, ])[1], L_hi = qs(bs[1, ])[2],
             L_shared = lgc(stats::cov(r$S1, r$S2), stats::cov(b$S1, b$S2)), L_shared_lo = qs(bs[2, ])[1], L_shared_hi = qs(bs[2, ])[2], L_shared_boot_undefined = mean(is.na(bs[2, ])),
             L_pool_adjusted = log2(pool_var(r$S, r$pool_S) / pool_var(b$S, b$pool_S)),
             noise_S_beta = stats::var(b$S1 - b$S2) / 4, noise_S_R848 = stats::var(r$S1 - r$S2) / 4, cor_S_R_S_beta = stats::cor(r$S, b$S), cor_S_R_B = stats::cor(r$S, r$B), cor_S_beta_B = stats::cor(b$S, b$B))
}))))
wr(ph5, "phase5_r848_vs_ifnb")
ph5g <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  pB <- prof(DR, L, "B"); pR <- prof(DR, L, "R"); pC <- prof(DR, L, "C")
  data.frame(lineage = L, gene = PANEL, mean_C = rowMeans(NZR$Y[PANEL, pC]), mean_S_beta = rowMeans(NZR$Y[PANEL, pB]), mean_S_R848 = rowMeans(NZR$Y[PANEL, pR]),
             diff_R_minus_beta = rowMeans(NZR$Y[PANEL, pR] - NZR$Y[PANEL, pB]), L_gene = log2(apply(NZR$Y[PANEL, pR], 1, stats::var) / apply(NZR$Y[PANEL, pB], 1, stats::var)),
             median_count_beta = apply(NZR$counts[PANEL, pB], 1, stats::median), median_count_R848 = apply(NZR$counts[PANEL, pR], 1, stats::median))
}))
wr(ph5g, "phase5_gene_level")
ph5x <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  a <- fit(paste("panel_10_beta_on_R848_donors B", L))$S; r <- fit(paste("panel_10 R", L))$S
  data.frame(lineage = L, L_count_sum = log2(sum(r[, "sigma_b"]^2) / sum(a[, "sigma_b"]^2)), L_count_gene_median = stats::median(log2(r[, "sigma_b"]^2 / a[, "sigma_b"]^2)),
             boundary_genes_beta = sum(a[, "boundary"]), boundary_genes_R848 = sum(r[, "boundary"]))
}))
wr(ph5x, "phase5_count_model_L")

XCC <- utils::read.csv("results/stimulated-state/gse181897-audit/cross_cytokine_convergence.csv")
XCC$interpretable <- XCC$mean_R >= 1
cog <- data.frame(ligand = c("B", "B", "G", "A", "R", "R", "P"), gene_set = c("panel_10", "hallmark_ifna_minus_panel", "ifng_only", "tnfa_nfkb", "tnfa_nfkb", "inflammatory_response", "tnfa_nfkb"))
XCC$cognate <- paste(XCC$ligand, XCC$gene_set) %in% paste(cog$ligand, cog$gene_set)
wr(XCC[, c("ligand", "gene_set", "lineage", "n", "n_genes", "mean_R", "interpretable", "cognate", "C", "C_lower", "C_upper", "C_signal", "C_signal_boot_undefined")], "phase9_induction_screen")
ii <- XCC[XCC$interpretable, ]
wr(data.frame(combinations_total = nrow(XCC), combinations_interpretable = nrow(ii), spearman_C_vs_mean_R = stats::cor(ii$C, ii$mean_R, method = "spearman"),
              spearman_C_vs_mean_R_non_beta = with(ii[ii$ligand != "B", ], if (length(C) > 3) stats::cor(C, mean_R, method = "spearman") else NA),
              n_non_beta = sum(ii$ligand != "B")), "phase9_summary")

pm_power <- function(n, ratio, rho, reps = 5000) {
  mean(replicate(reps, { x <- stats::rnorm(n); y <- (rho * x + sqrt(1 - rho^2) * stats::rnorm(n)) / sqrt(ratio); pm_p(x, y) < 0.05 }))
}
set.seed(SEED)
PW <- expand.grid(n = c(12, 16, 20, 24, 32), ratio = c(2, 3, 4), rho = c(0, 0.3))
PW$power <- unlist(mclapply(seq_len(nrow(PW)), function(i) { set.seed(SEED + i); pm_power(PW$n[i], PW$ratio[i], PW$rho[i]) }, mc.cores = CORES, mc.set.seed = FALSE))
wr(PW, "phase12_power")

print(alg); print(E1s); print(do.call(rbind, E2L)[, c("programme", "lineage", "stim", "pseudocount", "n_genes", "C_obs_unthinned", "C_obs_E2_median", "C_obs_E2_boot_lo", "C_obs_E2_boot_hi", "C_shared_E2_median", "ceiling_C_obs_E2")])
print(E3S); print(ph5); print(ph5x); print(PW)
