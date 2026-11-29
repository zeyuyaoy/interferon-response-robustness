source("analysis/stimulated-state/utils_gse181897.R")
source("analysis/stimulated-state/utils_measurement.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "results/stimulated-state/context"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
RNGkind("L'Ecuyer-CMRG"); CORES <- 10L
V3 <- "results/stimulated-state/measurement"

NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
PANEL <- intersect(CORE, rownames(NZB$Y))
HIFNA <- intersect(setdiff(IFNA, CORE), Reduce(intersect, NZB$keep))
DR <- eligible(10, c("C", "B", "R"))
NZR <- norm_set(DR, c("C", "B", "R"))
expo <- function(nz, p) { nf <- nz$nf[p]; cbind(M$lib1[match(p, M$profile)] * nf, M$lib2[match(p, M$profile)] * nf) }
FITS <- readRDS(file.path(V3, "e3_fits.rds")); fit <- function(k) { f <- FITS[[k]]; stopifnot(!is.null(f)); f }
CASES <- list(list(key = "panel_10 B", st = "B", nz = NZB, d = D10, g = PANEL), list(key = "panel_10 R", st = "R", nz = NZR, d = DR, g = PANEL),
              list(key = "panel_10_beta_on_R848_donors B", st = "B", nz = NZR, d = DR, g = PANEL), list(key = "hallmark_ifna_minus_panel B", st = "B", nz = NZB, d = D10, g = HIFNA))

hd <- function(y, E) log((y[, 1] + 0.5) / E[, 1]) - log((y[, 2] + 0.5) / E[, 2])
xh <- function(y, E) stats::cov(log((y[, 1] + 0.5) / E[, 1]), log((y[, 2] + 0.5) / E[, 2]))
lgi <- function(a, b) if (!is.finite(a) || !is.finite(b)) NA_real_ else if (a > 0 && b > 0) log2(a / b) else if (a > 0) Inf else if (b > 0) -Inf else NA_real_
PPC <- list(); RES <- list()
for (cs in CASES[1:2]) for (L in c("mono", "nk")) for (w in c("C", "S")) {
  cond <- if (w == "C") "C" else cs$st; p <- prof(cs$d, L, cond); E <- expo(cs$nz, p); f <- fit(paste(cs$key, L))[[w]]
  for (g in rownames(f)) {
    y <- cbind(H1[g, p], H2[g, p]); mu <- E * exp(f[g, "alpha"]); dobs <- hd(y, E)
    set.seed(SEED); sim <- replicate(200, { b <- stats::rnorm(nrow(y), 0, f[g, "sigma_b"]); yy <- matrix(stats::rnbinom(length(mu), mu = mu * exp(b), size = 1 / f[g, "phi"]), nrow(y)); c(stats::var(hd(yy, E)), xh(yy, E)) })
    PPC[[length(PPC) + 1]] <- data.frame(case = cs$key, lineage = L, cond = cond, gene = g, mean_count = mean(rowSums(y)), phi = f[g, "phi"], sigma_b = f[g, "sigma_b"], obs_halfdiff_var = stats::var(dobs),
                                         sim_median = stats::median(sim[1, ]), sim_lo = qs(sim[1, ])[1], sim_hi = qs(sim[1, ])[2],
                                         obs_cross_half_cov = xh(y, E), sim_cov_median = stats::median(sim[2, ]), sim_cov_lo = qs(sim[2, ])[1], sim_cov_hi = qs(sim[2, ])[2])
    bh <- log((rowSums(y) + 0.5) / rowSums(E)) - f[g, "alpha"]; m <- E * exp(f[g, "alpha"] + bh)
    RES[[length(RES) + 1]] <- data.frame(case = cs$key, lineage = L, cond = cond, gene = g, donor = cs$d, n_cells = M$n_cells[match(p, M$profile)],
                                         z = dobs / sqrt(1 / m[, 1] + 1 / m[, 2] + 2 * f[g, "phi"]))
  }
}
PPC <- do.call(rbind, PPC); PPC$inside <- PPC$obs_halfdiff_var >= PPC$sim_lo & PPC$obs_halfdiff_var <= PPC$sim_hi; PPC$ratio_sim_obs <- PPC$sim_median / PPC$obs_halfdiff_var
PPC$inside_cov <- PPC$obs_cross_half_cov >= PPC$sim_cov_lo & PPC$obs_cross_half_cov <= PPC$sim_cov_hi
wr(PPC, "phase1_ppc_by_case")
ADQ <- do.call(rbind, lapply(split(PPC, ~ case + lineage + cond, drop = TRUE), function(z) data.frame(z[1, c("case", "lineage", "cond")], genes = nrow(z), inside = sum(z$inside),
  median_ratio_sim_obs = stats::median(z$ratio_sim_obs), inside_cov = sum(z$inside_cov), median_ratio_sim_obs_cov = stats::median(z$sim_cov_median / z$obs_cross_half_cov),
  partition_noise_adequate = sum(z$inside) >= 8 & stats::median(z$ratio_sim_obs) >= 0.67 & stats::median(z$ratio_sim_obs) <= 1.5, donor_variance_adequate = sum(z$inside_cov) >= 8)))
ADQ$adequate <- ADQ$partition_noise_adequate & ADQ$donor_variance_adequate
wr(ADQ, "phase1_ppc_adequacy")
RES <- do.call(rbind, RES)
wr(do.call(rbind, lapply(split(RES, ~ case + lineage + cond, drop = TRUE), function(z) {
  dz <- tapply(z$z^2, z$donor, mean); nc <- tapply(z$n_cells, z$donor, `[`, 1)
  data.frame(z[1, c("case", "lineage", "cond")], mean_z2 = mean(z$z^2), share_abs_z_gt_3 = mean(abs(z$z) > 3), donors_mean_z2_gt_2 = sum(dz > 2),
             spearman_donor_z2_vs_cells = stats::cor(dz, nc[names(dz)], method = "spearman"), max_donor_mean_z2 = max(dz), donor_max = names(dz)[which.max(dz)])
})), "phase1_residuals")

NONIFN <- setdiff(rownames(H1), IFNALL)
mom <- function(nz, L, cond, donors, genes, exposure = "lib_nf") {
  p <- prof(donors, L, cond); E <- if (exposure == "non_ifn") cbind(colSums(H1[NONIFN, p]), colSums(H2[NONIFN, p])) else expo(nz, p)
  r1 <- H1[genes, p, drop = FALSE] / rep(E[, 1], each = length(genes)); r2 <- H2[genes, p, drop = FALSE] / rep(E[, 2], each = length(genes))
  list(r1 = r1, r2 = r2)
}
cv2 <- function(r1, r2) vapply(seq_len(nrow(r1)), function(i) stats::cov(r1[i, ], r2[i, ]), 0) / (rowMeans(r1) * rowMeans(r2))
sig_mom <- function(r1, r2) { cv <- cv2(r1, r2); ifelse(cv > 0, log1p(cv), NA_real_) }
cmom <- function(a, b) lgi(sum(cv2(a$r1, a$r2)), sum(cv2(b$r1, b$r2)))
cmom_log <- function(sC, sS) if (any(is.na(sC)) || any(is.na(sS))) NA_real_ else log2(sum(sC) / sum(sS))
sub_r <- function(a, i) list(r1 = a$r1[, i, drop = FALSE], r2 = a$r2[, i, drop = FALSE])
e3s <- utils::read.csv(file.path(V3, "e3_summary.csv"))
MOM <- list(); MOMG <- list()
for (cs in CASES) for (L in c("mono", "nk")) {
  a <- mom(cs$nz, L, "C", cs$d, cs$g); b <- mom(cs$nz, L, cs$st, cs$d, cs$g)
  ax <- mom(cs$nz, L, "C", cs$d, cs$g, "non_ifn"); bx <- mom(cs$nz, L, cs$st, cs$d, cs$g, "non_ifn")
  sC <- sig_mom(a$r1, a$r2); sS <- sig_mom(b$r1, b$r2); n <- length(cs$d)
  set.seed(SEED)
  bs <- replicate(4000, { i <- sample.int(n, n, TRUE); cmom(sub_r(a, i), sub_r(b, i)) })
  lab <- sub(" [BR]$", "", cs$key)
  ec <- e3s[e3s$programme == lab & e3s$lineage == L & e3s$stim == cs$st & e3s$variant == "primary", ]
  MOM[[length(MOM) + 1]] <- data.frame(case = cs$key, lineage = L, n = n, genes = length(cs$g), genes_cv2_nonpositive = sum(is.na(sC) | is.na(sS)), C_mom = cmom(a, b),
    C_mom_lo = qs(bs)[1], C_mom_hi = qs(bs)[2], boot_infinite = mean(is.infinite(bs)), boot_undefined = mean(is.na(bs)),
    C_mom_non_ifn_exposure = cmom(ax, bx), C_mom_log_secondary = cmom_log(sC, sS), C_count_sum_E3 = if (nrow(ec)) ec$C_count_sum else NA)
  MOMG[[length(MOMG) + 1]] <- data.frame(case = cs$key, lineage = L, gene = cs$g, sigma2_mom_C = sC, sigma2_mom_S = sS,
    sigma2_E3_C = fit(paste(cs$key, L))$C[cs$g, "sigma_b"]^2, sigma2_E3_S = fit(paste(cs$key, L))$S[cs$g, "sigma_b"]^2)
}
wr(do.call(rbind, MOM), "phase2_moment_estimator"); wr(do.call(rbind, MOMG), "phase2_moment_gene_level")

simset <- function(L) {
  f <- fit(paste("panel_10 B", L)); pC <- prof(D10, L, "C"); pS <- prof(D10, L, "B"); EC <- expo(NZB, pC); ES <- expo(NZB, pS)
  a <- log((H1[PANEL, pC] + 0.5) / rep(EC[, 1], each = length(PANEL))); b <- log((H2[PANEL, pC] + 0.5) / rep(EC[, 2], each = length(PANEL)))
  K <- stats::cov(t(a), t(b)); K <- (K + t(K)) / 2; diag(K) <- pmax(diag(K), 1e-4); R <- stats::cov2cor(K); R <- 0.5 * R + 0.5 * diag(length(PANEL))
  e <- eigen(R, symmetric = TRUE); R <- stats::cov2cor(e$vectors %*% diag(pmax(e$values, 1e-3)) %*% t(e$vectors))
  list(f = f, EC = EC, ES = ES, U = chol(R))
}
gen <- function(E, alpha, sig, phi, U) {
  b <- (matrix(stats::rnorm(nrow(E) * length(alpha)), nrow(E)) %*% U) * rep(sig, each = nrow(E))
  lapply(1:2, function(h) { mu <- exp(outer(alpha, rep(1, nrow(E))) + t(b) + log(rep(E[, h], each = length(alpha)))); matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / phi), length(alpha)) })
}
SC <- data.frame(scenario = c("V1", "V4", "V16"), k = c(1, 4, 16))
SIM <- list()
for (L in c("mono", "nk")) {
  s <- simset(L); sC <- s$f$C[, "sigma_b"]
  for (j in seq_len(nrow(SC))) {
    sS <- sC / sqrt(SC$k[j]); truth <- log2(sum(exp(sC^2) - 1) / sum(exp(sS^2) - 1))
    one <- function(r, nb) {
      set.seed(SEED + 1000L * j + r)
      yc <- gen(s$EC, s$f$C[, "alpha"], sC, s$f$C[, "phi"], s$U); ys <- gen(s$ES, s$f$S[, "alpha"], sS, s$f$S[, "phi"], s$U)
      ac <- list(r1 = yc[[1]] / rep(s$EC[, 1], each = length(PANEL)), r2 = yc[[2]] / rep(s$EC[, 2], each = length(PANEL)))
      as <- list(r1 = ys[[1]] / rep(s$ES[, 1], each = length(PANEL)), r2 = ys[[2]] / rep(s$ES[, 2], each = length(PANEL)))
      est <- cmom(ac, as)
      ci <- c(NA, NA)
      if (nb > 0) { n <- ncol(ac$r1); bb <- replicate(nb, { i <- sample.int(n, n, TRUE); cmom(sub_r(ac, i), sub_r(as, i)) }); ci <- qs(bb) }
      c(est = est, lo = ci[1], hi = ci[2])
    }
    pt <- do.call(rbind, mclapply(1:200, one, nb = 0, mc.cores = CORES, mc.set.seed = FALSE))
    cv <- do.call(rbind, mclapply(201:250, one, nb = 500, mc.cores = CORES, mc.set.seed = FALSE))
    SIM[[length(SIM) + 1]] <- data.frame(lineage = L, scenario = SC$scenario[j], truth = truth, median_est = stats::median(pt[, "est"], na.rm = TRUE), median_bias = stats::median(pt[, "est"], na.rm = TRUE) - truth,
      infinite = mean(is.infinite(pt[, "est"])), undefined = mean(is.na(pt[, "est"])), coverage = mean(cv[, "lo"] <= truth & cv[, "hi"] >= truth, na.rm = TRUE), coverage_reps = sum(is.finite(cv[, "lo"])),
      gate_pass = if (SC$scenario[j] %in% c("V1", "V4")) abs(stats::median(pt[, "est"], na.rm = TRUE) - truth) <= 0.3 else NA)
  }
}
wr(do.call(rbind, SIM), "phase3_moment_simulation")

e2 <- utils::read.csv(file.path(V3, "e2_summary.csv")); e2 <- e2[e2$programme == "panel_10" & e2$pseudocount == 0.5, ]
AUD <- list()
for (cs in CASES[1:2]) for (L in c("mono", "nk")) for (cond in c("C", cs$st)) {
  p <- prof(cs$d, L, cond); lv <- levels_of(cs$nz, PANEL, cs$st, cs$d); lv <- lv[lv$lineage == L, ]
  s <- if (cond == "C") lv$B else lv$S; s1 <- if (cond == "C") lv$B1 else lv$S1; s2 <- if (cond == "C") lv$B2 else lv$S2
  pc <- colSums(FULL[PANEL, p])
  AUD[[length(AUD) + 1]] <- data.frame(donors = if (identical(cs$d, D10)) "D10" else "C+B+R common", stim_case = cs$st, lineage = L, cond = cond, n = length(p),
    cells_median = stats::median(M$n_cells[match(p, M$profile)]), cells_p10 = stats::quantile(M$n_cells[match(p, M$profile)], .1, names = FALSE),
    umi_median = stats::median(M$lib[match(p, M$profile)]), umi_p10 = stats::quantile(M$lib[match(p, M$profile)], .1, names = FALSE),
    panel_counts_median = stats::median(pc), panel_counts_p10 = stats::quantile(pc, .1, names = FALSE),
    var_score = stats::var(s), shared_cov = stats::cov(s1, s2), partition_noise = stats::var(s1 - s2) / 4, reliability = stats::cov(s1, s2) / stats::var(s))
}
AUD <- do.call(rbind, AUD); wr(AUD, "phase4_information_audit")
REQ <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  x <- e2[e2$lineage == L & e2$stim == "B", ]; cells <- stats::median(M$n_cells[match(prof(D10, L, "B"), M$profile)])
  do.call(rbind, lapply(1:3, function(t) { k <- max(1, 2^(t + 1) * x$noise_S_E2 / x$var_B)
    data.frame(lineage = L, target_log2 = t, current_ceiling = x$ceiling_C_obs_E2, var_B = x$var_B, noise_S_E2 = x$noise_S_E2, cell_multiplier = k, cells_per_sample_needed = k * cells) }))
}))
wr(REQ, "phase4_required_information")

PP <- readRDS("cache/stimulated_state/gse181897_partitions.rds"); AL <- PP$all_lineages
am <- do.call(rbind, strsplit(colnames(AL$counts), "|", fixed = TRUE))
AM <- data.frame(profile = colnames(AL$counts), donor = am[, 1], lineage = am[, 2], cond = am[, 3], n_cells = AL$n_cells)
LIN <- sort(unique(AM$lineage)); CNT <- AL$counts; storage.mode(CNT) <- "double"
G85 <- strsplit(utils::read.csv("results/stimulated-state/gse85176/gene_sets.csv")$genes[1], ";")[[1]]
PROG <- list(panel_10 = PANEL, gse85176_primary = intersect(G85, rownames(CNT)), hallmark_ifna_minus_panel = HIFNA)
lin_arr <- function(donors, cond) lapply(setNames(nm = LIN), function(l) {
  p <- paste(donors, l, cond, sep = "|"); x <- matrix(0, nrow(CNT), length(p), dimnames = list(rownames(CNT), donors)); j <- p %in% AM$profile
  x[, j] <- CNT[, p[j]]; nc <- setNames(rep(0, length(p)), donors); nc[j] <- AM$n_cells[match(p[j], AM$profile)]; list(x = x, cells = nc)
})
agg <- function(A, mode, f = NULL, w = NULL) {
  lib <- Reduce(`+`, lapply(A, function(a) colSums(a$x)))
  if (mode == "observed") return(Reduce(`+`, lapply(A, `[[`, "x")))
  if (mode == "observed_nonsparse") return(Reduce(`+`, lapply(A[names(A)[w[names(A)] > 0]], `[[`, "x")))
  rel <- Reduce(`+`, lapply(names(A)[(if (mode == "cells") f else w)[names(A)] > 0], function(l) {
    a <- A[[l]]; ok <- a$cells >= 3 & colSums(a$x) > 0
    pool <- rowSums(a$x[, ok, drop = FALSE])
    prof_l <- if (mode == "cells") a$x / rep(pmax(a$cells, 1), each = nrow(a$x)) else a$x / rep(pmax(colSums(a$x), 1), each = nrow(a$x))
    fill <- if (!any(ok)) 0 else if (mode == "cells") pool / sum(a$cells[ok]) else pool / sum(pool)
    prof_l[, !ok] <- fill
    (if (mode == "cells") f[l] else w[l]) * prof_l
  }))
  rel <- rel / rep(colSums(rel), each = nrow(rel)); rel * rep(lib, each = nrow(rel))
}
score_pair <- function(XC, XS, progs) {
  X <- cbind(XC, XS); colnames(X) <- c(paste0(colnames(XC), "|C"), paste0(colnames(XS), "|S")); grp <- factor(rep(c("C", "S"), c(ncol(XC), ncol(XS))))
  y <- edgeR::DGEList(X, group = grp); k <- edgeR::filterByExpr(y, group = grp)
  y$samples$norm.factors <- edgeR::normLibSizes(y[k, , keep.lib.sizes = TRUE])$samples$norm.factors
  Y <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  lapply(progs, function(g) { g <- intersect(g, rownames(Y)[k]); list(B = colMeans(Y[g, seq_len(ncol(XC)), drop = FALSE]), S = colMeans(Y[g, ncol(XC) + seq_len(ncol(XS)), drop = FALSE]), genes = length(g)) })
}
SB <- list(); COMP <- list(); LD <- list(); SCORES <- list(); ATT <- list()
for (cmp in list(list(st = "B", d = D10), list(st = "R", d = DR), list(st = "B", d = DR))) {
  dd <- cmp$d; AC <- lin_arr(dd, "C"); AS <- lin_arr(dd, cmp$st); tag <- paste0(cmp$st, if (identical(dd, D10)) " (D10)" else " (C+B+R donors)")
  cellsC <- sapply(AC, `[[`, "cells"); libC <- sapply(AC, function(a) colSums(a$x))
  SPARSE <- LIN[apply(cellsC, 2, stats::median) < 5]
  f <- colMeans(cellsC / rowSums(cellsC)); w <- colMeans(libC / rowSums(libC)); f_raw <- f; w_raw <- w
  f[SPARSE] <- 0; w[SPARSE] <- 0; f <- f / sum(f); w <- w / sum(w)
  cellsS <- sapply(AS, `[[`, "cells"); libS <- sapply(AS, function(a) colSums(a$x))
  COMP[[tag]] <- data.frame(comparison = tag, lineage = LIN, cell_fraction_C = f_raw, cell_fraction_S = colMeans(cellsS / rowSums(cellsS)),
    transcript_share_C = w_raw, transcript_share_S = colMeans(libS / rowSums(libS)),
    wilcox_p_cell_fraction = sapply(LIN, function(l) stats::wilcox.test(cellsS[, l] / rowSums(cellsS), cellsC[, l] / rowSums(cellsC), paired = TRUE, exact = FALSE)$p.value),
    samples_lt3_cells_C = colSums(cellsC < 3), samples_lt3_cells_S = colSums(cellsS < 3), excluded_sparse = LIN %in% SPARSE, weight_used = w, cell_fraction_used = f)
  wcf <- function(a) { v <- w * (1 - a) / (1 - w["cM"]); v["cM"] <- a; v }
  only <- setNames(as.numeric(LIN == "cM"), LIN)
  AGG <- c(list(observed = list("observed"), observed_nonsparse_post_hoc = list("observed_nonsparse", w = w), fixed_cell_proportions = list("cells", f = f), fixed_transcript_weights = list("tx", w = w), cM_only = list("tx", w = only)),
           setNames(lapply(c(0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7), function(a) list("tx", w = wcf(a))), paste0("cM_weight_", c(0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7))))
  for (nm in names(AGG)) {
    a <- AGG[[nm]]; XC <- agg(AC, a[[1]], a$f, a$w); XS <- agg(AS, a[[1]], a$f, a$w)
    sc <- score_pair(XC, XS, PROG); n <- length(dd); SCORES[[paste(tag, nm)]] <- sc
    for (pg in names(sc)) {
      z <- sc[[pg]]; set.seed(SEED)
      bs <- replicate(2000, { i <- sample.int(n, n, TRUE); lg(stats::var(z$B[i]), stats::var(z$S[i])) })
      SB[[length(SB) + 1]] <- data.frame(comparison = tag, aggregate = nm, cM_weight = if (a[[1]] == "tx") unname(a$w["cM"]) else NA, programme = pg, genes = z$genes, n = n,
        mean_B = mean(z$B), mean_S = mean(z$S), var_B = stats::var(z$B), var_S = stats::var(z$S), C_obs = lg(stats::var(z$B), stats::var(z$S)), C_lo = qs(bs)[1], C_hi = qs(bs)[2])
    }
  }
  for (pg in names(PROG)) {
    o <- SCORES[[paste(tag, "cM_only")]][[pg]]; b <- SCORES[[paste(tag, "fixed_transcript_weights")]][[pg]]; ob <- SCORES[[paste(tag, "observed")]][[pg]]; n <- length(dd)
    cfun <- function(z, i) lg(stats::var(z$B[i]), stats::var(z$S[i]))
    set.seed(SEED); bs <- replicate(2000, { i <- sample.int(n, n, TRUE); c(cfun(o, i) - cfun(b, i), cfun(o, i) - cfun(ob, i), cfun(b, i)) })
    a0 <- seq_len(n)
    ATT[[length(ATT) + 1]] <- data.frame(comparison = tag, programme = pg, C_cM_only = cfun(o, a0), C_fixed_tx = cfun(b, a0), C_observed = cfun(ob, a0),
      attenuation = cfun(o, a0) - cfun(b, a0), attenuation_lo = qs(bs[1, ])[1], attenuation_hi = qs(bs[1, ])[2],
      attenuation_observed = cfun(o, a0) - cfun(ob, a0), attenuation_observed_lo = qs(bs[2, ])[1], attenuation_observed_hi = qs(bs[2, ])[2],
      C_fixed_tx_lo = qs(bs[3, ])[1], C_fixed_tx_hi = qs(bs[3, ])[2], overlaps_gse85176_ci = qs(bs[3, ])[1] <= 1.386 & qs(bs[3, ])[2] >= -1.002,
      composition_sufficient_in_principle = qs(bs[1, ])[1] > 0 & qs(bs[3, ])[1] <= 1.386 & qs(bs[3, ])[2] >= -1.002)
  }
  for (cond in c("C", cmp$st)) {
    A <- if (cond == "C") AC else AS
    X <- sapply(A, function(a) { ok <- a$cells >= 3 & colSums(a$x) > 0; v <- colSums(a$x[PANEL, , drop = FALSE]) / pmax(colSums(a$x), 1) * 1e6; v[!ok] <- NA; v })
    S <- stats::cov(X, use = "pairwise.complete.obs"); S[is.na(S)] <- 0
    LD[[length(LD) + 1]] <- data.frame(comparison = tag, cond = cond, lineage = LIN, weight = w, var_lineage_cpm = diag(S), own_term = w^2 * diag(S),
      cross_term = as.vector(2 * (S %*% w) * w - 2 * w^2 * diag(S)) / 2, total_bulk_var = as.numeric(t(w) %*% S %*% w))
  }
}
wr(do.call(rbind, ATT), "phase6_attenuation"); wr(do.call(rbind, SB), "phase6_synthetic_bulk"); wr(do.call(rbind, COMP), "phase6_composition"); wr(do.call(rbind, LD), "phase6_linear_decomposition")

draw_panel <- function(pick) { out <- character(0); for (x in pick) { x <- setdiff(x, out); if (length(x)) out <- c(out, x[sample.int(length(x), 1)]) }; out }
decomp <- function(Y, genes, p) {
  m <- length(genes); X <- t(Y[genes, p, drop = FALSE]); S <- stats::cov(X); cr <- stats::cor(X); off <- upper.tri(cr)
  c(var_programme = sum(S) / m^2, genewise_term = sum(diag(S)) / m^2, coordination_term = (sum(S) - sum(diag(S))) / m^2, mean_pairwise_cor = mean(cr[off]))
}
keepB <- Reduce(intersect, NZB$keep); keepR <- Reduce(intersect, NZR$keep)
HALL <- utils::read.delim("analysis/inputs/hallmark_all.tsv")
HALL <- HALL[!HALL$gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"), ]
NONPRAW <- lapply(split(HALL$gene_symbol, HALL$gs_name), setdiff, IFNALL)
nonp_for <- function(kp) Filter(function(g) length(g) >= 10, lapply(NONPRAW, intersect, kp))
NONP <- nonp_for(keepB)
ABS <- list(); RSC <- list()
for (L in c("mono", "nk")) for (sp in list(list(nz = NZB, d = D10, cond = "C"), list(nz = NZB, d = D10, cond = "B"), list(nz = NZR, d = DR, cond = "C"), list(nz = NZR, d = DR, cond = "R"))) {
  p <- prof(sp$d, L, sp$cond); Y <- sp$nz$Y; kp <- Reduce(intersect, sp$nz$keep); pg <- setdiff(kp, IFNALL); NP <- nonp_for(kp); ob <- decomp(Y, PANEL, p); n <- length(p)
  set.seed(SEED); bs <- replicate(2000, { i <- sample.int(n, n, TRUE); decomp(Y, PANEL, p[i]) })
  mB <- rowMeans(Y[c(pg, PANEL), prof(sp$d, L, "C")]); pick <- lapply(PANEL, function(g) pg[abs(mB[pg] - mB[g]) <= 0.25])
  set.seed(SEED); rnd <- replicate(2000, decomp(Y, draw_panel(pick), p))
  set.seed(SEED); coh <- do.call(cbind, lapply(NP, function(g) { replicate(200, decomp(Y, sample(g, 10), p)) }))
  cohm <- sapply(NP, function(g) { set.seed(SEED); stats::median(replicate(200, decomp(Y, sample(g, 10), p)["coordination_term"])) })
  for (q in names(ob)) ABS[[length(ABS) + 1]] <- data.frame(lineage = L, donors = if (identical(sp$d, D10)) "D10" else "C+B+R common", cond = sp$cond, quantity = q, observed = ob[[q]],
    boot_lo = qs(bs[q, ])[1], boot_hi = qs(bs[q, ])[2], random_median = stats::median(rnd[q, ]), random_q95 = stats::quantile(rnd[q, ], .95, names = FALSE), random_percentile = mean(rnd[q, ] < ob[[q]]),
    random_abs_diff = ob[[q]] - stats::median(rnd[q, ]), random_z = (ob[[q]] - stats::median(rnd[q, ])) / stats::sd(rnd[q, ]),
    coherent_median = stats::median(coh[q, ]), coherent_q95 = stats::quantile(coh[q, ], .95, names = FALSE), coherent_percentile = mean(coh[q, ] < ob[[q]]),
    coherent_abs_diff = ob[[q]] - stats::median(coh[q, ]), coherent_z = (ob[[q]] - stats::median(coh[q, ])) / stats::sd(coh[q, ]),
    coherent_programmes = length(NP), panel_rank_among_programme_medians = if (q == "coordination_term") sum(cohm < ob[[q]]) + 1 else NA)
}
for (L in c("mono", "nk")) for (sp in list(list(nz = NZB, d = D10, st = "B"), list(nz = NZR, d = DR, st = "R"))) {
  Y <- sp$nz$Y; pC <- prof(sp$d, L, "C"); pS <- prof(sp$d, L, sp$st); n <- length(pC)
  mc <- function(p) { r <- stats::cor(t(Y[PANEL, p])); mean(r[upper.tri(r)]) }
  ev1 <- function(p) { e <- eigen(stats::cov(t(Y[PANEL, p])), symmetric = TRUE, only.values = TRUE)$values; e[1] / sum(e) }
  SCv <- stats::cov(t(Y[PANEL, pC])); SSv <- stats::cov(t(Y[PANEL, pS])); v1 <- eigen(SCv, symmetric = TRUE)$vectors[, 1]
  set.seed(SEED); bd <- replicate(2000, { i <- sample.int(n, n, TRUE); mc(pS[i]) - mc(pC[i]) })
  RSC[[length(RSC) + 1]] <- data.frame(lineage = L, stim = sp$st, n = n, mean_cor_C = mc(pC), mean_cor_S = mc(pS), diff_S_minus_C = mc(pS) - mc(pC), diff_lo = qs(bd)[1], diff_hi = qs(bd)[2],
    first_eigen_share_C = ev1(pC), first_eigen_share_S = ev1(pS), share_on_untreated_pc1_C = as.numeric(t(v1) %*% SCv %*% v1) / sum(diag(SCv)), share_on_untreated_pc1_S = as.numeric(t(v1) %*% SSv %*% v1) / sum(diag(SSv)),
    total_var_ratio_log2 = log2(sum(diag(SCv)) / sum(diag(SSv))))
}
wr(do.call(rbind, ABS), "phase8_absolute_decomposition"); wr(do.call(rbind, RSC), "phase8_rescaling")

PB <- readRDS("cache/stimulated_state/pseudobulks.rds")
XC <- list()
for (sp in list(list(nm = "GSE96583", c0 = "ctrl", c1 = "stim"), list(nm = "HIRISA_separated", c0 = "ctrl", c1 = "stim"), list(nm = "HCD", c0 = "PBS", c1 = "IFN-beta"))) {
  x <- PB[[sp$nm]]; cnt <- x$pb$counts; rownames(cnt) <- x$sym; cnt <- cnt[!duplicated(rownames(cnt)) & !is.na(rownames(cnt)), ]
  j <- x$pb$meta$cond %in% c(sp$c0, sp$c1); pb <- list(counts = cnt[, j], meta = x$pb$meta[j, ]); pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  nz <- logcpm_by_lineage(pb, 2)
  for (L in c("mono", "nk")) {
    kp <- intersect(nz$keep[[L]], rownames(nz$Y)); g <- intersect(PANEL, kp); pg <- setdiff(kp, IFNALL)
    m <- pb$meta[pb$meta$lineage == L, ]; d <- sort(intersect(m$donor[m$cond == sp$c0], m$donor[m$cond == sp$c1]))
    p0 <- paste(d, L, sp$c0, sep = "|"); mB <- rowMeans(nz$Y[c(pg, g), p0]); pick <- lapply(g, function(h) pg[abs(mB[pg] - mB[h]) <= 0.25])
    for (cnd in c(sp$c0, sp$c1)) {
      p <- paste(d, L, cnd, sep = "|"); ob <- decomp(nz$Y, g, p)
      set.seed(SEED); rnd <- replicate(500, decomp(nz$Y, draw_panel(pick), p))
      XC[[length(XC) + 1]] <- data.frame(cohort = sp$nm, lineage = L, cond = cnd, donors = length(d), genes = length(g), t(ob), random_median_coordination = stats::median(rnd["coordination_term", ]),
        random_percentile_coordination = mean(rnd["coordination_term", ] < ob[["coordination_term"]]), random_percentile_var = mean(rnd["var_programme", ] < ob[["var_programme"]]))
    }
  }
}
wr(do.call(rbind, XC), "phase8_cross_cohort")

lin_scores <- function(donors, conds, progs) {
  out <- list()
  for (ct in LIN) {
    d <- donors; for (cd in conds) d <- intersect(d, AM$donor[AM$lineage == ct & AM$cond == cd & AM$n_cells >= 10])
    if (length(d) < 25) next
    j <- AM$lineage == ct & AM$donor %in% d & AM$cond %in% conds
    pb <- list(counts = CNT[, j], meta = AM[j, ]); pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
    nz <- logcpm_by_lineage(pb, 2)
    set.seed(SEED); h1 <- pb; h1$counts[] <- stats::rbinom(length(pb$counts), pb$counts, 0.5); h2 <- pb; h2$counts <- pb$counts - h1$counts
    n1 <- logcpm_by_lineage(h1, 2); n2 <- logcpm_by_lineage(h2, 2)
    for (pg in names(progs)) { g <- intersect(progs[[pg]], rownames(nz$Y)); if (length(g) < 5) next
      for (cd in conds) { pp <- paste(d, ct, cd, sep = "|")
        out[[length(out) + 1]] <- data.frame(donor = d, lineage = ct, cond = cd, programme = pg, score = colMeans(nz$Y[g, pp, drop = FALSE]),
                                             half1 = colMeans(n1$Y[g, pp, drop = FALSE]), half2 = colMeans(n2$Y[g, pp, drop = FALSE])) } }
  }
  do.call(rbind, out)
}
TECH <- data.frame(donor = sort(unique(M$donor)))
TECH$viability <- as.numeric(ctrl_via[TECH$donor]); TECH$pool <- M$batch[match(prof(TECH$donor, "mono", "C"), M$profile)]
TECH$cells <- as.numeric(tapply(AM$n_cells[AM$cond == "C"], AM$donor[AM$cond == "C"], sum)[TECH$donor]); TECH$umis <- as.numeric(tapply(colSums(CNT[, AM$cond == "C"]), AM$donor[AM$cond == "C"], sum)[TECH$donor])
resid_tech <- function(v, donors) { t <- TECH[match(donors, TECH$donor), ]; stats::resid(stats::lm(v ~ factor(t$pool) + t$viability + log(t$cells) + log(t$umis), na.action = stats::na.exclude)) }
cross_summ <- function(S, pg, cd) {
  z <- S[S$programme == pg & S$cond == cd, ]
  wide <- function(v) { w <- reshape(z[, c("donor", "lineage", v)], idvar = "donor", timevar = "lineage", direction = "wide"); rownames(w) <- w$donor; m <- as.matrix(w[, -1, drop = FALSE]); colnames(m) <- sub("^[^.]+[.]", "", colnames(m)); m }
  W <- wide("score"); r <- stats::cor(W, use = "pairwise.complete.obs"); up <- upper.tri(r)
  W1 <- wide("half1"); W2 <- wide("half2"); rh <- sapply(colnames(W), function(l) stats::cor(W1[, l], W2[, l], use = "complete.obs")); rel <- 2 * rh / (1 + rh)
  rd <- r / sqrt(outer(rel, rel)); WR <- apply(W, 2, function(v) { o <- rep(NA_real_, length(v)); k <- is.finite(v); o[k] <- resid_tech(v[k], rownames(W)[k]); o }); rr <- stats::cor(WR, use = "pairwise.complete.obs")
  list(W = W, median_r = stats::median(r[up], na.rm = TRUE), median_r_disattenuated = stats::median(rd[up], na.rm = TRUE), median_r_tech_residual = stats::median(rr[up], na.rm = TRUE),
       median_reliability = stats::median(rel), lineages = ncol(W))
}
PG9 <- c(list(panel_10 = PANEL), NONP)
S9 <- lin_scores(D10, "C", PG9)
X9 <- do.call(rbind, lapply(names(PG9), function(pg) { s <- cross_summ(S9, pg, "C"); data.frame(programme = pg, lineages = s$lineages, median_cross_lineage_r = s$median_r,
  median_r_disattenuated = s$median_r_disattenuated, median_r_tech_residual = s$median_r_tech_residual, median_split_half_reliability = s$median_reliability) }))
pct <- function(col) sapply(X9[[col]], function(v) mean(X9[[col]][X9$programme != "panel_10"] < v))
X9$percentile_vs_nonifn <- pct("median_cross_lineage_r"); X9$percentile_disattenuated <- pct("median_r_disattenuated"); X9$percentile_tech_residual <- pct("median_r_tech_residual")
wr(X9, "phase9_cross_lineage_by_programme")
W <- cross_summ(S9, "panel_10", "C")$W; W <- W[stats::complete.cases(W), , drop = FALSE]; Z <- scale(W); Fd <- rowMeans(Z)
mC <- M[M$cond == "C" & M$donor %in% names(Fd), ]
covs <- list(control_viability = ctrl_via[names(Fd)], total_cells = tapply(AM$n_cells[AM$cond == "C"], AM$donor[AM$cond == "C"], sum)[names(Fd)],
             total_umis = tapply(colSums(CNT[, AM$cond == "C"]), AM$donor[AM$cond == "C"], sum)[names(Fd)])
T9 <- do.call(rbind, lapply(names(covs), function(v) { t <- suppressWarnings(stats::cor.test(Fd, as.numeric(covs[[v]]), method = "spearman")); data.frame(covariate = v, test = "Spearman", estimate = unname(t$estimate), p = t$p.value) }))
poolC <- M$batch[match(prof(names(Fd), "mono", "C"), M$profile)]
T9 <- rbind(T9, data.frame(covariate = "pool of control sample", test = "Kruskal-Wallis", estimate = NA, p = stats::kruskal.test(Fd, factor(poolC))$p.value))
T9$p_bh <- stats::p.adjust(T9$p, "BH"); T9$n <- length(Fd); T9$first_eigen_share <- { r <- stats::cor(W, use = "pairwise.complete.obs"); e <- eigen(r, symmetric = TRUE, only.values = TRUE)$values; e[1] / sum(e) }
wr(T9, "phase9_donor_factor_covariates")
wr(data.frame(donor = names(Fd), F_d = Fd), "phase9_donor_factor")
S9R <- lin_scores(DR, c("C", "B", "R"), list(panel_10 = PANEL))
wr(do.call(rbind, lapply(c("C", "B", "R"), function(cd) { s <- cross_summ(S9R, "panel_10", cd); data.frame(donors = "C+B+R common", cond = cd, lineages = s$lineages, median_cross_lineage_r = s$median_r) })), "phase9_cross_lineage_by_condition")

p5 <- utils::read.csv(file.path(V3, "phase5_r848_vs_ifnb.csv")); p5g <- utils::read.csv(file.path(V3, "phase5_gene_level.csv"))
wr(data.frame(lineage = c("mono", "nk"), genes = 10, genes_abs_diff_lt_0_5 = sapply(c("mono", "nk"), function(L) sum(abs(p5g$diff_R_minus_beta[p5g$lineage == L]) < 0.5)),
              genes_L_positive = sapply(c("mono", "nk"), function(L) sum(p5g$L_gene[p5g$lineage == L] > 0)),
              hallmark_minus_panel_L = p5$L[p5$programme == "hallmark_ifna_minus_panel"], hallmark_minus_panel_L_lo = p5$L_lo[p5$programme == "hallmark_ifna_minus_panel"],
              hallmark_minus_panel_L_hi = p5$L_hi[p5$programme == "hallmark_ifna_minus_panel"], hallmark_minus_panel_tost_p = p5$tost_p[p5$programme == "hallmark_ifna_minus_panel"]), "phase13_summary")

pm_power <- function(n, ratio, rho, reps = 5000) mean(replicate(reps, { x <- stats::rnorm(n); y <- (rho * x + sqrt(1 - rho^2) * stats::rnorm(n)) / sqrt(ratio); pm_p(x, y) < 0.05 }))
set.seed(SEED)
PW <- expand.grid(n = c(12, 16, 20, 24, 32), ratio = c(2, 3, 4), rho = c(0, 0.3))
PW$power <- unlist(mclapply(seq_len(nrow(PW)), function(i) { set.seed(SEED + i); pm_power(PW$n[i], PW$ratio[i], PW$rho[i]) }, mc.cores = CORES, mc.set.seed = FALSE))
old <- utils::read.csv(file.path(V3, "phase12_power.csv"))
PW$previous <- old$power; PW$identical <- PW$power == old$power
wr(PW, "phase14_power_check")
pm_power2 <- function(n, ratio, rho, rel, reps) { s <- sqrt((1 - rel) / rel)
  mean(replicate(reps, { x <- stats::rnorm(n); y <- (rho * x + sqrt(1 - rho^2) * stats::rnorm(n)) / sqrt(ratio); pm_p(x + s * stats::rnorm(n), y + s * stats::rnorm(n)) < 0.05 })) }
PX <- expand.grid(n = c(12, 16, 24, 32, 48), ratio = c(1, 2, 3, 4), rho = c(0, 0.3, 0.5), reliability = c(1, 0.8, 0.6))
PX$observed_ratio <- (1 + (1 - PX$reliability) / PX$reliability) / (1 / PX$ratio + (1 - PX$reliability) / PX$reliability)
PX$power <- unlist(mclapply(seq_len(nrow(PX)), function(i) { set.seed(SEED + 500L + i); pm_power2(PX$n[i], PX$ratio[i], PX$rho[i], PX$reliability[i], 4000) }, mc.cores = CORES, mc.set.seed = FALSE))
wr(PX, "phase14_power_extended")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
