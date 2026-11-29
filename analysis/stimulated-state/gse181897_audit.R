for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R")) source(f)
A <- readRDS("cache/stimulated_state/gse181897_all_conditions.rds")
OUT <- "results/stimulated-state/gse181897-audit"
SEED <- 20261127L
NB <- 4000
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
LIG <- c(A = "A", B = "B", G = "G", P = "P", R = "R")

CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
NON <- utils::read.delim("analysis/inputs/hallmark_nonifn.tsv")
NONL <- lapply(split(NON$gene_symbol, NON$gs_name), setdiff, c(IFNA, IFNG, CORE))
IFNALL <- unique(c(IFNA, IFNG, CORE))

key <- sub("\\|[12]$", "", colnames(A$counts))
hf <- A$meta$half
FULL <- t(rowsum(t(A$counts), key, reorder = TRUE))
H1 <- H2 <- FULL * 0
H1[, key[hf == 1]] <- A$counts[, hf == 1]; H2[, key[hf == 2]] <- A$counts[, hf == 2]
stopifnot(max(abs(H1 + H2 - FULL)) == 0)
pm <- do.call(rbind, strsplit(colnames(FULL), "|", fixed = TRUE))
M <- data.frame(profile = colnames(FULL), donor = pm[, 1], lineage = pm[, 2], cond = pm[, 3])
mm <- unique(A$meta[, c("donor", "cond", "batch", "pool_code", "viability_sample", "viability_eq_ctrl")])
M <- merge(M, mm, by = c("donor", "cond"), sort = FALSE); M <- M[match(colnames(FULL), M$profile), ]
M$n_cells <- as.vector(tapply(A$meta$n_cells, key, sum)[M$profile])
M$lib <- colSums(FULL); M$detected <- colSums(FULL > 0)
M$panel_counts <- colSums(FULL[intersect(CORE, rownames(FULL)), ])
stopifnot(identical(M$profile, colnames(FULL)))

o <- A$obs
dsg <- unique(o[o$cond != "0", c("exp_id", "cond", "batch", "pool_code", "free_id")])
dsg$in_pool_code <- mapply(function(b, pc) b %in% strsplit(pc, "-")[[1]], dsg$batch, dsg$pool_code)
per_donor <- aggregate(cbind(n_conditions = cond, n_pools = batch) ~ exp_id, dsg, function(x) length(unique(x)))
wr(dsg[order(as.integer(dsg$exp_id), dsg$cond), ], "design_donor_condition_pool")
wr(data.frame(check = c("donor-condition samples", "samples in exactly one pool", "pool listed in donor pool_code", "donors with 6 conditions in 6 distinct pools", "distinct pool_code per donor", "free_id constant within donor across pools", "conditions per pool (min)", "donor-samples per pool (min,max)", "stray code 0 cells"),
              value = c(nrow(dsg), sum(!duplicated(dsg[, c("exp_id", "cond")])), sum(dsg$in_pool_code), sum(per_donor$n_conditions == 6 & per_donor$n_pools == 6),
                        all(tapply(dsg$pool_code, dsg$exp_id, function(x) length(unique(x))) == 1), all(tapply(dsg$free_id, dsg$exp_id, function(x) length(unique(x))) == 1),
                        min(tapply(dsg$cond, dsg$batch, function(x) length(unique(x)))), paste(range(table(dsg$batch)), collapse = ","), sum(o$cond == "0"))), "design_checks")
via <- unique(o[o$cond != "0", c("exp_id", "cond", "viability_sample", "viability_eq_ctrl")])
wr(aggregate(cbind(recorded = !is.na(viability_sample), eq_ctrl_recorded = !is.na(viability_eq_ctrl)) ~ cond, via, sum, na.action = na.pass), "viability_recording_by_condition")

prof <- function(d, L, c) paste(d, L, c, sep = "|")
ctrl_via <- with(M[M$cond == "C", ], tapply(viability_sample, donor, function(x) x[1]))
ncell <- function(d, L, c) { v <- M$n_cells[match(prof(d, L, c), M$profile)]; ifelse(is.na(v), 0L, v) }
eligible <- function(min_cells, conds, lineages = c("mono", "nk"), via_min = 50) {
  d <- sort(unique(M$donor))
  ok <- Reduce(`&`, lapply(conds, function(c) Reduce(`&`, lapply(lineages, function(L) ncell(d, L, c) >= min_cells))))
  d <- d[ok]
  if (!is.na(via_min)) d <- d[!is.na(ctrl_via[d]) & ctrl_via[d] >= via_min]
  d
}

donors64 <- sort(unique(o$exp_id[o$cond != "0"]))
EL <- expand.grid(donor = donors64, cond = c("C", "A", "B", "G", "P", "R"), lineage = c("mono", "nk"), stringsAsFactors = FALSE)
EL$profile <- prof(EL$donor, EL$lineage, EL$cond)
j <- match(EL$profile, M$profile)
EL$n_cells <- ifelse(is.na(j), 0L, M$n_cells[j]); EL$lib <- ifelse(is.na(j), 0, M$lib[j]); EL$detected <- ifelse(is.na(j), 0L, M$detected[j]); EL$panel_counts <- ifelse(is.na(j), 0, M$panel_counts[j])
EL <- merge(EL, dsg[, c("exp_id", "cond", "batch")], by.x = c("donor", "cond"), by.y = c("exp_id", "cond"), all.x = TRUE)
EL$control_viability <- ctrl_via[EL$donor]
wr(EL[order(as.integer(EL$donor), EL$cond, EL$lineage), ], "eligibility_profiles")
reason <- function(d, conds) {
  r <- character()
  for (c in conds) for (L in c("mono", "nk")) if (ncell(d, L, c) < 10) r <- c(r, sprintf("%s %s cells=%d", c, L, ncell(d, L, c)))
  if (is.na(ctrl_via[d])) r <- c(r, "control viability missing") else if (ctrl_via[d] < 50) r <- c(r, sprintf("control viability %.1f", ctrl_via[d]))
  if (!length(r)) "eligible" else paste(r, collapse = "; ")
}
ER <- data.frame(donor = donors64, ifn_beta = sapply(donors64, reason, c("C", "B")), ifn_gamma = sapply(donors64, reason, c("C", "B", "G")), control_viability = ctrl_via[donors64])
wr(ER, "eligibility_donors")
D10 <- eligible(10, c("C", "B")); D10G <- eligible(10, c("C", "B", "G"))
stopifnot(length(D10) == 39, length(D10G) == 37)
flow <- data.frame(step = c("donors in GEO series", "donors with any C and B cells", ">=10 cells mono+NK in C and B", "...and control viability >=50 (IFN-beta primary)", ">=10 cells mono+NK in C, B and G", "...and control viability >=50 (IFN-gamma)"),
                   n = c(64, length(intersect(unique(M$donor[M$cond == "C"]), unique(M$donor[M$cond == "B"]))), length(eligible(10, c("C", "B"), via_min = NA)), length(D10), length(eligible(10, c("C", "B", "G"), via_min = NA)), length(D10G)))
wr(flow, "selection_flow")

norm_set <- function(donors, conds, lineages = c("mono", "nk")) {
  j <- M$donor %in% donors & M$cond %in% conds & M$lineage %in% lineages & M$n_cells > 0
  pb <- list(counts = FULL[, j], meta = M[j, ])
  pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  nz <- logcpm_by_lineage(pb, 2)
  nf <- setNames(nz$norm$norm_factor, nz$norm$profile)
  half <- function(H) {
    h <- H[rownames(pb$counts), colnames(pb$counts)]
    out <- h
    for (L in unique(pb$meta$lineage)) {
      k <- pb$meta$lineage == L
      y <- edgeR::DGEList(h[, k], lib.size = colSums(h[, k]))
      y$samples$norm.factors <- nf[colnames(h)[k]]
      out[, k] <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    }
    out
  }
  c(nz, list(meta = pb$meta, H1 = half(H1), H2 = half(H2), counts = pb$counts))
}

sets_for <- function(nz) {
  sym <- rownames(nz$Y); keep <- Reduce(intersect, nz$keep)
  S <- c(list(panel_10 = intersect(CORE, sym), hallmark_ifna_minus_panel = setdiff(IFNA, CORE), hallmark_ifng_200 = IFNG, ifng_only = setdiff(IFNG, c(IFNA, CORE))),
         setNames(NONL, c("il6_jak_stat3", "inflammatory_response", "tnfa_nfkb")))
  lapply(setNames(names(S), names(S)), function(n) if (n == "panel_10") S[[n]] else intersect(S[[n]], keep))
}

levels_of <- function(nz, rows, stim, donors, lineages = c("mono", "nk")) {
  do.call(rbind, lapply(lineages, function(L) {
    pb <- prof(donors, L, "C"); ps <- prof(donors, L, stim)
    sc <- function(Y, p) colMeans(Y[rows, p, drop = FALSE])
    data.frame(donor = donors, lineage = L, B = sc(nz$Y, pb), S = sc(nz$Y, ps), B1 = sc(nz$H1, pb), B2 = sc(nz$H2, pb), S1 = sc(nz$H1, ps), S2 = sc(nz$H2, ps),
               pool_C = M$batch[match(pb, M$profile)], pool_S = M$batch[match(ps, M$profile)])
  }))
}

pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }
ols <- function(y, x) { s <- summary(stats::lm(y ~ x))$coefficients; ci <- s[2, 1] + c(-1, 1) * stats::qt(.975, length(x) - 2) * s[2, 2]; c(slope = s[2, 1], lo = ci[1], hi = ci[2]) }
pool_var <- function(y, f) { f <- factor(f); if (nlevels(f) < 2) return(stats::var(y)); r <- stats::lm(y ~ f); sum(stats::resid(r)^2) / r$df.residual }
lg <- function(a, b) if (is.finite(a) && is.finite(b) && a > 1e-6 && b > 1e-6) log2(a / b) else NA_real_
lgc <- function(a, b) if (is.finite(a) && is.finite(b) && a > 0 && b > 0) log2(a / b) else NA_real_

conv_stats <- function(d) {
  n <- nrow(d); b <- d$B; s <- d$S
  sig_b <- stats::cov(d$B1, d$B2); sig_s <- stats::cov(d$S1, d$S2)
  noise_b <- stats::var(d$B1 - d$B2) / 4; noise_s <- stats::var(d$S1 - d$S2) / 4
  set.seed(SEED)
  bs <- replicate(NB, { i <- sample.int(n, n, TRUE); c(lg(stats::var(b[i]), stats::var(s[i])), lgc(stats::cov(d$B1[i], d$B2[i]), stats::cov(d$S1[i], d$S2[i]))) })
  o <- ols(s, b); rh <- stats::cor(d$B1, d$B2); relB <- 2 * rh / (1 + rh)
  data.frame(n = n, var_B = stats::var(b), var_S = stats::var(s), C = lg(stats::var(b), stats::var(s)),
             C_lower = stats::quantile(bs[1, ], .025, na.rm = TRUE, names = FALSE), C_upper = stats::quantile(bs[1, ], .975, na.rm = TRUE, names = FALSE),
             signal_var_B = sig_b, signal_var_S = sig_s, noise_var_B = noise_b, noise_var_S = noise_s,
             C_signal = lgc(sig_b, sig_s), C_signal_lower = stats::quantile(bs[2, ], .025, na.rm = TRUE, names = FALSE), C_signal_upper = stats::quantile(bs[2, ], .975, na.rm = TRUE, names = FALSE),
             C_signal_boot_undefined = mean(is.na(bs[2, ])),
             reliability_B = relB, reliability_S = { r <- stats::cor(d$S1, d$S2); 2 * r / (1 + r) },
             C_mad = log2(stats::mad(b) / stats::mad(s)), C_pool_adjusted = lg(pool_var(b, d$pool_C), pool_var(s, d$pool_S)),
             pitman_morgan_p = pm_p(s, b), shapiro_sum_p = stats::shapiro.test(b + s)$p.value, shapiro_diff_p = stats::shapiro.test(b - s)$p.value,
             mean_B = mean(b), mean_S = mean(s), mean_R = mean(s - b),
             slope = o[["slope"]], slope_lower = o[["lo"]], slope_upper = o[["hi"]], slope_disattenuated = o[["slope"]] / relB, cor_S_B = stats::cor(s, b))
}

cgm <- function(x, g1, g2) {
  n <- length(x); e <- x - mean(x)
  v <- function(g) { s <- tapply(e, g, sum); G <- length(s); G / (G - 1) * sum(s^2) / n^2 }
  V <- v(g1) + v(g2) - v(paste(g1, g2))
  if (V <= 0) V <- max(v(g1), v(g2))
  df <- min(length(unique(g1)), length(unique(g2))) - 1
  mean(x) + c(-1, 1) * stats::qt(.975, df) * sqrt(V)
}
theta_pool <- function(lv) {
  w <- reshape(lv[, c("donor", "lineage", "B", "S", "pool_C", "pool_S")], idvar = c("donor", "pool_C", "pool_S"), timevar = "lineage", direction = "wide")
  delta <- (w$S.mono - w$S.nk) - (w$B.mono - w$B.nk)
  fC <- factor(w$pool_C); fS <- factor(w$pool_S)
  fe <- stats::lm(delta ~ fC + fS, contrasts = list(fC = "contr.sum", fS = "contr.sum"))
  sfe <- summary(fe)$coefficients[1, ]
  ci <- ci_t(delta); cg <- cgm(delta, w$pool_C, w$pool_S)
  pos <- tapply(delta > 0, w$pool_S, function(z) paste0(sum(z), "/", length(z)))
  data.frame(n = length(delta), theta = mean(delta), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(delta > 0),
             theta_pool_fe = sfe[1], pool_fe_lower = sfe[1] - stats::qt(.975, fe$df.residual) * sfe[2], pool_fe_upper = sfe[1] + stats::qt(.975, fe$df.residual) * sfe[2], pool_fe_df = fe$df.residual,
             cgm_lower = cg[1], cgm_upper = cg[2], n_pools_C = nlevels(fC), n_pools_S = nlevels(fS), positives_by_stim_pool = paste(names(pos), pos, sep = ":", collapse = " "))
}

NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
SETS <- sets_for(NZB)
wr(data.frame(gene_set = names(SETS), n_used = lengths(SETS), genes = sapply(SETS, paste, collapse = ";")), "gene_sets")
LVB <- levels_of(NZB, SETS$panel_10, "B", D10)
v1 <- utils::read.csv("results/stimulated-state/gse181897/levels_by_donor.csv"); v1 <- v1[v1$ligand == "IFN-beta" & v1$gene_set == "panel_10", ]
v1 <- v1[match(D10, v1$donor), ]
recomputed <- c(max(abs(LVB$B[LVB$lineage == "mono"] - v1$B_mono)), max(abs(LVB$S[LVB$lineage == "nk"] - v1$S_nk)))

PRIM <- rbind(data.frame(ligand = "B", lineage = "mono", conv_stats(LVB[LVB$lineage == "mono", ])), data.frame(ligand = "B", lineage = "nk", conv_stats(LVB[LVB$lineage == "nk", ])))
wr(PRIM, "convergence_panel_ifnb_measurement_aware")
TP <- theta_pool(LVB)
wr(TP, "theta_pool_aware")
wr(LVB, "levels_panel_ifnb_halves")

lvb_cross <- reshape(LVB[, c("donor", "lineage", "B", "S")], idvar = "donor", timevar = "lineage", direction = "wide")
DBS <- data.frame(quantity = c("var D_B (mono-NK, untreated)", "var D_S (mono-NK, IFN-beta)", "log2 var ratio D_B/D_S", "mean |S_mono - S_nk|", "mean |B_mono - B_nk|", "KS distance mono vs nk, untreated", "KS distance mono vs nk, IFN-beta"),
                  value = with(lvb_cross, c(stats::var(B.mono - B.nk), stats::var(S.mono - S.nk), log2(stats::var(B.mono - B.nk) / stats::var(S.mono - S.nk)), mean(abs(S.mono - S.nk)), mean(abs(B.mono - B.nk)),
                                            suppressWarnings(stats::ks.test(B.mono, B.nk)$statistic), suppressWarnings(stats::ks.test(S.mono, S.nk)$statistic))))
wr(DBS, "between_lineage_convergence")

prec <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(c("C", "B"), function(c) {
  m <- M[M$lineage == L & M$cond == c & M$donor %in% D10, ]
  data.frame(lineage = L, cond = c, median_cells = stats::median(m$n_cells), median_lib = stats::median(m$lib), median_detected = stats::median(m$detected),
             median_panel_counts = stats::median(m$panel_counts), poisson_var_log2_floor = stats::median((1 / log(2))^2 / m$panel_counts))
}))))
wr(prec, "measurement_precision_by_condition")

grid <- do.call(rbind, lapply(c(10, 20, 30, 50), function(k) {
  dd <- eligible(k, c("C", "B")); com <- eligible(20, c("C", "B"))
  run <- function(donors, label) {
    if (length(donors) < 5) return(data.frame(min_cells = k, donor_set = label, n = length(donors), theta = NA, ci_lower = NA, ci_upper = NA, n_positive = NA, C_mono = NA, C_nk = NA, C_signal_mono = NA, C_signal_nk = NA))
    nz <- norm_set(donors, c("C", "B")); lv <- levels_of(nz, intersect(CORE, rownames(nz$Y)), "B", donors); tp <- theta_pool(lv)
    cm <- conv_stats(lv[lv$lineage == "mono", ]); cn <- conv_stats(lv[lv$lineage == "nk", ])
    data.frame(min_cells = k, donor_set = label, n = length(donors), theta = tp$theta, ci_lower = tp$ci_lower, ci_upper = tp$ci_upper, n_positive = tp$n_positive,
               C_mono = cm$C, C_nk = cn$C, C_signal_mono = cm$C_signal, C_signal_nk = cn$C_signal)
  }
  rbind(run(dd, "own eligible set"), run(intersect(dd, com), "common subset (eligible at >=20)"))
}))
wr(grid, "threshold_grid")

base_all <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  m <- M[M$lineage == L & M$cond == "C" & M$n_cells >= 3, ]
  cp <- t(t(FULL[intersect(CORE, rownames(FULL)), m$profile]) / m$lib) * 1e6
  data.frame(donor = m$donor, lineage = L, panel_logcpm_raw = colMeans(log2(cp + 2)), n_cells = m$n_cells, lib = m$lib, pool = m$batch)
}))
base_all$included <- base_all$donor %in% D10; base_all$viability <- ctrl_via[base_all$donor]
sel_cmp <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(c("panel_logcpm_raw", "n_cells", "lib", "viability"), function(v) {
  x <- base_all[base_all$lineage == L, ]; a <- x[[v]][x$included]; b <- x[[v]][!x$included]; b <- b[is.finite(b)]
  tt <- if (length(b) >= 2) stats::t.test(a, b) else NULL
  data.frame(lineage = L, variable = v, n_included = length(a), n_excluded = length(b), mean_included = mean(a, na.rm = TRUE), mean_excluded = if (length(b)) mean(b) else NA,
             diff_lower = if (!is.null(tt)) tt$conf.int[1] else NA, diff_upper = if (!is.null(tt)) tt$conf.int[2] else NA)
}))))
wr(sel_cmp, "selection_included_vs_excluded")
wr(base_all, "baseline_all_donors")

set.seed(SEED)
thin_once <- function(mode, nz0) {
  j <- M$donor %in% D10 & M$cond %in% c("C", "B")
  h1 <- H1[, j]; h2 <- H2[, j]; mt <- M[j, ]
  pr <- intersect(CORE, rownames(FULL))
  for (k in which(mt$cond == "B")) {
    cp <- match(prof(mt$donor[k], mt$lineage[k], "C"), mt$profile)
    p <- if (mode == "panel") sum(FULL[pr, mt$profile[cp]]) / sum(FULL[pr, mt$profile[k]]) else mt$lib[cp] / mt$lib[k]
    p <- min(1, p)
    h1[, k] <- stats::rbinom(nrow(h1), h1[, k], p); h2[, k] <- stats::rbinom(nrow(h2), h2[, k], p)
  }
  full <- h1 + h2
  fx <- function(h) { lb <- colSums(h); t(t(log2(t(t(h[pr, ] + 0.5) / lb) * 1e6))) }
  fxs <- lapply(list(F = full, H1 = h1, H2 = h2), function(h) colMeans(fx(h)))
  fixed <- sapply(c("mono", "nk"), function(L) {
    pb_ <- prof(D10, L, "C"); ps_ <- prof(D10, L, "B")
    c(C_fixed = lg(stats::var(fxs$F[pb_]), stats::var(fxs$F[ps_])), C_signal_fixed = lgc(stats::cov(fxs$H1[pb_], fxs$H2[pb_]), stats::cov(fxs$H1[ps_], fxs$H2[ps_])))
  })
  pb <- list(counts = full[rowSums(full) > 0, ], meta = mt)
  nz <- logcpm_by_lineage(pb, 2); nf <- setNames(nz$norm$norm_factor, nz$norm$profile)
  hl <- function(h) { h <- h[rownames(pb$counts), ]; for (L in c("mono", "nk")) { k <- mt$lineage == L; y <- edgeR::DGEList(h[, k], lib.size = colSums(h[, k])); y$samples$norm.factors <- nf[colnames(h)[k]]; h[, k] <- edgeR::cpm(y, log = TRUE, prior.count = 2) }; h }
  nz$H1 <- hl(h1); nz$H2 <- hl(h2)
  lv <- levels_of(nz, pr, "B", D10)
  rbind(sapply(c("mono", "nk"), function(L) { d <- lv[lv$lineage == L, ]; c(C = lg(stats::var(d$B), stats::var(d$S)), C_signal = lgc(stats::cov(d$B1, d$B2), stats::cov(d$S1, d$S2)), slope = ols(d$S, d$B)[["slope"]]) }), fixed)
}
OBSF <- {
  j <- M$donor %in% D10 & M$cond %in% c("C", "B"); pr <- intersect(CORE, rownames(FULL))
  sc <- function(h) { h <- h[, j]; colMeans(log2(t(t(h[pr, ] + 0.5) / colSums(h)) * 1e6)) }
  f <- sc(FULL); a <- sc(H1); b <- sc(H2)
  sapply(c("mono", "nk"), function(L) { pb_ <- prof(D10, L, "C"); ps_ <- prof(D10, L, "B"); c(C_fixed = lg(stats::var(f[pb_]), stats::var(f[ps_])), C_signal_fixed = lgc(stats::cov(a[pb_], b[pb_]), stats::cov(a[ps_], b[ps_]))) })
}
TH <- do.call(rbind, lapply(c("panel", "library"), function(mode) {
  r <- replicate(50, thin_once(mode))
  do.call(rbind, lapply(c("mono", "nk"), function(L) data.frame(mode = mode, lineage = L, stat = c("C", "C_signal", "slope", "C_fixed_pseudocount", "C_signal_fixed_pseudocount"),
    median = apply(r[, L, ], 1, stats::median, na.rm = TRUE), q025 = apply(r[, L, ], 1, stats::quantile, .025, na.rm = TRUE), q975 = apply(r[, L, ], 1, stats::quantile, .975, na.rm = TRUE),
    observed = c(PRIM$C[PRIM$lineage == L], PRIM$C_signal[PRIM$lineage == L], PRIM$slope[PRIM$lineage == L], OBSF[, L]))))
}))
wr(TH, "thinning")

disp_tech <- function(L, c) {
  pr <- intersect(CORE, rownames(FULL)); ps <- M$profile[M$lineage == L & M$cond == c & M$donor %in% D10]
  a <- H1[pr, ps]; b <- H2[pr, ps]
  num <- sum((a - b)^2 - (a + b)); den <- sum(a^2 + b^2)
  max(num / den, 0)
}
PHI <- expand.grid(lineage = c("mono", "nk"), cond = c("C", "B"), stringsAsFactors = FALSE); PHI$phi_tech <- mapply(disp_tech, PHI$lineage, PHI$cond)
wr(PHI, "technical_dispersion_panel")

sim_one <- function(L, scen, sd_ratio) {
  pr <- intersect(CORE, rownames(FULL)); nf <- setNames(NZB$norm$norm_factor, NZB$norm$profile)
  pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
  qB <- t(t(FULL[pr, pB]) / M$lib[match(pB, M$profile)]); qS <- t(t(FULL[pr, pS]) / M$lib[match(pS, M$profile)])
  mB <- rowMeans(log(qB + 1e-9)); mS <- rowMeans(log(qS + 1e-9))
  tauB <- sqrt(max(PRIM$signal_var_B[PRIM$lineage == L], 0)) * log(2)
  u <- stats::rnorm(length(D10), 0, tauB)
  uS <- if (scen == "S2") u * sd_ratio else u
  gen <- function(m, uu, p, cond, libscale = 1, extra = 0) {
    phi <- PHI$phi_tech[PHI$lineage == L & PHI$cond == cond]
    sapply(seq_along(p), function(i) {
      lib <- M$lib[match(p[i], M$profile)] * libscale
      mu <- lib * exp(m + uu[i] + if (extra > 0) stats::rnorm(1, 0, extra) else 0) / 2
      size <- if (phi > 0) 1 / phi else 1e8
      stats::rnbinom(length(m), mu = mu, size = size) + stats::rnbinom(length(m), mu = mu, size = size)
    })
  }
  cB <- gen(mB, u, pB, "C")
  cS <- gen(mS, uS, pS, "B", libscale = if (scen == "S3") 0.5 else 1, extra = if (scen == "S4") 0.2 else 0)
  sc <- function(cnt, p, libscale = 1) {
    lib <- M$lib[match(p, M$profile)] * libscale; eff <- lib * nf[p]
    colMeans(log2(t((t(cnt) + 2 * eff / mean(eff)) / (eff + 4 * eff / mean(eff))) * 1e6))
  }
  b <- sc(cB, pB); s <- sc(cS, pS, if (scen == "S3") 0.5 else 1)
  c(C = lg(stats::var(b), stats::var(s)), slope = ols(s, b)[["slope"]])
}
SIM <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  sr <- sqrt(max(PRIM$signal_var_S[PRIM$lineage == L], 0) / PRIM$signal_var_B[PRIM$lineage == L])
  do.call(rbind, lapply(c("S1", "S2", "S3", "S4"), function(sc) {
    r <- replicate(200, sim_one(L, sc, sr))
    data.frame(lineage = L, scenario = sc, C_median = stats::median(r["C", ]), C_q025 = stats::quantile(r["C", ], .025, names = FALSE), C_q975 = stats::quantile(r["C", ], .975, names = FALSE),
               slope_median = stats::median(r["slope", ]), observed_C = PRIM$C[PRIM$lineage == L], observed_slope = PRIM$slope[PRIM$lineage == L])
  }))
}))
SIM$scenario_label <- c(S1 = "latent variance unchanged (additive log shift)", S2 = "latent variance reduced to C_signal", S3 = "S1 + stimulated libraries halved", S4 = "S1 + sample-level multiplicative noise sd 0.2")[SIM$scenario]
wr(SIM, "simulation_measurement_scenarios")

pool_genes <- setdiff(Reduce(intersect, NZB$keep), IFNALL)
gstat <- function(L) {
  pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
  g <- c(pool_genes, SETS$panel_10)
  data.frame(gene = g, lineage = L, mean_B = rowMeans(NZB$Y[g, pB]), var_B = apply(NZB$Y[g, pB], 1, stats::var), R = rowMeans(NZB$Y[g, pS] - NZB$Y[g, pB]))
}
GS <- rbind(gstat("mono"), gstat("nk"))
draw_C <- function(L, genes) { pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B"); lg(stats::var(colMeans(NZB$Y[genes, pB])), stats::var(colMeans(NZB$Y[genes, pS]))) }
draw_V <- function(L, genes) { pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B"); c(stats::var(colMeans(NZB$Y[genes, pB])), stats::var(colMeans(NZB$Y[genes, pS]))) }
ctrl_family <- function(L, fam) {
  g <- GS[GS$lineage == L, ]; pan <- g[g$gene %in% SETS$panel_10, ]; cand <- g[g$gene %in% pool_genes, ]
  pick <- lapply(seq_len(nrow(pan)), function(i) {
    x <- pan[i, ]
    if (fam == "K1") w <- abs(cand$mean_B - x$mean_B) <= 0.25
    if (fam == "K2") { w <- abs(cand$mean_B - x$mean_B) <= 0.25 & abs(log2(cand$var_B / x$var_B)) <= 0.5; if (sum(w) < 5) w <- abs(cand$mean_B - x$mean_B) <= 0.5 & abs(log2(cand$var_B / x$var_B)) <= 1 }
    if (fam == "K3") w <- abs(cand$R - x$R) <= 0.25 * abs(x$R)
    cand$gene[w]
  })
  ok <- all(lengths(pick) > 0)
  draws <- if (ok) replicate(2000, draw_C(L, unique(vapply(pick, function(p) p[sample.int(length(p), 1)], "")))) else NA
  obs <- PRIM$C[PRIM$lineage == L]
  data.frame(lineage = L, family = fam, min_candidates = min(lengths(pick)), median_candidates = stats::median(lengths(pick)), draws = sum(is.finite(draws)),
             observed_C = obs, ctrl_median = stats::median(draws, na.rm = TRUE), ctrl_q95 = stats::quantile(draws, .95, na.rm = TRUE, names = FALSE),
             ctrl_max = if (ok) max(draws, na.rm = TRUE) else NA, percentile_observed = mean(draws < obs, na.rm = TRUE), mc_se = sqrt(mean(draws < obs, na.rm = TRUE) * (1 - mean(draws < obs, na.rm = TRUE)) / sum(is.finite(draws))))
}
set.seed(SEED)
CTRL <- do.call(rbind, lapply(c("mono", "nk"), function(L) do.call(rbind, lapply(c("K1", "K2", "K3"), function(f) ctrl_family(L, f)))))
set.seed(SEED)
VP <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  g <- GS[GS$lineage == L & GS$gene %in% pool_genes, ]; pan <- GS[GS$lineage == L & GS$gene %in% SETS$panel_10, ]
  dr <- t(replicate(2000, draw_V(L, unique(vapply(pan$mean_B, function(m) { c <- g$gene[abs(g$mean_B - m) <= 0.25]; c[sample.int(length(c), 1)] }, "")))))
  ob <- draw_V(L, SETS$panel_10)
  data.frame(lineage = L, observed_var_B = ob[1], observed_var_S = ob[2], K1_median_var_B = stats::median(dr[, 1]), K1_median_var_S = stats::median(dr[, 2]),
             percentile_var_B = mean(dr[, 1] < ob[1]), percentile_var_S = mean(dr[, 2] < ob[2]), fold_var_B_over_K1 = ob[1] / stats::median(dr[, 1]))
}))
wr(VP, "control_panels_variance_components")
CTRL$family_label <- c(K1 = "baseline-abundance matched", K2 = "abundance + baseline-variance matched", K3 = "IFN-beta induction matched (response-conditioned)")[CTRL$family]
wr(CTRL, "control_panels")

GL <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  pB <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
  rbind(do.call(rbind, lapply(SETS$panel_10, function(g) data.frame(lineage = L, analysis = "single gene", gene = g, C = lg(stats::var(NZB$Y[g, pB]), stats::var(NZB$Y[g, pS])),
                                                                     C_signal = lgc(stats::cov(NZB$H1[g, pB], NZB$H2[g, pB]), stats::cov(NZB$H1[g, pS], NZB$H2[g, pS])), R = mean(NZB$Y[g, pS] - NZB$Y[g, pB]), mean_B = mean(NZB$Y[g, pB])))),
        do.call(rbind, lapply(SETS$panel_10, function(g) { gg <- setdiff(SETS$panel_10, g); data.frame(lineage = L, analysis = "leave one gene out", gene = g, C = draw_C(L, gg), C_signal = NA, R = NA, mean_B = NA) })))
}))
wr(GL, "panel_gene_level")

ligand_donors <- function(l) if (l == "P") eligible(10, c("C", "P"), "nk") else eligible(10, c("C", l))
XC <- list(); LVX <- list(); NZX <- list()
for (l in c("A", "B", "G", "R", "P")) {
  dd <- ligand_donors(l); lins <- if (l == "P") "nk" else c("mono", "nk")
  nz <- norm_set(dd, c("C", l), lins); st <- sets_for(if (l == "P") within(nz, keep <- list(nk = nz$keep$nk)) else nz)
  NZX[[l]] <- list(nz = nz, donors = dd, sets = st)
  for (gs in names(st)) {
    lv <- levels_of(nz, st[[gs]], l, dd, lins)
    LVX[[length(LVX) + 1]] <- data.frame(ligand = l, gene_set = gs, lv)
    for (L in lins) XC[[length(XC) + 1]] <- data.frame(ligand = l, gene_set = gs, lineage = L, n_genes = length(st[[gs]]), conv_stats(lv[lv$lineage == L, ]))
  }
}
XC <- do.call(rbind, XC); LVX <- do.call(rbind, LVX)
wr(XC, "cross_cytokine_convergence")
set.seed(SEED)
PAIR <- do.call(rbind, lapply(c("A", "G", "R"), function(l) do.call(rbind, lapply(c("mono", "nk"), function(L) {
  a <- LVX[LVX$ligand == "B" & LVX$gene_set == "panel_10" & LVX$lineage == L, ]; b <- LVX[LVX$ligand == l & LVX$gene_set == "panel_10" & LVX$lineage == L, ]
  d <- intersect(a$donor, b$donor); a <- a[match(d, a$donor), ]; b <- b[match(d, b$donor), ]; n <- length(d)
  f <- function(i) log2(stats::var(b$S[i]) / stats::var(a$S[i]))
  bs <- replicate(NB, f(sample.int(n, n, TRUE)))
  data.frame(ligand = l, lineage = L, n_common = n, mean_S_minus_S_beta = mean(b$S - a$S), mean_R_ligand = mean(b$S - b$B), mean_R_beta = mean(a$S - a$B),
             C_ligand = lg(stats::var(b$B), stats::var(b$S)), C_beta = lg(stats::var(a$B), stats::var(a$S)),
             log2_varS_ligand_over_beta = f(seq_len(n)), lower = stats::quantile(bs, .025, names = FALSE), upper = stats::quantile(bs, .975, names = FALSE),
             cor_S_ligand_S_beta = stats::cor(a$S, b$S))
}))))
wr(PAIR, "paired_ligand_vs_ifnb_common_donors")
wr(LVX, "cross_cytokine_levels")

GX <- do.call(rbind, lapply(names(NZX), function(l) {
  z <- NZX[[l]]; lins <- if (l == "P") "nk" else c("mono", "nk")
  do.call(rbind, lapply(lins, function(L) {
    g <- Reduce(intersect, z$nz$keep); pB <- prof(z$donors, L, "C"); pS <- prof(z$donors, L, l)
    vb <- apply(z$nz$Y[g, pB], 1, stats::var); vs <- apply(z$nz$Y[g, pS], 1, stats::var)
    data.frame(ligand = l, lineage = L, gene = g, R = rowMeans(z$nz$Y[g, pS] - z$nz$Y[g, pB]), mean_B = rowMeans(z$nz$Y[g, pB]), mean_S = rowMeans(z$nz$Y[g, pS]),
               C = ifelse(vb > 1e-6 & vs > 1e-6, log2(vb / vs), NA), ifn_gene = g %in% IFNALL)
  }))
}))
GX$induction_bin <- cut(GX$R, c(-Inf, -1, 1, 2, 3, 5, Inf), right = FALSE)
GB <- aggregate(C ~ ligand + lineage + induction_bin + ifn_gene, GX, function(x) c(n = length(x), median = stats::median(x)))
GB <- data.frame(GB[, 1:4], n_genes = GB$C[, "n"], median_gene_C = GB$C[, "median"])
wr(GB, "gene_level_convergence_by_induction")
RS <- .Random.seed; set.seed(SEED)
gfit <- do.call(rbind, lapply(split(GX[GX$R >= 1 & is.finite(GX$C), ], ~ ligand + lineage, drop = TRUE), function(z) {
  f <- stats::lm(C ~ R + mean_B + ifn_gene, z)
  s <- summary(f)$coefficients
  has <- "ifn_geneTRUE" %in% rownames(s)
  zz <- NZX[[z$ligand[1]]]; pB <- prof(zz$donors, z$lineage[1], "C"); pS <- prof(zz$donors, z$lineage[1], z$ligand[1])
  YB <- zz$nz$Y[z$gene, pB, drop = FALSE]; YS <- zz$nz$Y[z$gene, pS, drop = FALSE]; n <- ncol(YB)
  rv <- function(Y) rowSums((Y - rowMeans(Y))^2) / (ncol(Y) - 1)
  bt <- if (has) replicate(1000, {
    i <- sample.int(n, n, TRUE); vb <- rv(YB[, i, drop = FALSE]); vs <- rv(YS[, i, drop = FALSE])
    d <- data.frame(C = ifelse(vb > 1e-6 & vs > 1e-6, log2(vb / vs), NA), R = rowMeans(YS[, i, drop = FALSE] - YB[, i, drop = FALSE]), mean_B = rowMeans(YB[, i, drop = FALSE]), ifn_gene = z$ifn_gene)
    unname(stats::coef(stats::lm(C ~ R + mean_B + ifn_gene, d))["ifn_geneTRUE"])
  }) else NA
  data.frame(ligand = z$ligand[1], lineage = z$lineage[1], n_induced_genes = nrow(z), n_ifn = sum(z$ifn_gene), n_donors = n,
             slope_C_on_R = s["R", 1], slope_C_on_meanB = s["mean_B", 1],
             ifn_gene_effect = if (has) s["ifn_geneTRUE", 1] else NA,
             ifn_gene_se_donor_boot = if (has) stats::sd(bt, na.rm = TRUE) else NA,
             ifn_gene_lo_donor_boot = if (has) stats::quantile(bt, .025, na.rm = TRUE, names = FALSE) else NA,
             ifn_gene_hi_donor_boot = if (has) stats::quantile(bt, .975, na.rm = TRUE, names = FALSE) else NA,
             ifn_gene_se_genes_independent = if (has) s["ifn_geneTRUE", 2] else NA)
}))
assign(".Random.seed", RS, envir = .GlobalEnv)
wr(gfit, "gene_level_convergence_model")

PQ <- do.call(rbind, lapply(names(SETS), function(gs) {
  a <- levels_of(NZB, SETS[[gs]], "G", D10G); b <- levels_of(NZB, SETS[[gs]], "B", D10G)
  w <- function(x) with(reshape(x[, c("donor", "lineage", "B", "S")], idvar = "donor", timevar = "lineage", direction = "wide"), data.frame(donor, D_S = S.mono - S.nk, D_B = B.mono - B.nk, R_mono = S.mono - B.mono, R_nk = S.nk - B.nk))
  a <- w(a); b <- w(b); stopifnot(identical(a$donor, b$donor), max(abs(a$D_B - b$D_B)) < 1e-12)
  Q <- a$D_S - b$D_S; ci <- ci_t(Q)
  data.frame(gene_set = gs, n = length(Q), Q = mean(Q), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(Q > 0), shared_control_cancels = TRUE,
             R_mono_beta = mean(b$R_mono), R_nk_beta = mean(b$R_nk), R_mono_gamma = mean(a$R_mono), R_nk_gamma = mean(a$R_nk))
}))
nzBo <- NZX$B$nz; nzGo <- NZX$G$nz; com <- intersect(NZX$B$donors, NZX$G$donors)
pc <- prof(com, "mono", "C")
PQ$pairwise_norm_max_control_discrepancy <- max(abs(colMeans(nzBo$Y[SETS$panel_10, pc]) - colMeans(nzGo$Y[SETS$panel_10, pc])))
wr(PQ, "ifn_gamma_minus_beta")

PRED <- do.call(rbind, lapply(split(LVX, ~ ligand + gene_set + lineage, drop = TRUE), function(z) {
  if (mean(z$S - z$B) < 0.5) return(NULL)
  n <- nrow(z); e <- matrix(NA, n, 3, dimnames = list(NULL, c("endpoint", "induction", "ols")))
  for (i in seq_len(n)) {
    tr <- z[-i, ]
    e[i, ] <- z$S[i] - c(mean(tr$S), z$B[i] + mean(tr$S - tr$B), sum(stats::coef(stats::lm(S ~ B, tr)) * c(1, z$B[i])))
  }
  dd <- e[, "induction"]^2 - e[, "endpoint"]^2; ci <- ci_t(dd)
  do2 <- e[, "endpoint"]^2 - e[, "ols"]^2; ci2 <- ci_t(do2)
  data.frame(ligand = z$ligand[1], gene_set = z$gene_set[1], lineage = z$lineage[1], n = n, rmse_endpoint = sqrt(mean(e[, 1]^2)), rmse_induction = sqrt(mean(e[, 2]^2)), rmse_ols = sqrt(mean(e[, 3]^2)),
             sqerr_induction_minus_endpoint = mean(dd), lower = ci[1], upper = ci[2], sqerr_endpoint_minus_ols = mean(do2), ols_lower = ci2[1], ols_upper = ci2[2])
}))
PRED <- merge(PRED, XC[, c("ligand", "gene_set", "lineage", "C", "slope", "mean_R")], by = c("ligand", "gene_set", "lineage"))
wr(PRED, "prediction_endpoint_vs_induction")
wr(data.frame(statistic = c("rows", "cor(C, log rmse_induction/rmse_endpoint)", "cor(slope, sqerr_endpoint_minus_ols)"),
              value = c(nrow(PRED), stats::cor(PRED$C, log(PRED$rmse_induction / PRED$rmse_endpoint), use = "complete"), stats::cor(PRED$slope, PRED$sqerr_endpoint_minus_ols, use = "complete"))), "prediction_summary")

ob <- o[o$batch == "0", ]
adt <- A$adt_pool0[ob$barcode, ]
clr <- log1p(adt) - rowMeans(log1p(adt))
mk <- c(CD14 = "CD14|CD14", CD16 = "CD16|FCGR3A", CD56 = "CD56|NCAM1", CD335 = "CD335|NCR1", CD94 = "CD94|KLRD1", CD3 = "CD3|CD3E", HLA_ABC = "HLA-ABC|HLA-A_B_C", CD274 = "CD274|CD274", CD54 = "CD54|ICAM1", CD69 = "CD69|CD69", CD38 = "CD38|CD38", CD64_absent = NA)
mk <- mk[!is.na(mk) & mk %in% colnames(clr)]
clr <- clr[, mk]; colnames(clr) <- names(mk); mk <- setNames(names(mk), names(mk))
thr <- sapply(mk[c("CD14", "CD56", "CD3")], function(m) { k <- stats::kmeans(clr[, m], centers = stats::quantile(clr[, m], c(.1, .9))); mean(range(k$centers)) })
prot_class <- ifelse(clr[, mk["CD14"]] > thr["CD14"] & clr[, mk["CD56"]] <= thr["CD56"] & clr[, mk["CD3"]] <= thr["CD3"], "protein_mono",
               ifelse(clr[, mk["CD56"]] > thr["CD56"] & clr[, mk["CD14"]] <= thr["CD14"] & clr[, mk["CD3"]] <= thr["CD3"], "protein_nk", "other"))
mk2 <- c(CD33 = "CD33|CD33", CD11c = "CD11c|ITGAX", CD335 = "CD335|NCR1")
raw <- log1p(A$adt_pool0[ob$barcode, ]); raw <- raw - rowMeans(raw)
multi <- ifelse(raw[, mk2["CD33"]] + raw[, mk2["CD11c"]] > clr[, "CD56"] + raw[, mk2["CD335"]] + clr[, "CD94"] - 1, "multi_myeloid", "multi_nk")
conc <- cbind(as.data.frame.matrix(table(rna_ct2 = ob$ct2, protein = prot_class)[c("cM", "NK", "ncM", "T_Tox", "T4_Naive"), ]),
              as.data.frame.matrix(table(rna_ct2 = ob$ct2, multi)[c("cM", "NK", "ncM", "T_Tox", "T4_Naive"), ]))
conc$rna_ct2 <- rownames(conc); conc$adt_matched_cells <- A$adt_matched
wr(conc, "citeseq_pool0_annotation_concordance")
pa <- do.call(rbind, lapply(c("cM", "NK"), function(ct) {
  k <- ob$ct2 == ct & ob$cond != "0"
  ag <- stats::aggregate(clr[k, mk], list(donor = ob$exp_id[k], cond = ob$cond[k]), mean)
  ag$cells <- as.vector(table(paste(ob$exp_id[k], ob$cond[k]))[paste(ag$donor, ag$cond)])
  ag <- ag[ag$cells >= 5, ]
  data.frame(ct2 = ct, stats::aggregate(ag[, names(mk)], list(cond = ag$cond), mean), donors = as.vector(table(ag$cond)))
}))
wr(pa, "citeseq_pool0_protein_by_condition")

LED <- data.frame(
  result = c("IFN-beta theta panel", "theta 95% CI lower", "theta 95% CI upper", "donors positive", "log2 V mono", "log2 V nk", "V fold mono", "V fold nk", "Pitman-Morgan p mono", "Pitman-Morgan p nk", "slope S~B mono", "slope S~B nk", "IFN-gamma Q(ifng_200)", "IFN-gamma R_mono panel", "IFN-gamma R_nk panel", "levels recomputed vs v1 (max abs diff)"),
  source = c(rep("theta.csv", 4), rep("convergence.csv", 8), "paired_gamma_vs_beta.csv", "paired_gamma_vs_beta.csv", "paired_gamma_vs_beta.csv", "levels_by_donor.csv"),
  recomputed = c(TP$theta, TP$ci_lower, TP$ci_upper, TP$n_positive, -PRIM$C[1], -PRIM$C[2], 2^PRIM$C[1], 2^PRIM$C[2], PRIM$pitman_morgan_p[1], PRIM$pitman_morgan_p[2], PRIM$slope[1], PRIM$slope[2],
                 PQ$Q[PQ$gene_set == "hallmark_ifng_200"], PQ$R_mono_gamma[PQ$gene_set == "panel_10"], PQ$R_nk_gamma[PQ$gene_set == "panel_10"], max(recomputed)))
t1 <- utils::read.csv("results/stimulated-state/gse181897/theta.csv"); t1 <- t1[t1$ligand == "IFN-beta" & t1$gene_set == "panel_10", ]
c1 <- utils::read.csv("results/stimulated-state/gse181897/convergence.csv"); c1 <- c1[c1$ligand == "IFN-beta" & c1$gene_set == "panel_10", ]
q1 <- utils::read.csv("results/stimulated-state/gse181897/paired_gamma_vs_beta.csv")
LED$reported <- c(t1$theta, t1$ci_lower, t1$ci_upper, t1$n_positive, c1$log2_V, 1 / 2^c1$log2_V, c1$pitman_morgan_p, c1$slope_S_on_B, q1$Q[q1$gene_set == "hallmark_ifng_200"], q1$R_mono_gamma[q1$gene_set == "panel_10"], q1$R_nk_gamma[q1$gene_set == "panel_10"], 0)
LED$n_donors <- c(rep(39, 12), 37, 37, 37, 39)
LED$tolerance <- 1e-8
LED$status <- ifelse(abs(LED$recomputed - LED$reported) <= pmax(LED$tolerance, 1e-6 * abs(LED$reported)), "verified", "MISMATCH")
LED$note <- "independent re-implementation from all-condition cache (normalised on C+B+G, union of donor sets, as v1)"
wr(LED, "verification_ledger")
print(LED[, c("result", "recomputed", "reported", "status")])
print(PRIM[, c("lineage", "C", "C_lower", "C_upper", "C_signal", "C_signal_lower", "C_signal_upper", "reliability_B", "reliability_S", "C_pool_adjusted", "slope", "slope_disattenuated")])
print(TP); print(grid); print(TH); print(SIM[, 1:6]); print(CTRL[, c("lineage", "family", "observed_C", "ctrl_median", "ctrl_q95", "percentile_observed")])
print(XC[XC$gene_set %in% c("panel_10", "tnfa_nfkb", "ifng_only", "inflammatory_response"), c("ligand", "gene_set", "lineage", "n", "mean_R", "C", "C_signal", "slope")])
print(gfit); print(PQ); print(DBS); print(pa); print(conc)
