suppressPackageStartupMessages(library(rhdf5))
for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R")) source(f)
F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"
OUT <- "results/stimulated-state/gse181897"
CACHE <- "cache/stimulated_state/gse181897_pseudobulk.rds"
SEED <- 20261127L
NB <- 4000
NF <- 20000
CONDS <- c(C = "ctrl", B = "IFN-beta", G = "IFN-gamma")
CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
EL <- utils::read.delim("analysis/hallmark/eligible_genes.tsv", stringsAsFactors = FALSE); EL <- EL[EL$eligible, ]
IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
wr <- function(df, name) { dir.create(OUT, recursive = TRUE, showWarnings = FALSE); utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE) }

if (!file.exists(CACHE)) {
  cats <- h5ls(F)$name[h5ls(F)$group == "/obs/__categories"]
  rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
  o <- data.frame(lapply(setNames(nm = c("cond", "ct2", "exp_id", "batch", "viability_sample")), rd))
  sel <- which(o$cond %in% names(CONDS) & o$ct2 %in% c("cM", "NK"))
  genes <- h5read(F, "var/_index")
  ip <- as.numeric(h5read(F, "X/indptr"))
  key <- factor(paste(o$exp_id[sel], c(cM = MONO, NK = NK)[o$ct2[sel]], CONDS[o$cond[sel]], sep = "|"))
  pb <- matrix(0, length(genes), nlevels(key), dimnames = list(genes, levels(key)))
  for (k in seq_along(sel)) {
    i <- sel[k]; a <- ip[i] + 1; b <- ip[i + 1]
    if (b < a) next
    ii <- h5read(F, "X/indices", index = list(a:b)) + 1
    pb[ii, key[k]] <- pb[ii, key[k]] + h5read(F, "X/data", index = list(a:b))
  }
  parts <- do.call(rbind, strsplit(colnames(pb), "|", fixed = TRUE))
  meta <- data.frame(profile = colnames(pb), donor = parts[, 1], lineage = parts[, 2], cond = parts[, 3], n_cells = as.integer(table(key)[colnames(pb)]))
  sm <- unique(data.frame(donor = o$exp_id[sel], cond = CONDS[o$cond[sel]], pool = o$batch[sel], viability = o$viability_sample[sel]))
  meta <- merge(meta, sm, by = c("donor", "cond"), sort = FALSE)[, c("profile", "donor", "lineage", "cond", "n_cells", "pool", "viability")]
  meta <- meta[match(colnames(pb), meta$profile), ]
  dir.create(dirname(CACHE), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(counts = pb, meta = meta), CACHE)
}
PB <- readRDS(CACHE)
stopifnot(identical(PB$meta$profile, colnames(PB$counts)))
ctrl_via <- with(PB$meta[PB$meta$cond == "ctrl", ], tapply(viability, donor, function(x) x[1]))

eligible <- function(min_cells, conds, via_min = 50) {
  m <- PB$meta
  ok <- tapply(m$n_cells >= min_cells, list(m$donor, paste(m$lineage, m$cond)), all)
  need <- as.vector(outer(c(MONO, NK), conds, paste))
  d <- rownames(ok)[apply(ok[, need, drop = FALSE], 1, function(x) all(!is.na(x) & x))]
  if (!is.na(via_min)) d <- d[!is.na(ctrl_via[d]) & ctrl_via[d] >= via_min]
  sort(d)
}

prep <- function(donors, conds = CONDS) {
  j <- PB$meta$donor %in% donors & PB$meta$cond %in% conds
  pb <- list(counts = PB$counts[, j], meta = PB$meta[j, ])
  pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  c(list(pb = pb), logcpm_by_lineage(pb, 2))
}

sets_for <- function(nz) {
  sym <- rownames(nz$Y); keep <- intersect(nz$keep[[MONO]], nz$keep[[NK]])
  S <- list(panel_10 = CORE, hallmark_ifna_minus_panel = EL$symbol[!EL$in_core], hallmark_ifng_200 = IFNG,
            ifng_only = setdiff(IFNG, c(IFNA, CORE)), ifna_ifng_shared = setdiff(intersect(IFNA, IFNG), CORE))
  lapply(S, function(s) if (identical(s, CORE)) intersect(s, sym) else intersect(s, keep))
}

levels_by_donor <- function(nz, rows, stim, ctrl = "ctrl") {
  m <- nz$pb$meta
  pr <- function(d, L, c) m$profile[m$donor == d & m$lineage == L & m$cond == c]
  do.call(rbind, lapply(sort(unique(m$donor)), function(d) {
    p <- list(pr(d, MONO, ctrl), pr(d, NK, ctrl), pr(d, MONO, stim), pr(d, NK, stim))
    if (any(lengths(p) != 1)) return(NULL)
    v <- sapply(p, function(q) mean(nz$Y[rows, q]))
    x <- data.frame(donor = d, B_mono = v[1], B_nk = v[2], S_mono = v[3], S_nk = v[4])
    x$R_mono <- x$S_mono - x$B_mono; x$R_nk <- x$S_nk - x$B_nk
    x$D_B <- x$B_mono - x$B_nk; x$D_S <- x$S_mono - x$S_nk; x$delta <- x$D_S - x$D_B
    x
  }))
}

sf_mc <- function(x, seed = SEED) { set.seed(seed); T <- replicate(NF, mean(x * sample(c(-1, 1), length(x), TRUE))); (1 + sum(abs(T) >= abs(mean(x)) - 1e-12)) / (NF + 1) }
pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }
ols <- function(y, x) { s <- summary(stats::lm(y ~ x))$coefficients; ci <- s[2, 1] + c(-1, 1) * stats::qt(.975, length(x) - 2) * s[2, 2]; c(slope = s[2, 1], lo = ci[1], hi = ci[2]) }

theta_row <- function(d, label) {
  ci <- ci_t(d$delta); lo <- loo(d$delta, d$donor)
  data.frame(analysis = label, n = nrow(d), theta = mean(d$delta), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(d$delta > 0),
             signflip_p_two_sided = sf_mc(d$delta), loo_min = min(lo$theta_minus), loo_max = max(lo$theta_minus),
             mean_R_mono = mean(d$R_mono), mean_R_nk = mean(d$R_nk), mean_D_B = mean(d$D_B), mean_D_S = mean(d$D_S))
}

conv_rows <- function(d, label) {
  set.seed(SEED)
  do.call(rbind, lapply(c(MONO, NK), function(L) {
    b <- d[[paste0("B_", L)]]; s <- d[[paste0("S_", L)]]; o <- ols(s, b); n <- length(b)
    bs <- replicate(NB, { i <- sample.int(n, n, TRUE); stats::var(s[i]) / stats::var(b[i]) })
    data.frame(analysis = label, lineage = L, n = n, sd_B = stats::sd(b), sd_S = stats::sd(s), mean_B = mean(b), mean_S = mean(s),
               log2_V = log2(stats::var(s) / stats::var(b)), V_boot_lower = stats::quantile(bs, .025, names = FALSE), V_boot_upper = stats::quantile(bs, .975, names = FALSE),
               pitman_morgan_p = pm_p(s, b), slope_S_on_B = o[["slope"]], slope_lower = o[["lo"]], slope_upper = o[["hi"]], cor_S_B = stats::cor(s, b))
  }))
}

D10 <- eligible(10, c("ctrl", "IFN-beta"))
D10G <- eligible(10, c("ctrl", "IFN-beta", "IFN-gamma"))
NZ <- prep(union(D10, D10G))
SETS <- sets_for(NZ)
wr(data.frame(gene_set = names(SETS), n_used = lengths(SETS), genes = sapply(SETS, paste, collapse = ";")), "gene_sets")

LV <- list()
for (lg in c("IFN-beta", "IFN-gamma")) for (gs in names(SETS)) {
  d <- levels_by_donor(NZ, SETS[[gs]], lg)
  d <- d[d$donor %in% if (lg == "IFN-beta") D10 else D10G, ]
  LV[[length(LV) + 1]] <- data.frame(ligand = lg, gene_set = gs, d)
}
LV <- do.call(rbind, LV)
wr(LV, "levels_by_donor")

TH <- do.call(rbind, lapply(split(LV, list(LV$ligand, LV$gene_set), drop = TRUE), function(z) data.frame(ligand = z$ligand[1], gene_set = z$gene_set[1], theta_row(z, "primary"))))
wr(TH, "theta")

CV <- do.call(rbind, lapply(split(LV, list(LV$ligand, LV$gene_set), drop = TRUE), function(z) data.frame(ligand = z$ligand[1], gene_set = z$gene_set[1], conv_rows(z, "primary"))))
wr(CV, "convergence")

ct <- NZ$pb$meta$cond == "ctrl" & NZ$pb$meta$donor %in% D10; st <- NZ$pb$meta$cond == "IFN-beta" & NZ$pb$meta$donor %in% D10
kk <- intersect(NZ$keep[[MONO]], NZ$keep[[NK]])
lfc <- rowMeans(NZ$Y[kk, st]) - rowMeans(NZ$Y[kk, ct]); unch <- names(lfc)[abs(lfc) < 0.2]
set.seed(SEED)
nc <- t(replicate(500, { d <- levels_by_donor(NZ, sample(unch, 10), "IFN-beta"); d <- d[d$donor %in% D10, ]
  c(mono = log2(stats::var(d$S_mono) / stats::var(d$B_mono)), nk = log2(stats::var(d$S_nk) / stats::var(d$B_nk))) }))
wr(data.frame(n_unchanged_genes = length(unch), draws = nrow(nc), median_log2_V_mono = stats::median(nc[, 1]), q05_log2_V_mono = stats::quantile(nc[, 1], .05, names = FALSE),
              median_log2_V_nk = stats::median(nc[, 2]), q05_log2_V_nk = stats::quantile(nc[, 2], .05, names = FALSE)), "negative_control_unchanged_genes")

PQ <- do.call(rbind, lapply(names(SETS), function(gs) {
  a <- LV[LV$ligand == "IFN-gamma" & LV$gene_set == gs, ]; b <- LV[LV$ligand == "IFN-beta" & LV$gene_set == gs, ]
  b <- b[match(a$donor, b$donor), ]
  stopifnot(max(abs(a$B_mono - b$B_mono)) < 1e-12)
  Q <- a$D_S - b$D_S; ci <- ci_t(Q)
  data.frame(gene_set = gs, n = length(Q), Q = mean(Q), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(Q > 0), signflip_p_two_sided = sf_mc(Q),
             delta_beta = mean(b$delta), delta_gamma = mean(a$delta), cor_Q_D_B = stats::cor(Q, a$D_B),
             R_mono_beta = mean(b$R_mono), R_mono_gamma = mean(a$R_mono), R_nk_beta = mean(b$R_nk), R_nk_gamma = mean(a$R_nk))
}))
PQ$p_holm <- stats::p.adjust(PQ$signflip_p_two_sided, "holm")
wr(PQ, "paired_gamma_vs_beta")

panel_beta <- function(donors, label) {
  nz <- prep(donors, c("ctrl", "IFN-beta")); d <- levels_by_donor(nz, intersect(CORE, rownames(nz$Y)), "IFN-beta")
  list(theta = theta_row(d, label), conv = conv_rows(d, label))
}
SENS <- list(panel_beta(D10, "two-condition normalisation (ctrl, IFN-beta), >=10 cells"),
             panel_beta(eligible(20, c("ctrl", "IFN-beta")), ">=20 cells"),
             panel_beta(eligible(5, c("ctrl", "IFN-beta")), ">=5 cells"),
             panel_beta(eligible(10, c("ctrl", "IFN-beta"), NA), ">=10 cells, no viability exclusion"))
pools <- sort(unique(PB$meta$pool))
for (p in pools) {
  drop <- unique(PB$meta$donor[PB$meta$pool == p & PB$meta$cond %in% c("ctrl", "IFN-beta")])
  SENS[[length(SENS) + 1]] <- panel_beta(setdiff(D10, drop), paste("leave out pool", p))
}
wr(do.call(rbind, lapply(SENS, `[[`, "theta")), "sensitivity_theta")
wr(do.call(rbind, lapply(SENS, `[[`, "conv")), "sensitivity_convergence")

CHK <- data.frame(check = c("donors >=10 cells ctrl+IFN-beta, viability >=50", "donors >=10 cells ctrl+IFN-beta+IFN-gamma, viability >=50", "donors excluded by viability (>=10 cells ctrl+IFN-beta)",
                            "median cells per mono profile", "median cells per NK profile", "median NK library size (UMI)", "OLS identity max error"),
                  value = c(length(D10), length(D10G), length(setdiff(eligible(10, c("ctrl", "IFN-beta"), NA), D10)),
                            stats::median(NZ$pb$meta$n_cells[NZ$pb$meta$lineage == MONO]), stats::median(NZ$pb$meta$n_cells[NZ$pb$meta$lineage == NK]),
                            stats::median(colSums(NZ$pb$counts)[NZ$pb$meta$lineage == NK]), NA))
z <- LV[LV$ligand == "IFN-beta" & LV$gene_set == "panel_10", ]
CHK$value[7] <- abs((stats::coef(stats::lm(delta ~ D_B, z))[2]) - (stats::coef(stats::lm(D_S ~ D_B, z))[2] - 1))
wr(CHK, "checks")
print(TH[TH$gene_set %in% c("panel_10", "hallmark_ifna_minus_panel"), c("ligand", "gene_set", "n", "theta", "ci_lower", "ci_upper", "n_positive", "signflip_p_two_sided")])
print(CV[CV$gene_set == "panel_10", c("ligand", "lineage", "n", "sd_B", "sd_S", "log2_V", "pitman_morgan_p", "slope_S_on_B", "slope_lower", "slope_upper")])
print(PQ[, c("gene_set", "n", "Q", "ci_lower", "ci_upper", "n_positive", "p_holm", "delta_beta", "delta_gamma", "cor_Q_D_B")])
print(do.call(rbind, lapply(SENS, `[[`, "theta"))[, c("analysis", "n", "theta", "ci_lower", "ci_upper")])
print(CHK)
