source("analysis/shared/utils_pipeline.R")
OUT <- "results/stimulated-state/gse85176"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
SEED <- 20261127L; NB <- 4000L
qs <- function(x, p = c(.025, .975)) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }

fs <- list.files("cache/gse85176/rcc", pattern = "_raw\\.txt\\.gz$", full.names = TRUE)
rd1 <- function(f) { x <- utils::read.csv(gzfile(f), check.names = FALSE); setNames(x[[2]], x[[1]]) }
L <- lapply(fs, rd1)
genes <- Reduce(intersect, lapply(L, names))
RAW <- sapply(L, function(v) v[genes])
mx <- readLines(gzfile("cache/gse85176/raw/GSE85176_series_matrix.txt.gz"))
field <- function(tag) { l <- mx[startsWith(mx, tag)]; lapply(l, function(z) gsub('"', "", strsplit(z, "\t")[[1]][-1])) }
gsm <- field("!Sample_geo_accession")[[1]]; ch <- field("!Sample_characteristics_ch1")
getc <- function(key) { k <- which(sapply(ch, function(z) startsWith(z[1], key))); sub(paste0("^", key, ": "), "", ch[[k]]) }
meta <- data.frame(gsm = gsm, donor = getc("donor id"), stim = getc("stimulus id"), age = getc("age"), sex = getc("gender"))
colnames(RAW) <- sub("_.*$", "", basename(fs))
meta <- meta[match(colnames(RAW), meta$gsm), ]
stopifnot(!anyNA(meta$gsm), all(mapply(grepl, paste0("_", meta$stim, "_raw"), basename(fs), fixed = TRUE)))

CONDS <- c(Null = "Null", B = "IFN-B", R = "r848", G = "IFN-G")
keep <- meta$stim %in% CONDS
RAW <- RAW[, keep]; meta <- meta[keep, ]
donors <- sort(Reduce(intersect, lapply(CONDS, function(s) meta$donor[meta$stim == s])))
pos <- grep("^POS_", genes, value = TRUE); neg <- grep("^NEG_", genes, value = TRUE); HK <- c("RPL19", "TBP", "POLR2A", "HPRT1")
endo <- setdiff(genes, c(pos, neg))
gm <- function(x) exp(mean(log(pmax(x, 1))))
pf <- apply(RAW[pos, ], 2, gm); pf <- pf / mean(pf)
hk1 <- apply(RAW[HK, ] / rep(pf, each = length(HK)), 2, gm); hkf <- hk1 / mean(hk1)
SF <- pf * hkf
hk2 <- apply(RAW[HK, ], 2, gm); SF2 <- hk2 / mean(hk2)
Y <- log2(t(t(RAW[endo, ]) / SF) + 1); Y2 <- log2(t(t(RAW[endo, ]) / SF2) + 1)
col <- function(d, s) match(paste(d, s), paste(meta$donor, meta$stim))

IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
nullmed <- apply(RAW[endo, col(donors, "Null")] / rep(SF[col(donors, "Null")], each = length(endo)), 1, stats::median)
low <- names(nullmed)[nullmed < 20]
prim <- setdiff(intersect(IFNA, endo), low)
PROGS <- list(primary = prim, S1_minus_GAS = setdiff(prim, c("IRF1", "CXCL10", "CXCL11")), S2_type_I_specific = setdiff(prim, IFNG), S3_MX1 = intersect("MX1", prim))
wr(data.frame(programme = names(PROGS), n_genes = lengths(PROGS), genes = sapply(PROGS, paste, collapse = ";"),
              dropped_low_null = paste(intersect(intersect(IFNA, endo), low), collapse = ";")), "gene_sets")
wr(data.frame(item = c("samples read", "donors with Null, IFN-B, r848, IFN-G", "endogenous genes", "Hallmark IFN-alpha on codeset", "dropped low in Null"),
              value = c(length(fs), length(donors), length(endo), length(intersect(IFNA, endo)), length(intersect(intersect(IFNA, endo), low)))), "inputs")

score <- function(Yx, g, s) colMeans(Yx[g, col(donors, s), drop = FALSE])
set.seed(SEED)
CONV <- do.call(rbind, lapply(names(PROGS), function(p) do.call(rbind, lapply(c("normalisation_primary", "hk_only"), function(nv) {
  Yx <- if (nv == "hk_only") Y2 else Y; g <- PROGS[[p]]; b <- score(Yx, g, "Null")
  do.call(rbind, lapply(c("B", "R", "G"), function(k) {
    s <- score(Yx, g, CONDS[[k]]); n <- length(b)
    bs <- replicate(NB, { i <- sample.int(n, n, TRUE); log2(stats::var(b[i]) / stats::var(s[i])) })
    data.frame(programme = p, normalisation = nv, stim = k, n = n, n_genes = length(g), mean_null = mean(b), mean_stim = mean(s), mean_induction = mean(s - b),
               var_null = stats::var(b), var_stim = stats::var(s), C = log2(stats::var(b) / stats::var(s)), C_lo = qs(bs)[1], C_hi = qs(bs)[2],
               pitman_morgan_p = if (stats::var(s) > 0) pm_p(b, s) else NA, slope_S_on_B = if (length(g) && stats::var(b) > 0) stats::coef(stats::lm(s ~ b))[2] else NA)
  }))
}))))
wr(CONV, "convergence")

set.seed(SEED)
PH5 <- do.call(rbind, lapply(names(PROGS), function(p) {
  g <- PROGS[[p]]; b <- score(Y, g, "Null"); sb <- score(Y, g, "IFN-B"); sr <- score(Y, g, "r848"); n <- length(b)
  d <- sr - sb; ci <- stats::t.test(d)$conf.int
  tost <- max(stats::t.test(d, mu = -0.5, alternative = "greater")$p.value, stats::t.test(d, mu = 0.5, alternative = "less")$p.value)
  bs <- replicate(NB, { i <- sample.int(n, n, TRUE); log2(stats::var(sr[i]) / stats::var(sb[i])) })
  data.frame(programme = p, n = n, mean_S_beta = mean(sb), mean_S_R848 = mean(sr), diff_R_minus_beta = mean(d), diff_lo = ci[1], diff_hi = ci[2], tost_p = tost,
             L = log2(stats::var(sr) / stats::var(sb)), L_lo = qs(bs)[1], L_hi = qs(bs)[2], identity_gap = log2(stats::var(sr) / stats::var(sb)) - (log2(stats::var(b) / stats::var(sb)) - log2(stats::var(b) / stats::var(sr))),
             pitman_morgan_p_R_vs_beta = pm_p(sb, sr), cor_S_R_S_beta = stats::cor(sr, sb))
}))
wr(PH5, "r848_vs_ifnb")

nonifn <- setdiff(endo, c(IFNA, IFNG, low, HK))
mB <- rowMeans(Y[, col(donors, "Null")])
decomp <- function(g, s) { X <- t(Y[g, col(donors, s), drop = FALSE]); S <- stats::cov(X); m <- length(g); c(var_programme = sum(S) / m^2, genewise_term = sum(diag(S)) / m^2, covariance_term = (sum(S) - sum(diag(S))) / m^2, mean_pairwise_cor = mean(stats::cor(X)[upper.tri(S)])) }
set.seed(SEED)
pick <- lapply(prim, function(x) { c <- nonifn[abs(mB[nonifn] - mB[x]) <= 0.25]; if (length(c) < 3) c <- nonifn[abs(mB[nonifn] - mB[x]) <= 0.5]; if (length(c) < 3) c <- nonifn[order(abs(mB[nonifn] - mB[x]))[1:3]]; c })
DR <- t(replicate(2000, { gg <- unique(vapply(pick, function(p) p[sample.int(length(p), 1)], "")); c(Null = decomp(gg, "Null"), B = decomp(gg, "IFN-B"), R = decomp(gg, "r848")) }))
OB <- c(Null = decomp(prim, "Null"), B = decomp(prim, "IFN-B"), R = decomp(prim, "r848"))
wr(data.frame(quantity = names(OB), observed = OB, random_median = apply(DR, 2, stats::median), percentile = colMeans(t(t(DR) < OB)), fold_over_random = OB / apply(DR, 2, stats::median),
              min_candidates = min(lengths(pick))), "decomposition_vs_random")

set.seed(SEED)
E2 <- do.call(rbind, lapply(c("B", "R"), function(k) {
  g <- prim; cN <- RAW[g, col(donors, "Null")]; cS <- RAW[g, col(donors, CONDS[[k]])]
  sN <- SF[col(donors, "Null")]; sS <- SF[col(donors, CONDS[[k]])]
  q <- pmin(1, apply(t(t(cN) / sN), 1, stats::median) * mean(sS) / apply(cS, 1, stats::median))
  b <- colMeans(log2(t(t(cN + 0.5) / sN)))
  r <- replicate(20, { z <- matrix(stats::rbinom(length(cS), cS, q), nrow(cS)); log2(stats::var(b) / stats::var(colMeans(log2((z + 0.5) / (q * rep(sS, each = nrow(z))))))) })
  data.frame(stim = k, n_genes = length(g), median_q = stats::median(q), C_unthinned = log2(stats::var(b) / stats::var(colMeans(log2(t(t(cS + 0.5) / sS))))), C_E2_median = stats::median(r), C_E2_lo = min(r), C_E2_hi = max(r))
}))
wr(E2, "information_matched")

sec <- c("IFNA2", "IFNB1", "IFNG", "IL12B"); sec <- intersect(sec, endo)
SECT <- do.call(rbind, lapply(c("r848", "IFN-B"), function(s) do.call(rbind, lapply(sec, function(x) {
  t <- suppressWarnings(stats::cor.test(score(Y, prim, s), Y[x, col(donors, s)], method = "spearman"))
  data.frame(stim = s, transcript = x, median_log2 = stats::median(Y[x, col(donors, s)]), median_raw = stats::median(RAW[x, col(donors, s)]), rho = unname(t$estimate), p = t$p.value)
}))))
SECT$p_BH <- stats::p.adjust(SECT$p, "BH")
wr(SECT, "secondary_signalling")
wr(data.frame(donor = donors, null = score(Y, prim, "Null"), ifnb = score(Y, prim, "IFN-B"), r848 = score(Y, prim, "r848"), ifng = score(Y, prim, "IFN-G")), "levels_by_donor")
print(CONV[CONV$normalisation == "normalisation_primary", ]); print(PH5); print(E2); print(SECT)
GL <- do.call(rbind, lapply(prim, function(g) { b <- Y[g, col(donors, "Null")]; sb <- Y[g, col(donors, "IFN-B")]; sr <- Y[g, col(donors, "r848")]
  data.frame(gene = g, induction_beta = mean(sb - b), induction_R848 = mean(sr - b), C_beta = log2(stats::var(b) / stats::var(sb)), C_R848 = log2(stats::var(b) / stats::var(sr)), L = log2(stats::var(sr) / stats::var(sb))) }))
GL$post_hoc_strongly_induced <- GL$induction_beta >= 2
wr(GL, "gene_level_post_hoc")
print(GL[order(-GL$induction_beta), ])
