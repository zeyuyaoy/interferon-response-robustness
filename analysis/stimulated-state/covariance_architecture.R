source("analysis/stimulated-state/utils_gse181897.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "results/stimulated-state/extensions"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
RNGkind("L'Ecuyer-CMRG"); CORES <- 10L; NB <- 2000L

NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
DR <- eligible(10, c("C", "B", "R")); NZR <- norm_set(DR, c("C", "B", "R"))
PANEL <- intersect(CORE, rownames(NZB$Y))
keepB <- Reduce(intersect, NZB$keep)
HIFNA <- intersect(setdiff(IFNA, CORE), keepB)
HALL <- utils::read.delim("analysis/inputs/hallmark_all.tsv")
HALL <- HALL[!HALL$gs_name %in% c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"), ]
NONPRAW <- lapply(split(HALL$gene_symbol, HALL$gs_name), setdiff, IFNALL)

offm <- function(R) mean(R[upper.tri(R)])
Vf <- function(d, R) sum(outer(d, d) * R) / length(d)^2
dr <- function(S) { v <- diag(S); if (any(!is.finite(v)) || any(v <= 0)) return(NULL); d <- sqrt(v); R <- S / outer(d, d)
  if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) < -1e-8) return(NULL); list(d = d, R = R) }
arch <- function(SC, SS) {
  a <- dr(SC); b <- dr(SS); if (is.null(a) || is.null(b)) return(c(delta = NA, delta_D = NA, delta_R = NA, share_R = NA, reorg = NA, struct_cor = NA, mean_r_C = NA, mean_r_S = NA))
  VCC <- Vf(a$d, a$R); VSS <- Vf(b$d, b$R); VSC <- Vf(b$d, a$R); VCS <- Vf(a$d, b$R)
  dD <- (log2(VCC / VSC) + log2(VCS / VSS)) / 2; dR <- (log2(VCC / VCS) + log2(VSC / VSS)) / 2
  RU <- diag(nrow(a$R)) + (offm(b$R) / offm(a$R)) * (a$R - diag(nrow(a$R)))
  c(delta = log2(VCC / VSS), delta_D = dD, delta_R = dR, share_R = dR / (dD + dR), reorg = log2(Vf(b$d, RU) / VSS),
    struct_cor = stats::cor(a$R[upper.tri(a$R)], b$R[upper.tri(b$R)]), mean_r_C = offm(a$R), mean_r_S = offm(b$R))
}
tot <- function(Y, g, pC, pS) arch(stats::cov(t(Y[g, pC, drop = FALSE])), stats::cov(t(Y[g, pS, drop = FALSE])))
sig <- function(nz, g, p) { c12 <- stats::cov(t(nz$H1[g, p, drop = FALSE]), t(nz$H2[g, p, drop = FALSE])); (c12 + t(c12)) / 2 }
noi <- function(nz, g, pC, pS) arch(sig(nz, g, pC), sig(nz, g, pS))

classify <- function(ob, bs) {
  dR <- bs["delta_R", ]; dD <- bs["delta_D", ]; ok <- is.finite(dR) & is.finite(dD)
  if (!is.finite(ob[["delta"]]) || qs(bs["delta", ])[1] <= 0) return("not identified")
  if (ob[["share_R"]] > 0.5 && qs(dR)[1] > 0 && mean(dR[ok] > dD[ok]) >= 0.95) return("correlation-dominated")
  if (ob[["share_R"]] < 0.5 && qs(dD)[1] > 0 && mean(dD[ok] > dR[ok]) >= 0.95) return("marginal-dominated")
  "mixed"
}
SETS <- list(list(st = "B", nz = NZB, d = D10), list(st = "R", nz = NZR, d = DR))
MAIN <- list(); BOOT <- list(); COMP <- list()
for (s in SETS) for (L in c("mono", "nk")) for (pr in list(list(nm = "panel_10", g = PANEL), list(nm = "hallmark_ifna_minus_panel", g = HIFNA))) {
  pC <- prof(s$d, L, "C"); pS <- prof(s$d, L, s$st); n <- length(pC)
  bs_ix <- { set.seed(SEED); lapply(seq_len(NB), function(b) sample.int(n, n, TRUE)) }
  for (mode in c("total", "noise_corrected")) {
    f <- if (mode == "total") function(i) tot(s$nz$Y, pr$g, pC[i], pS[i]) else function(i) noi(s$nz, pr$g, pC[i], pS[i])
    ob <- f(seq_len(n)); bs <- do.call(cbind, mclapply(bs_ix, f, mc.cores = CORES))
    und <- mean(!is.finite(bs["delta", ]))
    cls <- if (mode == "noise_corrected" && und > 0.2) "not identified (undefined > 20%)" else classify(ob, bs)
    MAIN[[length(MAIN) + 1]] <- data.frame(stim = s$st, lineage = L, programme = pr$nm, mode = mode, n = n, genes = length(pr$g), t(ob),
      delta_lo = qs(bs["delta", ])[1], delta_hi = qs(bs["delta", ])[2], delta_D_lo = qs(bs["delta_D", ])[1], delta_D_hi = qs(bs["delta_D", ])[2],
      delta_R_lo = qs(bs["delta_R", ])[1], delta_R_hi = qs(bs["delta_R", ])[2], reorg_lo = qs(bs["reorg", ])[1], reorg_hi = qs(bs["reorg", ])[2],
      struct_cor_lo = qs(bs["struct_cor", ])[1], struct_cor_hi = qs(bs["struct_cor", ])[2], p_R_gt_D = mean(bs["delta_R", ] > bs["delta_D", ], na.rm = TRUE),
      undefined_frac = und, class = cls, reorganisation = if (is.finite(ob[["reorg"]]) && (qs(bs["reorg", ])[1] > 0 || qs(bs["reorg", ])[2] < 0)) "selective" else "consistent with uniform weakening")
  }
}
for (s in SETS) for (L in c("mono", "nk")) {
  pC <- prof(s$d, L, "C"); pS <- prof(s$d, L, s$st)
  kp <- Reduce(intersect, s$nz$keep); NP <- Filter(function(g) length(g) >= 10, lapply(NONPRAW, intersect, kp))
  for (nm in names(NP)) { g <- NP[[nm]]; set.seed(SEED)
    r <- replicate(200, tot(s$nz$Y, sample(g, 10), pC, pS))
    COMP[[length(COMP) + 1]] <- data.frame(stim = s$st, lineage = L, programme = nm, t(apply(r, 1, stats::median, na.rm = TRUE))) }
}
M1 <- do.call(rbind, MAIN); C1 <- do.call(rbind, COMP)
pct <- do.call(rbind, lapply(split(M1[M1$mode == "total" & M1$programme == "panel_10", ], ~ stim + lineage, drop = TRUE), function(x) {
  cc <- C1[C1$stim == x$stim & C1$lineage == x$lineage, ]
  data.frame(stim = x$stim, lineage = x$lineage, panel_delta = x$delta, panel_delta_R = x$delta_R, panel_share_R = x$share_R,
             coherent_median_delta = stats::median(cc$delta), coherent_median_delta_R = stats::median(cc$delta_R), coherent_median_share_R = stats::median(cc$share_R),
             pct_delta = mean(cc$delta < x$delta), pct_delta_R = mean(cc$delta_R < x$delta_R), pct_share_R = mean(cc$share_R < x$share_R), programmes = nrow(cc))
}))

PB <- readRDS("cache/stimulated_state/pseudobulks.rds"); XC <- list()
for (sp in list(list(nm = "GSE96583", c0 = "ctrl", c1 = "stim"), list(nm = "HIRISA_separated", c0 = "ctrl", c1 = "stim"), list(nm = "HCD", c0 = "PBS", c1 = "IFN-beta"))) {
  x <- PB[[sp$nm]]; cnt <- x$pb$counts; rownames(cnt) <- x$sym; cnt <- cnt[!duplicated(rownames(cnt)) & !is.na(rownames(cnt)), ]
  j <- x$pb$meta$cond %in% c(sp$c0, sp$c1); pb <- list(counts = cnt[, j], meta = x$pb$meta[j, ]); pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  nz <- logcpm_by_lineage(pb, 2)
  for (L in c("mono", "nk")) {
    g <- intersect(PANEL, intersect(nz$keep[[L]], rownames(nz$Y))); m <- pb$meta[pb$meta$lineage == L, ]
    d <- sort(intersect(m$donor[m$cond == sp$c0], m$donor[m$cond == sp$c1])); pC <- paste(d, L, sp$c0, sep = "|"); pS <- paste(d, L, sp$c1, sep = "|"); n <- length(d)
    ob <- tot(nz$Y, g, pC, pS); lo <- hi <- rep(NA_real_, length(ob)); names(lo) <- names(hi) <- names(ob)
    if (n >= 8) { set.seed(SEED); bs <- replicate(NB, { i <- sample.int(n, n, TRUE); tot(nz$Y, g, pC[i], pS[i]) }); lo <- apply(bs, 1, function(v) qs(v)[1]); hi <- apply(bs, 1, function(v) qs(v)[2]) }
    XC[[length(XC) + 1]] <- data.frame(cohort = sp$nm, lineage = L, donors = n, genes = length(g), t(ob), delta_R_lo = lo[["delta_R"]], delta_R_hi = hi[["delta_R"]], delta_D_lo = lo[["delta_D"]], delta_D_hi = hi[["delta_D"]])
  }
}
wr(M1, "ws1_decomposition"); wr(C1, "ws1_coherent_programmes"); wr(pct, "ws1_panel_vs_coherent"); wr(do.call(rbind, XC), "ws1_cross_cohort")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_covariance_architecture.txt"))
