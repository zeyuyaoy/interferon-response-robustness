source("analysis/stimulated-state/utils_state.R")
OUT <- "results/stimulated-state/normalisation"
HK <- c("ACTB", "PPIA", "TBP", "HPRT1", "PGK1", "GUSB", "YWHAZ", "SDHA", "HMBS", "POLR2A")
CTX <- list(list(id = "GSE96583", nm = "GSE96583", conds = c("ctrl", "stim")),
            list(id = "HIRISA_separated", nm = "HIRISA_separated", conds = c("ctrl", "stim")),
            list(id = "GSE226572_4h", nm = "GSE226572", conds = c("0h", "4h", "24h"), ctrl = "0h", stim = "4h"),
            list(id = "GSE226572_24h", nm = "GSE226572", conds = c("0h", "4h", "24h"), ctrl = "0h", stim = "24h"),
            list(id = "HCD", nm = "HCD", conds = c("PBS", "IFN-beta")))

gm_ratio <- function(x) { x <- x[rowSums(x == 0) == 0, , drop = FALSE]; lg <- log(x); sf <- exp(apply(lg - rowMeans(lg), 2, stats::median)); sf }
nf_methods <- function(cnt, meta) {
  lib <- colSums(cnt); out <- list()
  pl <- stats::setNames(numeric(ncol(cnt)), colnames(cnt))
  for (L in c(MONO, NK)) { j <- meta$lineage == L; g <- factor(meta$cond[j])
    k <- edgeR::filterByExpr(edgeR::DGEList(cnt[, j], lib.size = lib[j], group = g), group = g)
    pl[j] <- edgeR::normLibSizes(cnt[k, j, drop = FALSE], lib.size = lib[j], method = "TMM") }
  out$tmm_per_lineage <- pl
  gj <- factor(paste(meta$lineage, meta$cond)); kj <- edgeR::filterByExpr(edgeR::DGEList(cnt, lib.size = lib, group = gj), group = gj)
  out$tmm_joint <- stats::setNames(edgeR::normLibSizes(cnt[kj, ], lib.size = lib, method = "TMM"), colnames(cnt))
  hk <- rows_hk; sf <- gm_ratio(cnt[hk, , drop = FALSE]); nf <- sf / lib; out$reference_genes <- nf / exp(mean(log(nf)))
  out$raw_cpm <- stats::setNames(rep(1, ncol(cnt)), colnames(cnt))
  out
}
logy <- function(cnt, meta, nf) {
  lib <- colSums(cnt); Y <- matrix(NA, nrow(cnt), ncol(cnt), dimnames = dimnames(cnt))
  for (L in c(MONO, NK)) { j <- meta$lineage == L; y <- edgeR::DGEList(cnt[, j], lib.size = lib[j]); y$samples$norm.factors <- nf[j]
    Y[, j] <- edgeR::cpm(y, log = TRUE, prior.count = 2) }
  Y
}

TH <- list(); NF <- list(); CMP <- list()
for (cx in CTX) {
  pb <- subset_pb(P[[cx$nm]]$pb, cx$conds); cnt <- pb$counts; meta <- pb$meta
  cs <- if (is.null(cx$stim)) cx$conds[2] else cx$stim; meta$cond <- ifelse(meta$cond == cx$conds[1], "ctrl", ifelse(meta$cond == cs, "stim", "other")); meta$profile <- colnames(cnt)
  rows_hk <- rows_of(cx$nm, HK)
  M <- nf_methods(cnt, meta)
  lib <- colSums(cnt)
  for (mt in names(M)) {
    Y <- logy(cnt, meta, M[[mt]])
    for (gs in c("panel_10", "h88")) {
      rows <- if (gs == "panel_10") rows_of(cx$nm, CORE) else rows_of(cx$nm, NULL, "h88")
      d <- add_derived(levels_by_donor(Y, meta, rows, "ctrl", "stim")); ci <- ci_t(d$delta)
      ln <- stats::setNames(log2(M[[mt]]), colnames(cnt)); l0 <- function(dd, L, c) ln[meta$profile[meta$donor == dd & meta$lineage == L & meta$cond == c]]
      off <- sapply(d$donor, function(dd) (l0(dd, MONO, "stim") - l0(dd, MONO, "ctrl")) - (l0(dd, NK, "stim") - l0(dd, NK, "ctrl")))
      TH[[length(TH) + 1]] <- data.frame(context = cx$id, method = mt, gene_set = gs, n = nrow(d), theta = mean(d$delta), ci_lower = ci[1], ci_upper = ci[2],
                                         n_positive = sum(d$delta > 0), mean_D_B = mean(d$D_B), mean_D_S = mean(d$D_S), offset_did = mean(off))
    }
    NF[[length(NF) + 1]] <- data.frame(context = cx$id, method = mt, meta[, c("donor", "lineage", "cond")], lib_size = lib, norm_factor = M[[mt]],
                                       log2_eff_lib = log2(lib * M[[mt]]))
  }
  fr <- t(t(cnt) / lib)
  CMP[[length(CMP) + 1]] <- data.frame(context = cx$id, meta[, c("donor", "lineage", "cond")], lib_size = lib,
                                       panel_fraction = colSums(fr[rows_of(cx$nm, CORE), , drop = FALSE]), hk_fraction = colSums(fr[rows_hk, , drop = FALSE]),
                                       top100_fraction = apply(fr, 2, function(v) sum(sort(v, decreasing = TRUE)[1:100])))
}
TH <- do.call(rbind, TH); NF <- do.call(rbind, NF); CMP <- do.call(rbind, CMP)
raw <- TH[TH$method == "raw_cpm", c("context", "gene_set", "theta")]
TH <- merge(TH, raw, by = c("context", "gene_set"), suffixes = c("", "_raw"))
TH$theta_minus_raw <- TH$theta - TH$theta_raw; TH$predicted_from_offsets <- -TH$offset_did
TH$prior_nonadditivity <- TH$theta_minus_raw - TH$predicted_from_offsets
wr(TH[order(TH$gene_set, TH$context, TH$method), ], OUT, "theta_by_normalisation")
wr(NF, OUT, "normalisation_factors"); wr(CMP, OUT, "library_composition")
NS <- do.call(rbind, lapply(split(NF, list(NF$context, NF$method, NF$lineage, NF$cond), drop = TRUE), function(z)
  data.frame(z[1, c("context", "method", "lineage", "cond")], mean_log2_nf = mean(log2(z$norm_factor)), sd_log2_nf = stats::sd(log2(z$norm_factor)))))
wr(NS, OUT, "normalisation_factor_summary")
canon <- TH[TH$method == "tmm_per_lineage" & TH$gene_set == "panel_10", ]
stopifnot(abs(canon$theta[canon$context == "GSE96583"] - 1.834366) < 1e-5, abs(canon$theta[canon$context == "HIRISA_separated"] + 4.608804) < 1e-5,
          abs(canon$theta[canon$context == "GSE226572_4h"] + 0.173377) < 1e-5, abs(canon$theta[canon$context == "GSE226572_24h"] - 0.381745) < 1e-5)

set.seed(SEED)
G <- 4000; NP <- 10; NHK <- 10; ND <- 12
a0 <- stats::rnorm(G, 3, 2); lin_shift <- ifelse(stats::runif(G) < .3, stats::rnorm(G, 0, 1.5), 0)
panel <- seq_len(NP); hk <- NP + seq_len(NHK); lin_shift[hk] <- 0
SCN <- list(
  panel_only = list(),
  broad_mono_programme = list(broad = 0.3, broad_lfc = 1),
  lineage_total_rna = list(nk_total = -1),
  stim_total_rna_mono = list(mono_total_stim = 0.585),
  nk_shallow_libraries = list(nk_depth = 0.1))
sim_scn <- function(s) {
  ip <- c(mono = 3, nk = 2); broad <- if (is.null(s$broad)) integer() else setdiff(seq_len(round(s$broad * G)) + NP + NHK, panel)
  absl <- function(L, c, d) {
    v <- a0 + (if (L == NK) lin_shift else 0) + d
    if (c == "stim") { v[panel] <- v[panel] + ip[[L]]; if (L == MONO && length(broad)) v[broad] <- v[broad] + s$broad_lfc
      if (L == MONO && !is.null(s$mono_total_stim)) v <- v + s$mono_total_stim }
    if (L == NK && !is.null(s$nk_total)) v <- v + s$nk_total
    v
  }
  prof <- list(); meta <- list(); truth <- list()
  for (d in seq_len(ND)) { dn <- stats::rnorm(G, 0, .15)
    A <- list(); for (L in c(MONO, NK)) for (c in c("ctrl", "stim")) A[[paste(L, c)]] <- absl(L, c, dn)
    for (k in names(A)) { L <- strsplit(k, " ")[[1]][1]; c <- strsplit(k, " ")[[1]][2]
      p <- 2^A[[k]]; p <- p / sum(p); lib <- 2e6 * (if (L == NK && !is.null(s$nk_depth)) s$nk_depth else 1) * stats::runif(1, .5, 2)
      prof[[length(prof) + 1]] <- stats::rnbinom(G, size = 100, mu = p * lib); meta[[length(meta) + 1]] <- data.frame(donor = sprintf("D%02d", d), lineage = L, cond = c) }
    rel <- lapply(A, function(v) log2(2^v / sum(2^v))); unch <- setdiff(seq_len(G), c(panel, broad))
    refn <- lapply(A, function(v) v - stats::median(v[unch]))
    did <- function(z) mean((z[["mono stim"]][panel] - z[["mono ctrl"]][panel]) - (z[["nk stim"]][panel] - z[["nk ctrl"]][panel]))
    truth[[d]] <- c(absolute_per_cell = did(A), relative_transcriptome = did(rel), relative_to_unchanged_genes = did(refn)) }
  cnt <- do.call(cbind, prof); meta <- do.call(rbind, meta); meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
  rownames(cnt) <- paste0("g", seq_len(G)); colnames(cnt) <- meta$profile
  list(cnt = cnt, meta = meta, truth = colMeans(do.call(rbind, truth)))
}
SIM <- list()
for (sn in names(SCN)) for (r in 1:20) {
  z <- sim_scn(SCN[[sn]]); rows_hk <- rownames(z$cnt)[hk]
  M <- nf_methods(z$cnt, z$meta)
  for (mt in names(M)) {
    d <- add_derived(levels_by_donor(logy(z$cnt, z$meta, M[[mt]]), z$meta, rownames(z$cnt)[panel], "ctrl", "stim"))
    SIM[[length(SIM) + 1]] <- data.frame(scenario = sn, rep = r, method = mt, theta = mean(d$delta), t(z$truth))
  }
}
SIM <- do.call(rbind, SIM)
SS <- do.call(rbind, lapply(split(SIM, list(SIM$scenario, SIM$method), drop = TRUE), function(z) data.frame(
  scenario = z$scenario[1], method = z$method[1], theta = mean(z$theta), truth_absolute = mean(z$absolute_per_cell), truth_relative = mean(z$relative_transcriptome),
  truth_unchanged_reference = mean(z$relative_to_unchanged_genes), bias_vs_absolute = mean(z$theta - z$absolute_per_cell),
  bias_vs_relative = mean(z$theta - z$relative_transcriptome), bias_vs_unchanged_reference = mean(z$theta - z$relative_to_unchanged_genes))))
wr(SIM, OUT, "simulation_draws"); wr(SS[order(SS$scenario, SS$method), ], OUT, "simulation_summary")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
print(TH[TH$gene_set == "panel_10", c("context", "method", "theta", "ci_lower", "ci_upper", "n_positive", "theta_minus_raw", "predicted_from_offsets")], digits = 3)
print(SS[order(SS$scenario, SS$method), ], digits = 2)
