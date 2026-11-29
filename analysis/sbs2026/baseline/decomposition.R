for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "results/sbs2026/baseline"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261126; N_REF <- 1000; K_REF <- 50; TOL <- 1e-9
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
chk <- list()
add <- function(check, pass, value = NA) chk[[length(chk) + 1]] <<- data.frame(check = check, pass = isTRUE(pass), value = as.character(value))

core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv"); cand <- cand[cand$set == "core", ]
el <- utils::read.delim("analysis/hallmark/eligible_genes.tsv", stringsAsFactors = FALSE); el <- el[el$eligible, ]
ifna <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); ifng <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
IFN_LINKED <- unique(c(core, ifna, ifng))
SIG <- c("IFNAR1", "IFNAR2", "JAK1", "TYK2", "STAT1", "STAT2", "IRF9", "USP18", "SOCS1", "SOCS3")
HK <- c("ACTB", "PPIA", "TBP", "HPRT1", "PGK1", "GUSB", "YWHAZ", "SDHA", "HMBS", "POLR2A")
MSH <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
MS <- c(tnfa_nfkb = "HALLMARK_TNFA_SIGNALING_VIA_NFKB", inflammatory = "HALLMARK_INFLAMMATORY_RESPONSE",
        upr = "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", hypoxia = "HALLMARK_HYPOXIA", uv_up = "HALLMARK_UV_RESPONSE_UP")
SETS2 <- c(list(panel_10 = core, hallmark_ifna_minus_panel_88 = el$symbol[!el$in_core], hallmark_ifng_200 = ifng,
                hallmark_ifng_minus_ifna = setdiff(ifng, c(ifna, core)), housekeeping_10 = HK),
           lapply(MS, function(s) setdiff(unique(MSH$gene_symbol[MSH$gs_name == s]), IFN_LINKED)))

sym_rows <- function(symbols, feat) { m <- map_genes(symbols, feat$name, feat$id); stats::setNames(m$row[m$status == "mapped"], m$gene[m$status == "mapped"]) }

C <- list()
sce <- load_kang("cache/Kang18_8vs8.Rda")
cd <- as.data.frame(SummarizedExperiment::colData(sce)); cnt <- SingleCellExperiment::counts(sce)
lin <- c("CD14+ Monocytes" = MONO, "NK cells" = NK)[as.character(cd$cell)]
keep <- as.character(cd$multiplets) %in% "singlet" & !is.na(cd$ind) & as.character(cd$stim) %in% c("ctrl", "stim") &
  !is.na(cd$cell) & !is.na(lin) & Matrix::colSums(cnt) > 0 & Matrix::colSums(cnt > 0) >= 200
keep <- keep & as.character(cd$ind) %in% strsplit(utils::read.csv("results/primary-contrast/primary-estimate/analysis_set.csv")$donors, ";")[[1]]
mk <- data.frame(donor = as.character(cd$ind[keep]), lineage = unname(lin[keep]), cond = as.character(cd$stim[keep]))
pk <- pseudobulk(cnt[, keep], mk)
fk <- data.frame(id = rownames(cnt), name = rownames(cnt))
sk <- sym_rows(SIG, fk)
dk <- pseudobulk((cnt[sk, keep] > 0) * 1, mk)$counts; rownames(dk) <- names(sk)
pk$counts <- pk$counts[Matrix::rowSums(pk$counts) > 0 | rownames(pk$counts) %in% core, ]
C$GSE96583 <- list(pb = pk, feat = fk, det = dk, panel = stats::setNames(map_genes(core, rownames(pk$counts), rownames(pk$counts))$row, core),
                   h88 = stats::setNames(el$gse96583_row[!el$in_core], el$symbol[!el$in_core]), contrasts = list(c("ctrl", "stim", "GSE96583")))
rm(sce, cnt, cd); invisible(gc())

hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
hs$prep <- ifelse(hs$cond == "ctrl", "sep_ctrl", "sep_stim")
hp <- merge(utils::read.delim("analysis/hirisa/preparation/samples.tsv"), utils::read.delim("analysis/hirisa/preparation/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
hp$prep <- c(pbmc_fresh = "fresh_pbmc", pbmc_culture_no_stim = "cultured_pbmc")[hp$preparation]
cols <- c("gsm", "donor", "lineage", "prep", "file", "md5")
hall <- rbind(hs[, cols], hp[, cols])
add("HIRISA 37 files with md5 equal to manifests", nrow(hall) == 37 && all(unname(tools::md5sum(hall$file)) == hall$md5), nrow(hall))
pbc <- list(); dtc <- list(); ncl <- c(); Gh <- NULL
for (i in seq_len(nrow(hall))) {
  x <- read_hirisa_h5(hall$file[i])
  if (is.null(Gh)) { Gh <- x$features; sh <- sym_rows(SIG, Gh) }
  stopifnot(identical(x$features$id, Gh$id))
  for (L in if (hall$lineage[i] == "pbmc") c(MONO, NK) else hall$lineage[i]) {
    k <- (if (L == MONO) x$meta$celltype.l2 == "CD14 Mono" else x$meta$celltype.l1 == "NK") & x$meta$n_genes >= 200
    key <- paste(hall$donor[i], L, hall$prep[i], sep = "|")
    v <- Matrix::rowSums(x$counts[, k, drop = FALSE]); dv <- Matrix::rowSums(x$counts[sh, k, drop = FALSE] > 0)
    pbc[[key]] <- if (is.null(pbc[[key]])) v else pbc[[key]] + v
    dtc[[key]] <- if (is.null(dtc[[key]])) dv else dtc[[key]] + dv
    ncl[key] <- sum(ncl[key], sum(k), na.rm = TRUE)
  }
  rm(x); invisible(gc())
}
Hc <- do.call(cbind, pbc); rownames(Hc) <- Gh$id
hm <- do.call(rbind, strsplit(colnames(Hc), "|", fixed = TRUE))
hmeta <- data.frame(profile = colnames(Hc), donor = hm[, 1], lineage = hm[, 2], cond = hm[, 3], n_cells = as.integer(ncl[colnames(Hc)]))
o <- order(hmeta$profile); Hc <- Hc[, o]; hmeta <- hmeta[o, ]
Hd <- do.call(cbind, dtc)[, hmeta$profile]; rownames(Hd) <- names(sh)
pens <- stats::setNames(cand$ENSEMBL[match(core, cand$symbol)], core)
h88 <- stats::setNames(el$hgnc_ensembl[!el$in_core], el$symbol[!el$in_core])
j <- hmeta$cond %in% c("sep_ctrl", "sep_stim")
C$HIRISA <- list(pb = list(counts = Hc[, j], meta = transform(hmeta[j, ], cond = ifelse(cond == "sep_ctrl", "ctrl", "stim"))),
                 feat = Gh, det = Hd[, j], panel = pens, h88 = h88, contrasts = list(c("ctrl", "stim", "HIRISA_separated")))
np <- with(C$HIRISA$pb$meta, paste(donor, lineage, cond, sep = "|"))
C$HIRISA$pb$meta$profile <- np; colnames(C$HIRISA$pb$counts) <- np; colnames(C$HIRISA$det) <- np
C$HIRISA_prep <- list(pb = list(counts = Hc, meta = hmeta), feat = Gh, det = Hd, panel = pens, h88 = h88,
                      contrasts = list(c("sep_ctrl", "sep_stim", "HIRISA_separated_jointTMM")))
rm(pbc, dtc, Hc); invisible(gc())

sel <- readRDS("cache/gse226572/selected_cells.rds")
cm <- sel$meta; kk <- which(cm$time %in% c("0h", "4h", "24h") & cm$label %in% c("CD14 Mono", "NK"))
mg <- data.frame(donor = cm$donor[kk], lineage = c("CD14 Mono" = MONO, "NK" = NK)[cm$label[kk]], cond = cm$time[kk])
pg <- pseudobulk(sel$counts[, kk], mg)
fg <- sel$features; sg <- sym_rows(SIG, fg)
dg <- pseudobulk((sel$counts[sg, kk] > 0) * 1, mg)$counts; rownames(dg) <- names(sg)
C$GSE226572 <- list(pb = pg, feat = fg, det = dg, panel = pens, h88 = h88, contrasts = list(c("0h", "4h", "GSE226572_4h"), c("0h", "24h", "GSE226572_24h")))
rm(sel); invisible(gc())

DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
phc <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DON); phc$parts <- NULL
fh <- data.frame(id = rownames(phc$counts), name = rownames(phc$counts))
C$HCD <- list(pb = phc, feat = fh, det = NULL, panel = stats::setNames(core, core), h88 = stats::setNames(el$symbol[!el$in_core], el$symbol[!el$in_core]),
              contrasts = list(c("ctrl", "stim", "HCD")))

for (nm in names(C)) {
  z <- C[[nm]]
  add(sprintf("%s counts valid", nm), counts_valid(z$pb$counts))
  add(sprintf("%s panel and Hallmark-88 rows present", nm), all(z$panel %in% rownames(z$pb$counts)) && all(z$h88 %in% rownames(z$pb$counts)), length(z$h88))
  nz <- logcpm_by_lineage(z$pb, 2)
  eff <- stats::setNames(nz$norm$eff_lib_size, nz$norm$profile)[colnames(z$pb$counts)]
  C[[nm]]$Y <- list(prior2 = nz$Y, log2_cpm1 = logcpm_fixed(z$pb$counts, eff, 1))
  C[[nm]]$keep <- intersect(nz$keep[[MONO]], nz$keep[[NK]])
  C[[nm]]$norm <- nz$norm
  C[[nm]]$cpm <- t(t(z$pb$counts) / eff) * 1e6
}

prof <- function(meta, d, L, c) meta$profile[meta$donor == d & meta$lineage == L & meta$cond == c]
decomp <- function(Y, meta, rows, ctrl, stim) {
  do.call(rbind, lapply(sort(unique(meta$donor)), function(d) {
    p <- list(prof(meta, d, MONO, ctrl), prof(meta, d, NK, ctrl), prof(meta, d, MONO, stim), prof(meta, d, NK, stim))
    if (any(lengths(p) != 1)) return(NULL)
    v <- sapply(p, function(q) mean(Y[rows, q]))
    data.frame(donor = d, B_mono = v[1], B_nk = v[2], S_mono = v[3], S_nk = v[4])
  }))
}
DEC <- list()
for (nm in setdiff(names(C), "HIRISA_prep")) for (ct in C[[nm]]$contrasts) for (gs in c("panel_10", "hallmark_minus_panel_88")) for (tr in c("prior2", "log2_cpm1")) {
  z <- C[[nm]]; rows <- if (gs == "panel_10") z$panel else z$h88
  d <- decomp(z$Y[[tr]], z$pb$meta, rows, ct[1], ct[2])
  d$R_mono <- d$S_mono - d$B_mono; d$R_nk <- d$S_nk - d$B_nk
  d$D_B <- d$B_mono - d$B_nk; d$D_S <- d$S_mono - d$S_nk; d$delta <- d$D_S - d$D_B
  ref <- donor_contrasts(induction(z$Y[[tr]], z$pb$meta, rows, ct[1], ct[2]), MONO, NK)
  add(sprintf("%s %s %s: delta = D_S - D_B equals shared induction() contrast", ct[3], gs, tr), max(abs(ref$delta[match(d$donor, ref$donor)] - d$delta)) < TOL,
      signif(max(abs(ref$delta[match(d$donor, ref$donor)] - d$delta)), 3))
  DEC[[length(DEC) + 1]] <- data.frame(cohort = ct[3], gene_set = gs, n_genes = length(rows), transformation = tr, d)
}
DEC <- do.call(rbind, DEC)
FROZEN <- data.frame(cohort = c("GSE96583", "GSE96583", "HIRISA_separated", "HIRISA_separated", "GSE226572_4h", "GSE226572_24h", "HCD", "HCD", "GSE96583", "HIRISA_separated", "GSE226572_4h", "GSE226572_24h"),
                     gene_set = c(rep("panel_10", 8), rep("hallmark_minus_panel_88", 4)),
                     transformation = c("prior2", "log2_cpm1", "prior2", "log2_cpm1", "prior2", "prior2", "prior2", "log2_cpm1", rep("prior2", 4)),
                     frozen = c(1.834366, 1.232943, -4.608804, -4.454054, -0.173377, 0.381745, 0.097, 0.099, 1.427297, -0.758437, -0.273029, 0.038863))
FROZEN$rebuilt <- mapply(function(c, g, t) mean(DEC$delta[DEC$cohort == c & DEC$gene_set == g & DEC$transformation == t]), FROZEN$cohort, FROZEN$gene_set, FROZEN$transformation)
FROZEN$abs_diff <- abs(FROZEN$rebuilt - FROZEN$frozen)
FROZEN$reproduced <- FROZEN$abs_diff < ifelse(FROZEN$cohort == "HCD", 0.0015, 1e-5)
for (i in seq_len(nrow(FROZEN))) add(sprintf("reproduce frozen theta %s %s %s", FROZEN$cohort[i], FROZEN$gene_set[i], FROZEN$transformation[i]), FROZEN$reproduced[i], signif(FROZEN$abs_diff[i], 3))
wr(DEC, "decomposition_by_donor"); wr(FROZEN, "frozen_reproduction")

summ_t <- function(x) { ci <- ci_t(x); data.frame(n_donors = length(x), mean = mean(x), sd = stats::sd(x), ci_lower = ci[1], ci_upper = ci[2], min = min(x), max = max(x), n_positive = sum(x > 0)) }
Q <- c("B_mono", "B_nk", "S_mono", "S_nk", "R_mono", "R_nk", "D_B", "D_S", "delta")
DS <- do.call(rbind, lapply(split(DEC, list(DEC$cohort, DEC$gene_set, DEC$transformation), drop = TRUE), function(x)
  do.call(rbind, lapply(Q, function(q) data.frame(cohort = x$cohort[1], gene_set = x$gene_set[1], transformation = x$transformation[1], quantity = q, summ_t(x[[q]]))))))
rownames(DS) <- NULL
wr(DS, "decomposition_summary")

z <- C$HIRISA_prep; PREP <- c("sep_ctrl", "fresh_pbmc", "cultured_pbmc")
bl <- function(z, rows, tr, conds) do.call(rbind, lapply(conds, function(c) do.call(rbind, lapply(sort(unique(z$pb$meta$donor)), function(d) {
  p <- c(prof(z$pb$meta, d, MONO, c), prof(z$pb$meta, d, NK, c))
  if (length(p) != 2) return(NULL)
  data.frame(cond = c, donor = d, B_mono = mean(z$Y[[tr]][rows, p[1]]), B_nk = mean(z$Y[[tr]][rows, p[2]]))
}))))
PL <- do.call(rbind, lapply(c("prior2", "log2_cpm1"), function(tr) do.call(rbind, lapply(c("panel_10", "hallmark_minus_panel_88"), function(gs) {
  x <- bl(z, if (gs == "panel_10") z$panel else z$h88, tr, c(PREP, "sep_stim")); x$D <- x$B_mono - x$B_nk
  data.frame(gene_set = gs, transformation = tr, x)
}))))
fz <- utils::read.csv("results/hirisa/preparation/levels.csv")
fz <- fz[fz$scale == "log2_cpm_plus_1", ]; fz$cond <- c(separated = "sep_ctrl", pbmc_fresh = "fresh_pbmc", pbmc_culture_no_stim = "cultured_pbmc")[fz$preparation]
pm <- PL[PL$gene_set == "panel_10" & PL$transformation == "log2_cpm1" & PL$cond %in% PREP, ]
pm$frozen_rawlib_D_B <- fz$Delta_ctrl[match(paste(pm$donor, pm$cond), paste(fz$donor, fz$cond))]
add("HIRISA prep: joint-TMM panel D_B within 0.35 of frozen raw-library D_B", max(abs(pm$D - pm$frozen_rawlib_D_B)) < 0.35, signif(max(abs(pm$D - pm$frozen_rawlib_D_B)), 3))
wr(PL, "hirisa_preparation_levels"); wr(pm, "hirisa_preparation_vs_frozen")

base_of <- function(z, ctrl_conds) {
  j <- z$pb$meta$cond %in% ctrl_conds
  sapply(c(MONO, NK), function(L) rowMeans(z$Y$prior2[, z$pb$meta$profile[j & z$pb$meta$lineage == L], drop = FALSE]))
}
draw_panels <- function(base1, target, eligible, n, k) {
  set.seed(SEED)
  for (kk in c(k, 2 * k, 4 * k)) {
    pools <- ref_pools(base1, target, eligible, kk)
    r <- tryCatch(t(replicate(n, sample_panel(pools))), error = function(e) NULL)
    if (!is.null(r)) return(list(panels = r, k = kk, max_dist = max(sapply(pools, function(p) max(p$dist)))))
  }
  not_estimable("reference pools exhausted")
}
gene_B <- function(z, cond) lapply(c(mono = MONO, nk = NK), function(L) {
  dn <- sort(unique(z$pb$meta$donor))
  M <- sapply(dn, function(d) { p <- prof(z$pb$meta, d, L, cond); if (length(p) == 1) z$Y$prior2[, p] else rep(NA_real_, nrow(z$Y$prior2)) })
  rownames(M) <- rownames(z$Y$prior2); M
})
sets_rows <- function(z) lapply(SETS2, function(s) {
  r <- if (identical(s, core)) z$panel else if (identical(s, el$symbol[!el$in_core])) z$h88 else sym_rows(s, z$feat)
  r[r %in% z$keep | identical(s, core)]
})

BS <- list(); RP <- list(); RPD <- list()
for (nm in c("GSE96583", "HIRISA_prep", "GSE226572", "HCD")) {
  z <- C[[nm]]; conds <- if (nm == "HIRISA_prep") PREP else z$contrasts[[1]][1]
  sr <- sets_rows(z)
  for (c in conds) {
    gb <- gene_B(z, c)
    for (s in names(sr)) for (d in colnames(gb$mono)) if (!is.na(gb$mono[1, d]) && !is.na(gb$nk[1, d]))
      BS[[length(BS) + 1]] <- data.frame(cohort = nm, cond = c, gene_set = s, n_genes = length(sr[[s]]), donor = d,
                                         B_mono = mean(gb$mono[sr[[s]], d]), B_nk = mean(gb$nk[sr[[s]], d]))
  }
  bb <- base_of(z, conds)
  elig <- setdiff(z$keep, c(sym_rows(IFN_LINKED, z$feat), z$panel, z$h88))
  for (tg in c("panel_10", "hallmark_ifna_minus_panel_88")) for (mt in c("mean_both_lineages", "nk_only")) {
    tgt <- sr[[tg]]
    b1 <- if (mt == "nk_only") bb[, NK, drop = FALSE] else matrix(rowMeans(bb), ncol = 1, dimnames = list(rownames(bb), "avg"))
    dp <- draw_panels(b1, tgt, elig, N_REF, K_REF)
    for (c in conds) {
      gb <- gene_B(z, c); ok <- !is.na(gb$mono[1, ]) & !is.na(gb$nk[1, ])
      dbr <- apply(dp$panels, 1, function(g) mean(colMeans(gb$mono[g, ok, drop = FALSE]) - colMeans(gb$nk[g, ok, drop = FALSE])))
      bmr <- apply(dp$panels, 1, function(g) mean(colMeans(gb$mono[g, ok, drop = FALSE])))
      obs <- mean(colMeans(gb$mono[tgt, ok, drop = FALSE]) - colMeans(gb$nk[tgt, ok, drop = FALSE]))
      RP[[length(RP) + 1]] <- data.frame(cohort = nm, cond = c, target = tg, matching = mt, n_eligible = length(elig), k_used = dp$k, max_pool_dist = dp$max_dist,
                                         n_donors = sum(ok), D_B_obs = obs, ref_q025 = qtl(dbr, 0.025), ref_median = stats::median(dbr), ref_q975 = qtl(dbr, 0.975),
                                         percentile = mean(dbr <= obs), p_two_sided = (1 + sum(abs(dbr - stats::median(dbr)) >= abs(obs - stats::median(dbr)))) / (1 + N_REF),
                                         B_mono_obs = mean(colMeans(gb$mono[tgt, ok, drop = FALSE])), ref_B_mono_median = stats::median(bmr))
      if (nm == "HIRISA_prep") RPD[[length(RPD) + 1]] <- data.frame(target = tg, matching = mt, cond = c, draw = seq_len(N_REF), D_B = dbr, B_mono = bmr)
    }
  }
}
BS <- do.call(rbind, BS); BS$D_B <- BS$B_mono - BS$B_nk
RP <- do.call(rbind, RP); RPD <- do.call(rbind, RPD)
BSS <- do.call(rbind, lapply(split(BS, list(BS$cohort, BS$cond, BS$gene_set), drop = TRUE), function(x)
  data.frame(cohort = x$cohort[1], cond = x$cond[1], gene_set = x$gene_set[1], n_genes = x$n_genes[1], summ_t(x$D_B), mean_B_mono = mean(x$B_mono), mean_B_nk = mean(x$B_nk))))
rownames(BSS) <- NULL
sp <- BS[BS$cohort == "HIRISA_prep", ]
SEPF <- do.call(rbind, lapply(split(sp, sp$gene_set), function(x) {
  a <- x[x$cond == "sep_ctrl", ]; b <- x[x$cond == "fresh_pbmc", ]; dn <- intersect(a$donor, b$donor)
  rbind(data.frame(gene_set = x$gene_set[1], quantity = "B_mono_sep_minus_fresh", summ_t(a$B_mono[match(dn, a$donor)] - b$B_mono[match(dn, b$donor)])),
        data.frame(gene_set = x$gene_set[1], quantity = "B_nk_sep_minus_fresh", summ_t(a$B_nk[match(dn, a$donor)] - b$B_nk[match(dn, b$donor)])),
        data.frame(gene_set = x$gene_set[1], quantity = "D_B_sep_minus_fresh", summ_t(a$D_B[match(dn, a$donor)] - b$D_B[match(dn, b$donor)])))
}))
rownames(SEPF) <- NULL
rk <- RPD[RPD$cond %in% c("sep_ctrl", "fresh_pbmc"), ]
SEPR <- do.call(rbind, lapply(split(rk, list(rk$target, rk$matching), drop = TRUE), function(x) {
  a <- x[x$cond == "sep_ctrl", ]; b <- x[x$cond == "fresh_pbmc", ]
  data.frame(target = x$target[1], matching = x$matching[1], quantity = "random_panel_D_B_sep_minus_fresh",
             ref_q025 = qtl(a$D_B - b$D_B, 0.025), ref_median = stats::median(a$D_B - b$D_B), ref_q975 = qtl(a$D_B - b$D_B, 0.975), ref_max = max(a$D_B - b$D_B))
}))
wr(BS, "baseline_sets_by_donor"); wr(BSS, "baseline_sets_summary"); wr(RP, "baseline_random_panels"); wr(SEPF, "hirisa_sep_minus_fresh_sets"); wr(SEPR, "hirisa_sep_minus_fresh_random")
wr(data.frame(gene_set = names(SETS2), source = c("analysis/inputs/core_isgs.tsv", "analysis/hallmark/eligible_genes.tsv (in_core FALSE)", "analysis/inputs/hallmark_ifng.tsv",
                                                 "hallmark_ifng minus hallmark_ifna and panel", "fixed list (as in HIRISA batch analysis)",
                                                 paste0("msigdbr ", as.character(utils::packageVersion("msigdbr")), " ", MS, " minus IFN-linked")),
              n_symbols = lengths(SETS2)), "gene_set_sources")

SG <- list()
for (nm in c("GSE96583", "HIRISA_prep", "GSE226572", "HCD")) {
  z <- C[[nm]]; r <- sym_rows(SIG, z$feat)
  for (p in z$pb$meta$profile) {
    m <- z$pb$meta[z$pb$meta$profile == p, ]
    SG[[length(SG) + 1]] <- data.frame(cohort = nm, donor = m$donor, lineage = m$lineage, cond = m$cond, n_cells = m$n_cells, gene = names(r),
                                       count = z$pb$counts[r, p], umi_per_cell = z$pb$counts[r, p] / m$n_cells, cpm_tmm = z$cpm[r, p],
                                       log2_cpm1 = z$Y$log2_cpm1[r, p], logcpm_p2 = z$Y$prior2[r, p],
                                       detection_fraction = if (is.null(z$det)) NA_real_ else z$det[names(r), p] / m$n_cells,
                                       passes_filter_both = r %in% z$keep)
  }
}
SG <- do.call(rbind, SG); rownames(SG) <- NULL
SGS <- do.call(rbind, lapply(split(SG, list(SG$cohort, SG$cond, SG$gene), drop = TRUE), function(x) {
  m <- x[x$lineage == MONO, ]; n <- x[x$lineage == NK, ]; dn <- intersect(m$donor, n$donor)
  m <- m[match(dn, m$donor), ]; n <- n[match(dn, n$donor), ]
  data.frame(cohort = x$cohort[1], cond = x$cond[1], gene = x$gene[1], n_donors = length(dn),
             mono_log2_cpm1 = mean(m$log2_cpm1), nk_log2_cpm1 = mean(n$log2_cpm1), D_B_log2_cpm1 = mean(m$log2_cpm1 - n$log2_cpm1),
             D_B_min = min(m$log2_cpm1 - n$log2_cpm1), D_B_max = max(m$log2_cpm1 - n$log2_cpm1),
             mono_detection = mean(m$detection_fraction), nk_detection = mean(n$detection_fraction),
             mono_umi_per_cell = mean(m$umi_per_cell), nk_umi_per_cell = mean(n$umi_per_cell), passes_filter_both = x$passes_filter_both[1])
}))
rownames(SGS) <- NULL
wr(SG, "signalling_genes_by_donor"); wr(SGS, "signalling_genes_summary")

cc <- do.call(rbind, chk); wr(cc, "checks_decomposition")
writeLines(utils::capture.output(sessionInfo()), file.path(OUT, "sessionInfo_decomposition.txt"))
print(cc[!cc$pass, ]); print(FROZEN, digits = 4)
print(DS[DS$transformation == "log2_cpm1" & DS$quantity %in% c("D_B", "D_S", "delta", "R_mono", "R_nk"), c("cohort", "gene_set", "quantity", "mean", "ci_lower", "ci_upper", "min", "max")], digits = 3)
print(BSS, digits = 3); print(SEPF, digits = 3); print(SEPR, digits = 3); print(RP, digits = 3)
print(SGS[SGS$cond %in% c("ctrl", "sep_ctrl", "fresh_pbmc", "0h"), ], digits = 3)
if (!all(cc$pass)) stop("checks failed", call. = FALSE)
