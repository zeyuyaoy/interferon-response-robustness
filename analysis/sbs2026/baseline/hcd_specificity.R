for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "results/sbs2026/baseline"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261126; N_REF <- 1000; K_REF <- 50
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
chk <- list()
add <- function(check, pass, value = NA) chk[[length(chk) + 1]] <<- data.frame(check = check, pass = isTRUE(pass), value = as.character(value))

core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
el <- utils::read.delim("analysis/hallmark/eligible_genes.tsv", stringsAsFactors = FALSE); el <- el[el$eligible, ]
h88 <- el$symbol[!el$in_core]
DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
PB <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DON); PB$parts <- NULL
sym <- rownames(PB$counts)
ifn_linked <- intersect(sym, union(core, union(hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"), hallmark_symbols("analysis/inputs/hallmark_ifng.tsv"))))
nz <- logcpm_by_lineage(PB, 2); Y <- nz$Y
base <- sapply(c(MONO, NK), function(L) rowMeans(Y[, PB$meta$profile[PB$meta$lineage == L & PB$meta$cond == "ctrl"], drop = FALSE]))
both <- intersect(nz$keep[[MONO]], nz$keep[[NK]])
p <- function(d, L, c) PB$meta$profile[PB$meta$donor == d & PB$meta$lineage == L & PB$meta$cond == c]
LM <- sapply(DON, function(d) Y[, p(d, MONO, "stim")] - Y[, p(d, MONO, "ctrl")])
LN <- sapply(DON, function(d) Y[, p(d, NK, "stim")] - Y[, p(d, NK, "ctrl")])
rownames(LM) <- rownames(LN) <- rownames(Y)
stat3 <- function(g) { a <- colMeans(LM[g, , drop = FALSE]); b <- colMeans(LN[g, , drop = FALSE]); c(R_mono = mean(a), R_nk = mean(b), theta = mean(a - b)) }

draw <- function(target, eligible, k = K_REF) {
  set.seed(SEED)
  for (kk in c(k, 2 * k, 4 * k)) {
    pools <- ref_pools(base, target, eligible, kk)
    r <- tryCatch(t(replicate(N_REF, sample_panel(pools))), error = function(e) NULL)
    if (!is.null(r)) return(list(panels = r, k = kk, pools = pools))
  }
  not_estimable("pools exhausted")
}
induced <- both[rowMeans(LM[both, ]) > 1 & rowMeans(LN[both, ]) > 1]
BG <- list(ifn_excluded_frozen = setdiff(both, ifn_linked), ifn_allowed = setdiff(both, core), induced_genes_only = setdiff(induced, core))
BG88 <- list(ifn_excluded_frozen = setdiff(both, ifn_linked), ifn_allowed = setdiff(both, c(core, h88)), induced_genes_only = setdiff(induced, c(core, h88)))

frz <- utils::read.csv("results/cytokine-dictionary/reference_panel_draws.csv")
ST <- list(); DR <- list(); AU <- list()
for (tg in c("panel_10", "hallmark_minus_panel_88")) {
  target <- if (tg == "panel_10") core else h88
  bgs <- if (tg == "panel_10") BG else BG88
  obs <- stat3(target)
  for (bn in names(bgs)) {
    dp <- tryCatch(draw(target, bgs[[bn]]), error = function(e) NULL)
    if (is.null(dp)) { AU[[length(AU) + 1]] <- data.frame(target = tg, background = bn, n_background = length(bgs[[bn]]), k_used = NA, note = "not estimable: pools exhausted"); next }
    ref <- t(apply(dp$panels, 1, stat3))
    if (tg == "panel_10" && bn == "ifn_excluded_frozen") add("frozen reference_panel_draws.csv reproduced draw by draw", max(abs(ref[, "theta"] - frz$theta)) < 1e-10, signif(max(abs(ref[, "theta"] - frz$theta)), 3))
    for (q in colnames(ref)) {
      r <- ref[, q]; pe <- (1 + sum(abs(r) >= abs(obs[[q]]))) / (1 + N_REF)
      ST[[length(ST) + 1]] <- data.frame(target = tg, background = bn, n_background = length(bgs[[bn]]), k_used = dp$k, n_donors = length(DON), quantity = q,
                                         observed = obs[[q]], ref_q025 = qtl(r, 0.025), ref_median = stats::median(r), ref_q975 = qtl(r, 0.975),
                                         ref_sd = stats::sd(r), percentile = mean(r <= obs[[q]]), p_two_sided = pe, p_mc_se = sqrt(pe * (1 - pe) / N_REF),
                                         frac_abs_ref_ge_abs_obs = mean(abs(r) >= abs(obs[[q]])))
    }
    ug <- unique(as.vector(dp$panels))
    AU[[length(AU) + 1]] <- data.frame(target = tg, background = bn, n_background = length(bgs[[bn]]), k_used = dp$k,
                                       median_pool_dist = stats::median(unlist(lapply(dp$pools, `[[`, "dist"))), max_pool_dist = max(unlist(lapply(dp$pools, `[[`, "dist"))),
                                       target_base_mono = mean(base[target, MONO]), target_base_nk = mean(base[target, NK]),
                                       ref_base_mono = mean(apply(dp$panels, 1, function(g) mean(base[g, MONO]))), ref_base_nk = mean(apply(dp$panels, 1, function(g) mean(base[g, NK]))),
                                       n_unique_genes_drawn = length(ug), frac_drawn_genes_induced_gt1_both = mean(ug %in% induced),
                                       frac_drawn_genes_ifn_linked = mean(ug %in% ifn_linked), note = "")
    DR[[length(DR) + 1]] <- data.frame(target = tg, background = bn, draw = seq_len(N_REF), ref)
  }
}
ST <- do.call(rbind, ST); DR <- do.call(rbind, DR); AU <- do.call(rbind, lapply(AU, function(x) { for (n in c("median_pool_dist", "max_pool_dist", "target_base_mono", "target_base_nk", "ref_base_mono", "ref_base_nk", "n_unique_genes_drawn", "frac_drawn_genes_induced_gt1_both", "frac_drawn_genes_ifn_linked")) if (is.null(x[[n]])) x[[n]] <- NA; x }))
proc <- data.frame(item = c("gene_universe", "ifn_linked_definition", "n_ifn_linked_in_cohort", "n_filterByExpr_both_lineages", "n_eligible_frozen", "n_induced_gt1_both_lineages",
                            "n_induced_in_frozen_background", "matching_variable", "distance", "k_neighbours", "reuse", "assignment_order", "seed", "n_draws", "donor_set", "transformation"),
                   value = c("genes passing edgeR filterByExpr (group = condition) in both lineages within lineage-specific TMM fits", "panel union Hallmark IFN-alpha union Hallmark IFN-gamma symbols",
                             length(ifn_linked), length(both), length(BG$ifn_excluded_frozen), length(induced), sum(BG$ifn_excluded_frozen %in% induced),
                             "donor-mean PBS prior-2 logCPM in CD14 monocytes and in NK (2-D)", "Euclidean in (mono, nk) baseline space; ties broken by gene name",
                             "50 nearest per panel gene (doubled if a pool is exhausted)", "no gene reused within a panel; genes may recur across panels",
                             "sequential in panel order, so later genes draw from depleted pools", "20261126 set immediately before drawing", N_REF,
                             paste(length(DON), "donors, identical for every panel"), "edgeR logCPM prior count 2, TMM within lineage"))
PD <- do.call(rbind, lapply(c("panel_10", "hallmark_minus_panel_88"), function(tg) {
  g <- if (tg == "panel_10") core else h88
  data.frame(target = tg, donor = DON, R_mono = colMeans(LM[g, ]), R_nk = colMeans(LN[g, ]), delta = colMeans(LM[g, ]) - colMeans(LN[g, ]))
}))
dr0 <- read_hcd(hcd_file("CD14_Mono", "IFN-beta"))$obs
PD$stim_n_cells_mono <- PB$meta$n_cells[match(paste(PD$donor, MONO, "stim", sep = "|"), PB$meta$profile)]
PD$stim_well <- dr0$well[match(PD$donor, dr0$donor)]
wr(ST, "hcd_specificity"); wr(DR, "hcd_reference_draws_audit"); wr(AU, "hcd_reference_audit"); wr(proc, "hcd_reference_procedure"); wr(PD, "hcd_induction_by_donor")
cc <- do.call(rbind, chk); wr(cc, "checks_hcd_specificity")
writeLines(utils::capture.output(sessionInfo()), file.path(OUT, "sessionInfo_hcd_specificity.txt"))
print(cc); print(ST, digits = 3); print(AU, digits = 3); print(proc); print(PD, digits = 3)
if (!all(cc$pass)) stop("checks failed", call. = FALSE)
