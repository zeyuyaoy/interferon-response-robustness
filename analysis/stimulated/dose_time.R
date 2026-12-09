source("analysis/stimulated/utils_state.R")
OUT <- "results/stimulated/ligands"
FB <- c("USP18", "SOCS1", "SOCS3", "IRF1", "STAT1", "IRF9", "ISG15")
pb <- P$GSE226572$pb
nz <- logcpm_by_lineage(pb, 2); Y <- nz$Y
TORD <- c("0h", "1h", "2h", "4h", "8h", "12h", "24h", "36h")
SETS <- c(list(panel_10 = rows_of("GSE226572", CORE), h88 = rows_of("GSE226572", NULL, "h88")),
          stats::setNames(lapply(FB, function(g) rows_of("GSE226572", g)), FB))
TR <- list()
for (gs in names(SETS)) for (d in sort(unique(pb$meta$donor))) for (t in TORD) {
  pm <- pb$meta$profile[pb$meta$donor == d & pb$meta$cond == t & pb$meta$lineage == MONO]
  pn <- pb$meta$profile[pb$meta$donor == d & pb$meta$cond == t & pb$meta$lineage == NK]
  b <- pb$meta$profile[pb$meta$donor == d & pb$meta$cond == "0h"]
  if (length(pm) != 1 || length(pn) != 1) next
  bm <- mean(Y[SETS[[gs]], b[pb$meta$lineage[match(b, pb$meta$profile)] == MONO]]); bn <- mean(Y[SETS[[gs]], b[pb$meta$lineage[match(b, pb$meta$profile)] == NK]])
  sm <- mean(Y[SETS[[gs]], pm]); sn <- mean(Y[SETS[[gs]], pn])
  TR[[length(TR) + 1]] <- data.frame(gene_set = gs, donor = d, time = t, hours = as.numeric(sub("h", "", t)), S_mono = sm, S_nk = sn, R_mono = sm - bm, R_nk = sn - bn,
                                     D_S = sm - sn, delta = (sm - bm) - (sn - bn), n_cells_mono = pb$meta$n_cells[pb$meta$profile == pm], n_cells_nk = pb$meta$n_cells[pb$meta$profile == pn])
}
TR <- do.call(rbind, TR); wr(TR, OUT, "gse226572_trajectories")
TS <- do.call(rbind, lapply(split(TR, list(TR$gene_set, TR$time), drop = TRUE), function(z) data.frame(
  gene_set = z$gene_set[1], time = z$time[1], hours = z$hours[1], n_donors = nrow(z), mean_S_mono = mean(z$S_mono), mean_S_nk = mean(z$S_nk),
  sd_S_mono = if (nrow(z) > 1) stats::sd(z$S_mono) else NA, sd_S_nk = if (nrow(z) > 1) stats::sd(z$S_nk) else NA,
  mean_D_S = mean(z$D_S), min_D_S = min(z$D_S), max_D_S = max(z$D_S), mean_delta = mean(z$delta), min_delta = min(z$delta), max_delta = max(z$delta))))
wr(TS[order(TS$gene_set, TS$hours), ], OUT, "gse226572_trajectory_summary")
PK <- do.call(rbind, lapply(split(TR, list(TR$gene_set, TR$donor), drop = TRUE), function(z) {
  z <- z[order(z$hours), ]; z <- z[z$hours > 0, ]
  data.frame(gene_set = z$gene_set[1], donor = z$donor[1], peak_time_mono = z$time[which.max(z$S_mono)], peak_time_nk = z$time[which.max(z$S_nk)],
             S_mono_36h_minus_peak = z$S_mono[z$hours == 36] - max(z$S_mono), S_nk_36h_minus_peak = z$S_nk[z$hours == 36] - max(z$S_nk),
             S_mono_range_12_36h = diff(range(z$S_mono[z$hours >= 12])), S_nk_range_12_36h = diff(range(z$S_nk[z$hours >= 12])))
}))
wr(PK, OUT, "gse226572_trajectory_shape")

sv <- utils::read.csv("results/synthesis/signalling/signalling_values.csv")
sv <- sv[sv$protein == "pSTAT1" & sv$lineage %in% c("classical_monocyte", "NK_CD56lo", "NK_CD56hi"), ]
RG <- do.call(rbind, lapply(split(sv, list(sv$figure, sv$duration, sv$lineage), drop = TRUE), function(z) {
  b <- z$value[z$concentration_U_per_ml == 0]
  do.call(rbind, lapply(sort(unique(z$concentration_U_per_ml)), function(cn) data.frame(
    figure = z$figure[1], duration = z$duration[1], lineage = z$lineage[1], concentration_U_per_ml = cn, value = z$value[z$concentration_U_per_ml == cn], baseline = b,
    increment = z$value[z$concentration_U_per_ml == cn] - b)))
}))
wr(RG, OUT, "rigby_pstat1_dose")
DR <- do.call(rbind, lapply(split(RG, list(RG$figure, RG$lineage), drop = TRUE), function(z) {
  if (length(unique(z$concentration_U_per_ml)) < 4) return(NULL)
  g <- function(c) z$increment[z$concentration_U_per_ml == c]
  data.frame(figure = z$figure[1], duration = z$duration[1], lineage = z$lineage[1], n_concentrations = length(unique(z$concentration_U_per_ml)),
             baseline = z$baseline[1], inc_25 = g(25), inc_250 = g(250), inc_2500 = g(2500), stim_2500 = z$value[z$concentration_U_per_ml == 2500],
             frac_max_at_250 = g(250) / g(2500), gain_250_to_2500 = g(2500) - g(250),
             hill_identifiable = FALSE, reason = "4 concentrations, 1 donor, no replicates: B, A, K, h not jointly identifiable")
}))
wr(DR, OUT, "rigby_pstat1_dose_summary")
writeLines(capture.output(sessionInfo()), file.path(OUT, "dose_time_sessionInfo.txt"))
print(TS[TS$gene_set %in% c("panel_10", "USP18", "SOCS1"), c("gene_set", "time", "n_donors", "mean_S_mono", "mean_S_nk", "sd_S_mono", "sd_S_nk", "mean_D_S", "mean_delta", "min_delta", "max_delta")], digits = 3)
print(DR, digits = 3)
