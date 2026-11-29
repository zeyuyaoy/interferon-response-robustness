source("analysis/stimulated-state/utils_state.R")
OUT <- "results/stimulated-state/simulation"
NSIM <- as.integer(Sys.getenv("SS_NSIM", "100"))
set.seed(SEED)

obs <- utils::read.csv("results/stimulated-state/endpoints/levels_by_donor.csv")
obs <- obs[obs$context == "HCD" & obs$gene_set == "panel_10" & obs$transformation == "prior2", ]
wl <- utils::read.csv("results/stimulated-state/endpoints/hcd_control_wells.csv")
wd <- function(v) sqrt(mean(tapply(wl[[v]], wl$donor, stats::var)))
SDW <- c(mono = wd("panel_mono"), nk = wd("panel_nk"))
RHOW <- mean(sapply(split(wl, wl$donor), function(z) stats::cor(z$panel_mono - mean(z$panel_mono), z$panel_nk - mean(z$panel_nk))))

hc <- P$HCD$pb; m <- hc$meta
lib_c <- colSums(hc$counts)
LIB <- list(mono_ctrl = lib_c[m$lineage == MONO & m$cond == "PBS"], nk_ctrl = lib_c[m$lineage == NK & m$cond == "PBS"],
            mono_stim = lib_c[m$lineage == MONO & m$cond == "IFN-beta"], nk_stim = lib_c[m$lineage == NK & m$cond == "IFN-beta"])
pr <- rows_of("HCD", CORE)
base_cpm <- rowMeans(t(t(hc$counts[, m$cond == "PBS"]) / lib_c[m$cond == "PBS"]) * 1e6)
bg <- setdiff(names(sort(base_cpm, decreasing = TRUE))[1:3000], pr)
BG <- log2(base_cpm[bg])
g_off <- sapply(pr, function(g) mean(log2(t(t(hc$counts[g, m$cond == "IFN-beta", drop = FALSE]) / lib_c[m$cond == "IFN-beta"]) * 1e6 + 1)))
G_OFF <- g_off - mean(g_off)

MU_B <- c(mono = mean(obs$B_mono), nk = mean(obs$B_nk)); C_S <- c(mono = mean(obs$S_mono), nk = mean(obs$S_nk))
SD_U <- stats::sd((obs$B_mono + obs$B_nk) / 2); SD_E <- stats::sd(obs$D_B) / sqrt(2)
SD_ETA <- mean(c(stats::sd(obs$S_mono), stats::sd(obs$S_nk))); RHO_ETA <- stats::cor(obs$S_mono, obs$S_nk)
PHI <- 0.01
CAL <- data.frame(parameter = c("mu_B_mono", "mu_B_nk", "C_mono", "C_nk", "sd_donor_baseline", "sd_lineage_specific_baseline", "sd_endpoint", "rho_endpoint",
                                "sd_well_mono", "sd_well_nk", "rho_well", "nb_dispersion", "n_background_genes", "n_donors"),
                  value = c(MU_B, C_S, SD_U, SD_E, SD_ETA, RHO_ETA, SDW, RHOW, PHI, length(bg), 12))

counts_for <- function(level, lib, bg_shift = 0) {
  lp <- c(level + G_OFF, BG + bg_shift)
  p <- 2^lp; p <- p / sum(p) * (1 - 0)
  stats::rnbinom(length(p), size = 1 / PHI, mu = p * lib)
}

sim_once <- function(beta, k_wells, n = 12, depth = 1, comp_sd = 0, shared_second = FALSE) {
  u <- stats::rnorm(n, 0, SD_U)
  Bt <- cbind(mono = MU_B[["mono"]] + u + stats::rnorm(n, 0, SD_E), nk = MU_B[["nk"]] + u + stats::rnorm(n, 0, SD_E))
  eta <- MASS::mvrnorm(n, c(0, 0), SD_ETA^2 * matrix(c(1, RHO_ETA, RHO_ETA, 1), 2))
  St <- sapply(c("mono", "nk"), function(L) C_S[[L]] + beta * (Bt[, L] - MU_B[[L]]) + eta[, if (L == "mono") 1 else 2])
  werr <- if (is.finite(k_wells)) {
    z <- MASS::mvrnorm(n, c(0, 0), matrix(c(SDW[1]^2, RHOW * prod(SDW), RHOW * prod(SDW), SDW[2]^2), 2)) / sqrt(k_wells)
    z
  } else matrix(0, n, 2)
  Bm <- Bt + werr
  Sm <- St
  cs <- stats::rnorm(n, 0, comp_sd)
  shift <- function(d) { s <- rep(0, length(BG)); s[seq_len(round(.2 * length(BG)))] <- cs[d]; s }
  prof <- list(); meta <- list()
  for (d in seq_len(n)) for (L in c("mono", "nk")) for (c in c("ctrl", "stim")) {
    lib <- sample(LIB[[paste(L, c, sep = "_")]], 1) * depth
    lev <- if (c == "ctrl") Bm[d, L] else Sm[d, L]
    prof[[length(prof) + 1]] <- counts_for(lev, lib, if (c == "stim") shift(d) else 0)
    meta[[length(meta) + 1]] <- data.frame(donor = sprintf("D%02d", d), lineage = L, cond = c)
  }
  cnt <- do.call(cbind, prof); meta <- do.call(rbind, meta); meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
  rownames(cnt) <- c(paste0("P", seq_along(G_OFF)), paste0("G", seq_along(BG))); colnames(cnt) <- meta$profile
  Y <- logcpm_by_lineage(list(counts = cnt, meta = meta), 2)$Y
  d <- add_derived(levels_by_donor(Y, meta, paste0("P", seq_along(G_OFF)), "ctrl", "stim"))
  lat <- data.frame(D_B = Bt[, 1] - Bt[, 2], D_S = St[, 1] - St[, 2])
  c(slope_S_mono = ols(d$S_mono, d$B_mono)[["slope"]], slope_S_nk = ols(d$S_nk, d$B_nk)[["slope"]],
    slope_D_S = ols(d$D_S, d$D_B)[["slope"]], slope_delta = ols(d$delta, d$D_B)[["slope"]],
    log2_V_mono = log2(stats::var(d$S_mono) / stats::var(d$B_mono)), log2_V_delta = log2(stats::var(d$D_S) / stats::var(d$D_B)),
    cor_R_B_mono = stats::cor(d$R_mono, d$B_mono), latent_slope_D_S = ols(lat$D_S, lat$D_B)[["slope"]], theta = mean(d$delta))
}

GRID <- rbind(
  expand.grid(scenario = "endpoint_slope_sweep", beta = c(1, 0.75, 0.5, 0.25, 0.1, 0), k_wells = c(Inf, 6, 1), depth = 1, comp_sd = 0, stringsAsFactors = FALSE),
  data.frame(scenario = "additive_composition_shift", beta = 1, k_wells = 6, depth = 1, comp_sd = 0.5),
  data.frame(scenario = "additive_shallow_libraries", beta = 1, k_wells = 6, depth = 0.01, comp_sd = 0),
  data.frame(scenario = "fixed_endpoint_shallow_libraries", beta = 0, k_wells = 6, depth = 0.01, comp_sd = 0))
RES <- do.call(rbind, parallel::mclapply(seq_len(nrow(GRID)), function(i) {
  set.seed(SEED + i); g <- GRID[i, ]
  data.frame(g, sim = seq_len(NSIM), t(replicate(NSIM, sim_once(g$beta, g$k_wells, depth = g$depth, comp_sd = g$comp_sd))))
}, mc.cores = as.integer(Sys.getenv("SS_CORES", "8"))))
wr(RES, OUT, "simulation_draws"); wr(CAL, OUT, "calibration")

ost <- c(slope_S_mono = ols(obs$S_mono, obs$B_mono)[["slope"]], slope_S_nk = ols(obs$S_nk, obs$B_nk)[["slope"]],
         slope_D_S = ols(obs$D_S, obs$D_B)[["slope"]], slope_delta = ols(obs$delta, obs$D_B)[["slope"]],
         log2_V_mono = log2(stats::var(obs$S_mono) / stats::var(obs$B_mono)), log2_V_delta = log2(stats::var(obs$D_S) / stats::var(obs$D_B)),
         cor_R_B_mono = stats::cor(obs$R_mono, obs$B_mono), latent_slope_D_S = NA, theta = mean(obs$delta))
ST <- c("slope_S_mono", "slope_S_nk", "slope_D_S", "slope_delta", "log2_V_mono", "log2_V_delta", "cor_R_B_mono", "theta")
SUM <- do.call(rbind, lapply(split(RES, list(RES$scenario, RES$beta, RES$k_wells, RES$depth, RES$comp_sd), drop = TRUE), function(z) {
  do.call(rbind, lapply(ST, function(s) {
    q <- stats::quantile(z[[s]], c(.025, .5, .975), names = FALSE)
    data.frame(scenario = z$scenario[1], beta = z$beta[1], k_wells = z$k_wells[1], depth = z$depth[1], comp_sd = z$comp_sd[1], statistic = s,
               sim_q025 = q[1], sim_median = q[2], sim_q975 = q[3], observed_hcd = ost[[s]], observed_inside_95 = ost[[s]] >= q[1] & ost[[s]] <= q[3],
               two_sided_tail = 2 * min(mean(z[[s]] <= ost[[s]]), mean(z[[s]] >= ost[[s]])))
  }))
}))
wr(SUM, OUT, "simulation_summary")
COMP <- do.call(rbind, lapply(split(SUM, list(SUM$scenario, SUM$beta, SUM$k_wells, SUM$depth, SUM$comp_sd), drop = TRUE), function(z)
  data.frame(z[1, c("scenario", "beta", "k_wells", "depth", "comp_sd")], n_stats = nrow(z), n_compatible = sum(z$observed_inside_95),
             compatible_all = all(z$observed_inside_95), incompatible = paste(z$statistic[!z$observed_inside_95], collapse = ";"))))
wr(COMP[order(COMP$scenario, -COMP$beta, COMP$k_wells), ], OUT, "scenario_compatibility")

shared <- t(replicate(2000, {
  n <- 12; db <- stats::rnorm(n, 0, sqrt(2) * SD_E) + stats::rnorm(n, 0, sqrt(sum(SDW^2) - 2 * RHOW * prod(SDW)) / sqrt(6))
  ds1 <- stats::rnorm(n, 0, .2); ds2 <- stats::rnorm(n, 0, .2)
  c(cor_delta1_delta2 = stats::cor(ds1 - db, ds2 - db), cor_DS1_DS2 = stats::cor(ds1, ds2))
}))
wr(data.frame(statistic = colnames(shared), median = apply(shared, 2, stats::median), q025 = apply(shared, 2, stats::quantile, .025), q975 = apply(shared, 2, stats::quantile, .975),
              note = "two independent stimulated endpoints sharing one untreated measurement; no true association"), OUT, "shared_control_correlation")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
print(COMP)
