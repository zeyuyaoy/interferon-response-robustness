suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
read_result <- function(path) read.csv(file.path("results", path))
quantiles <- function(x) quantile(x, c(.025, .975), na.rm = TRUE, names = FALSE)
emit <- function(label, values) {
  cat(label, paste(format(signif(values, 8), trim = TRUE), collapse = " "), sep = "\t")
  cat("\n")
}
check <- function(label, actual, expected) {
  if (!isTRUE(all.equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-9))) {
    stop("Recalculation disagrees with the saved output for ", label, call. = FALSE)
  }
}
summarise_delta <- function(x) c(length(x), mean(x), t.test(x)$conf.int, sum(x > 0))
convergence <- function(a, b) log2(var(a) / var(b))
pitman_morgan <- function(a, b) cor.test(a + b, a - b)$p.value
tost <- function(x) {
  max(t.test(x, mu = -.5, alternative = "greater")$p.value,
      t.test(x, mu = .5, alternative = "less")$p.value)
}
boot_ratio <- function(n, calculate, draws = 12000L) {
  replicate(draws, calculate(sample.int(n, n, replace = TRUE)))
}
assay <- "stimulated-state/gse181897-audit"
measurement <- "stimulated-state/measurement"
context <- "stimulated-state/context"
extensions <- "stimulated-state/extensions"
hcd <- "cytokine-dictionary"

kb <- read_result("primary-contrast/primary-estimate/donor_contrasts.csv")
kb_summary <- read_result("primary-contrast/primary-estimate/primary.csv")
hirisa <- subset(read_result("hirisa/h2_donor_contrasts.csv"),
                 donor_set == "all_donors" & grepl("prior count 2", transformation))
hirisa_summary <- subset(read_result("hirisa/h2_theta.csv"),
                         donor_set == "all_donors" & grepl("prior count 2", transformation))
hcd_donor <- subset(read_result(file.path(hcd, "donor_contrasts.csv")),
                    gene_set == "panel_10" & transformation == "prior2" & control == "pooled_PBS")
hcd_summary <- subset(read_result(file.path(hcd, "estimates.csv")),
                      gene_set == "panel_10" & transformation == "prior2" & control == "pooled_PBS")
cohorts <- list(GSE96583 = list(kb, kb_summary, "n_pos_mono"),
                HIRISA = list(hirisa, hirisa_summary, "n_pos_delta"),
                HCD = list(hcd_donor, hcd_summary, "n_positive"))
for (cohort in names(cohorts)) {
  design <- cohorts[[cohort]]
  delta <- with(design[[1]], R_mono - R_nk)
  check(cohort, delta, design[[1]]$delta)
  estimated <- summarise_delta(delta)
  check(cohort, estimated, unlist(design[[2]][c("n_donors", "theta", "ci_lower", "ci_upper", design[[3]])]))
  emit(paste(cohort, "paired theta (n, estimate, t interval, positives)"), estimated)
}
hcd_analyses <- "sbs2026/baseline"
hcd_reference <- subset(read_result(file.path(hcd_analyses, "hcd_reference_draws_audit.csv")),
                        target == "panel_10" & background == "ifn_excluded_frozen")
hcd_specificity <- subset(read_result(file.path(hcd_analyses, "hcd_specificity.csv")),
                          target == "panel_10" & background == "ifn_excluded_frozen")
for (measure in c("R_mono", "R_nk", "theta")) {
  values <- hcd_reference[[measure]]
  observed <- mean(hcd_donor[[if (measure == "theta") "delta" else measure]])
  fraction <- mean(abs(values) >= abs(observed))
  row <- hcd_specificity[hcd_specificity$quantity == measure, ]
  check(measure, c(observed, median(values), fraction),
        unlist(row[c("observed", "ref_median", "frac_abs_ref_ge_abs_obs")]))
  emit(paste("HCD matched programme", measure, "(estimate, matched median, absolute tail fraction)"),
       c(observed, median(values), fraction))
}

time_course <- subset(read_result("time-course/g3_gamma_by_donor.csv"), setting == "primary")
check("GSE226572 paired change", with(time_course, delta_late - delta_early), time_course$gamma)
for (endpoint in c("delta_early", "delta_late", "gamma")) {
  emit(paste("GSE226572", endpoint), summarise_delta(time_course[[endpoint]]))
}

set.seed(142857L)
whole_blood <- read_result("stimulated-state/gse85176/levels_by_donor.csv")
whole_blood_stats <- subset(read_result("stimulated-state/gse85176/convergence.csv"),
                            programme == "primary" & normalisation == "normalisation_primary")
for (stim in c("ifnb", "r848")) {
  stim_scores <- whole_blood[[stim]]
  control_scores <- whole_blood$null
  estimated <- c(nrow(whole_blood), mean(stim_scores - control_scores),
                 convergence(control_scores, stim_scores), pitman_morgan(control_scores, stim_scores))
  row <- whole_blood_stats[whole_blood_stats$stim == c(ifnb = "B", r848 = "R")[[stim]], ]
  check(stim, estimated, unlist(row[c("n", "mean_induction", "C", "pitman_morgan_p")]))
  boot <- boot_ratio(nrow(whole_blood), function(i) convergence(control_scores[i], stim_scores[i]))
  emit(paste("GSE85176", stim, "(n, induction, C, PM p, new bootstrap interval)"),
       c(estimated, quantiles(boot)))
}
wb_diff <- whole_blood$r848 - whole_blood$ifnb
wb_logratio <- with(whole_blood, convergence(r848, ifnb))
wb_summary <- subset(read_result("stimulated-state/gse85176/r848_vs_ifnb.csv"), programme == "primary")
check("GSE85176 R848 versus IFN-beta",
      c(summarise_delta(wb_diff)[1:4], wb_logratio, tost(wb_diff)),
      unlist(wb_summary[c("n", "diff_R_minus_beta", "diff_lo", "diff_hi", "L", "tost_p")]))
wb_boot <- boot_ratio(nrow(whole_blood), function(i) with(whole_blood, convergence(r848[i], ifnb[i])))
emit("GSE85176 R848 versus IFN-beta (L, new bootstrap interval, TOST p)", c(wb_logratio, quantiles(wb_boot), tost(wb_diff)))

count_model <- read_result("count-model/comparison_by_gene.csv")
count_summary <- read_result("count-model/summary.csv")
for (cohort in unique(count_model$cohort)) {
  genes <- count_model[count_model$cohort == cohort, ]
  row <- count_summary[count_summary$cohort == cohort, ]
  check(cohort, mean(genes$gamma), row$Gamma_panel)
  emit(paste(cohort, "count interaction (mean gene gamma, saved bootstrap interval)"),
       c(mean(genes$gamma), row$boot_lower, row$boot_upper))
}
ppc <- read_result(file.path(context, "phase1_ppc_by_case.csv"))
ppc_adequacy <- read_result(file.path(context, "phase1_ppc_adequacy.csv"))
for (arm in split(ppc, ppc[c("case", "lineage", "cond")], drop = TRUE)) {
  row <- ppc_adequacy[ppc_adequacy$case == arm$case[1] & ppc_adequacy$lineage == arm$lineage[1] &
                        ppc_adequacy$cond == arm$cond[1], ]
  noise_inside <- with(arm, sum(obs_halfdiff_var >= sim_lo & obs_halfdiff_var <= sim_hi))
  signal_inside <- with(arm, sum(obs_cross_half_cov >= sim_cov_lo & obs_cross_half_cov <= sim_cov_hi))
  noise_ratio <- with(arm, median(sim_median / obs_halfdiff_var))
  check("posterior predictive coverage", c(noise_inside, signal_inside, noise_ratio),
        unlist(row[c("inside", "inside_cov", "median_ratio_sim_obs")]))
  stopifnot(noise_inside >= 8, signal_inside >= 8, noise_ratio >= .67, noise_ratio <= 1.5, row$adequate)
}
emit("GSE181897 corrected posterior predictive arm gates passed", nrow(ppc_adequacy))

sim_draws <- read_result(file.path(measurement, "e4_simulation_replicates.csv"))
sim_summary <- read_result(file.path(measurement, "e4_simulation_summary.csv"))
for (cell in split(sim_draws, sim_draws[c("lineage", "scenario")])) {
  row <- sim_summary[sim_summary$lineage == cell$lineage[1] & sim_summary$scenario == cell$scenario[1], ]
  estimate <- with(cell, c(median(C_obs_E2, na.rm = TRUE), median(C_count_sum, na.rm = TRUE),
                            mean(C_obs_E2 > 1, na.rm = TRUE), mean(C_count_sum > 1, na.rm = TRUE)))
  check("E4 simulation aggregation", estimate, unlist(row[c("C_obs_E2_median", "C_count_median",
                                                            "E2_gt1", "C_count_gt1")]))
  if (cell$scenario[1] == "NU") {
    emit(paste(cell$lineage[1], "E4 unchanged latent variance, control-shared effect (E2, E3 medians)"),
         estimate[1:2])
  }
}
bulk <- read_result(file.path(extensions, "ws3_attenuation.csv"))
check("v6 paired-permutation attenuation", with(bulk, C_fixed - C_perm_paired_median), bulk$A_perm_paired)
check("v6 independent-permutation attenuation", with(bulk, C_fixed - C_perm_indep_median), bulk$A_perm_indep)
spec_pairing <- with(bulk, A_perm_paired - A_perm_indep)
check("v6 pairing sign discrepancy", spec_pairing, -bulk$pairing_component)
emit("v6 pairing effect oriented to the specification (panel, GSE85176 programme)", spec_pairing)

cache_path <- "cache/stimulated_state/gse181897_all_conditions.rds"
if (!file.exists(cache_path)) stop("Missing local split-count cache: ", cache_path, call. = FALSE)
cached <- readRDS(cache_path)
profile <- with(cached$meta, paste(donor, lineage, cond, sep = "|"))
meta <- unique(cached$meta[c("donor", "lineage", "cond", "batch", "viability_sample")])
meta$profile <- with(meta, paste(donor, lineage, cond, sep = "|"))
meta$cell_n <- unname(tapply(cached$meta$n_cells, profile, sum)[meta$profile])
counts <- t(rowsum(t(cached$counts), profile))
halves <- lapply(1:2, function(part) {
  selected <- cached$meta$half == part
  matrix <- cached$counts[, selected]
  colnames(matrix) <- profile[selected]
  matrix
})
lineages <- c("mono", "nk")
eligible <- function(codes) {
  donors <- with(meta, donor[cond == "C" & !is.na(viability_sample) & viability_sample >= 50])
  for (lineage in lineages) {
    for (code in codes) {
      donors <- intersect(donors, meta$donor[meta$cond == code & meta$lineage == lineage & meta$cell_n >= 10])
    }
  }
  sort(unique(donors))
}
primary <- eligible(c("C", "B"))
gamma_complete <- eligible(c("C", "B", "G"))
common <- eligible(c("C", "B", "R"))
stopifnot(length(primary) == 39, length(gamma_complete) == 37, length(common) == 37)
core <- read.delim("analysis/inputs/core_isgs.tsv")$gene
hallmark <- read.delim("analysis/inputs/hallmark_ifna.tsv")$gene_symbol
get_profiles <- function(donors, lineage, code) paste(donors, lineage, code, sep = "|")

logcpm <- function(counts, exposure) {
  prior <- 2 * exposure / mean(exposure)
  log2(sweep(sweep(counts, 2, prior, "+"), 2, exposure + 2 * prior, "/") * 1e6)
}
normalise <- function(donors, codes, lineage) {
  selected <- meta$donor %in% donors & meta$cond %in% codes & meta$lineage == lineage & meta$cell_n > 0
  p <- sort(meta$profile[selected])
  raw <- counts[, p]
  library_sizes <- colSums(raw)
  groups <- factor(meta$cond[match(p, meta$profile)])
  y <- DGEList(raw, lib.size = library_sizes, group = groups)
  keep <- filterByExpr(y)
  factor <- setNames(normLibSizes(y[keep, , keep.lib.sizes = TRUE])$samples$norm.factors, p)
  parts <- lapply(halves, function(h) {
    h <- h[, p]
    exposure <- colSums(h) * factor
    list(counts = h, exposure = exposure, logcpm = logcpm(h, exposure))
  })
  list(full = logcpm(raw, library_sizes * factor), halves = parts, keep = rownames(raw)[keep])
}
primary_norm <- setNames(lapply(lineages, function(lineage) {
  normalise(union(primary, gamma_complete), c("C", "B", "G"), lineage)
}), lineages)
common_norm <- setNames(lapply(lineages, function(lineage) {
  normalise(common, c("C", "B", "R"), lineage)
}), lineages)
joint_genes <- Reduce(intersect, lapply(common_norm, function(z) z$keep))
second_programme <- intersect(setdiff(hallmark, core), joint_genes)
panel_score <- function(logexpr, genes, p) colMeans(logexpr[genes, p, drop = FALSE])
decomposition <- function(matrix) {
  scale <- nrow(matrix)^2
  c(sum(matrix), sum(diag(matrix)), sum(matrix) - sum(diag(matrix))) / scale
}
cross_cov <- function(parts, genes, p) {
  matrix <- cov(t(parts[[1]]$logcpm[genes, p]), t(parts[[2]]$logcpm[genes, p]))
  (matrix + t(matrix)) / 2
}
shapley <- function(control, treated) {
  dc <- sqrt(diag(control))
  dt <- sqrt(diag(treated))
  cc <- sum(control)
  tt <- sum(treated)
  tc <- sum(outer(dt, dt) * cov2cor(control))
  ct <- sum(outer(dc, dc) * cov2cor(treated))
  c(log2(cc / tt), (log2(cc / tc) + log2(ct / tt)) / 2, (log2(cc / ct) + log2(tc / tt)) / 2)
}
e2_results <- read_result(file.path(measurement, "e2_summary.csv"))
e2_info <- read_result(file.path(measurement, "e2_information.csv"))
decomp_rows <- read_result(file.path(measurement, "phase6_decomposition.csv"))
moment_rows <- read_result(file.path(context, "phase2_moment_estimator.csv"))
moment_genes <- read_result(file.path(context, "phase2_moment_gene_level.csv"))
contrast_rows <- read_result(file.path(measurement, "phase5_r848_vs_ifnb.csv"))
distribution_rows <- read_result(file.path(assay, "levels_panel_ifnb_halves.csv"))
convergence_rows <- read_result(file.path(assay, "convergence_panel_ifnb_measurement_aware.csv"))
v6_rows <- read_result(file.path(extensions, "ws1_decomposition.csv"))
donor_scores <- list()
primary_delta <- list()
RNGkind("L'Ecuyer-CMRG")
for (lineage in lineages) {
  p_control <- get_profiles(primary, lineage, "C")
  p_treated <- get_profiles(primary, lineage, "B")
  norm <- primary_norm[[lineage]]
  individual <- function(p) {
    cbind(panel_score(norm$full, core, p),
          panel_score(norm$halves[[1]]$logcpm, core, p),
          panel_score(norm$halves[[2]]$logcpm, core, p))
  }
  control <- individual(p_control)
  treated <- individual(p_treated)
  donors <- distribution_rows[distribution_rows$lineage == lineage, ]
  donors <- donors[match(as.character(primary), donors$donor), ]
  check(paste(lineage, "donor and half scores"), cbind(control, treated), as.matrix(donors[c("B", "B1", "B2", "S", "S1", "S2")]))
  primary_delta[[lineage]] <- treated[, 1] - control[, 1]
  signal <- function(x) cov(x[, 2], x[, 3])
  values <- function(i) {
    a <- control[i, , drop = FALSE]
    b <- treated[i, , drop = FALSE]
    cross <- c(signal(a), signal(b))
    c(convergence(a[, 1], b[, 1]), if (all(cross > 0)) log2(cross[1] / cross[2]) else NA_real_)
  }
  estimates <- values(seq_along(primary))
  pool_adjusted <- convergence(residuals(lm(control[, 1] ~ factor(donors$pool_C))),
                               residuals(lm(treated[, 1] ~ factor(donors$pool_S))))
  pm_p <- pitman_morgan(control[, 1], treated[, 1])
  expected <- convergence_rows[convergence_rows$lineage == lineage, ]
  check(paste(lineage, "observed and shared convergence"), c(estimates, pool_adjusted, pm_p),
        unlist(expected[c("C", "C_signal", "C_pool_adjusted", "pitman_morgan_p")]))
  set.seed(142857L)
  boot <- boot_ratio(length(primary), values)
  emit(paste(lineage, "observed C and new bootstrap interval"), c(estimates[1], quantiles(boot[1, ]), pm_p))
  emit(paste(lineage, "shared C and new bootstrap interval (undefined fraction)"),
       c(estimates[2], quantiles(boot[2, ]), mean(is.na(boot[2, ]))))

  calculation <- function(p) {
    observed <- cov(t(norm$full[core, p]))
    shared <- cross_cov(norm$halves, core, p)
    list(observed = observed, shared = shared, components = c(decomposition(observed), decomposition(shared)))
  }
  control_cov <- calculation(p_control)
  treated_cov <- calculation(p_treated)
  decomposition_cols <- c("var_programme", "genewise_term", "covariance_term",
                          "shared_programme", "shared_genewise", "shared_covariance")
  decomp <- decomp_rows[decomp_rows$lineage == lineage & decomp_rows$programme == "panel_10" &
                          decomp_rows$donors == "D10", ]
  check(paste(lineage, "control variance decomposition"), control_cov$components, unlist(decomp[decomp$cond == "C", decomposition_cols]))
  check(paste(lineage, "treated variance decomposition"), treated_cov$components, unlist(decomp[decomp$cond == "B", decomposition_cols]))
  emit(paste(lineage, "resting programme, diagonal, off-diagonal, off-diagonal share"),
       c(control_cov$components[1:3], control_cov$components[3] / control_cov$components[1]))
  split <- shapley(control_cov$observed, treated_cov$observed)
  row <- v6_rows[v6_rows$stim == "B" & v6_rows$lineage == lineage & v6_rows$programme == "panel_10", ]
  check(paste(lineage, "v6 total Shapley split"), split, unlist(row[row$mode == "total", c("delta", "delta_D", "delta_R")]))
  min_eigen <- function(x) min(eigen(cov2cor(x), symmetric = TRUE, only.values = TRUE)$values)
  eigenvalues <- c(min_eigen(control_cov$shared), min_eigen(treated_cov$shared))
  stopifnot(any(eigenvalues < -1e-8), is.na(row$delta[row$mode == "noise_corrected"]))
  emit(paste(lineage, "v6 total Shapley split (C, D contribution, R contribution, minimum shared-matrix eigenvalues)"),
       c(split, eigenvalues))

  extract <- function(p) {
    lapply(norm$halves, function(part) {
      list(counts = part$counts[core, p], exposure = part$exposure[p],
           rates = sweep(part$counts[core, p], 2, part$exposure[p], "/"))
    })
  }
  raw_control <- extract(p_control)
  raw_treated <- extract(p_treated)
  rate_variance <- function(raw, i) {
    rates1 <- raw[[1]]$rates[, i, drop = FALSE]
    rates2 <- raw[[2]]$rates[, i, drop = FALSE]
    by_gene <- diag(cov(t(rates1), t(rates2)))
    sum(by_gene / (rowMeans(rates1) * rowMeans(rates2)))
  }
  moment_stat <- function(i) {
    a <- rate_variance(raw_control, i)
    b <- rate_variance(raw_treated, i)
    if (a > 0 && b > 0) log2(a / b) else NA_real_
  }
  mom <- moment_stat(seq_along(primary))
  mg <- moment_genes[moment_genes$case == "panel_10 B" & moment_genes$lineage == lineage, ]
  e3 <- with(mg, log2(sum(sigma2_E3_C) / sum(sigma2_E3_S)))
  row <- moment_rows[moment_rows$case == "panel_10 B" & moment_rows$lineage == lineage, ]
  check(paste(lineage, "moment and E3 estimators"), c(mom, e3), unlist(row[c("C_mom", "C_count_sum_E3")]))
  set.seed(922L)
  mom_boot <- boot_ratio(length(primary), moment_stat)
  emit(paste(lineage, "split-count moment and new bootstrap interval (undefined fraction)"),
       c(mom, quantiles(mom_boot), mean(is.na(mom_boot))))
  emit(paste(lineage, "E3 saved model variance ratio"), e3)

  control_expected <- apply(cbind(raw_control[[1]]$rates, raw_control[[2]]$rates), 1, median) *
    mean(c(raw_control[[1]]$exposure, raw_control[[2]]$exposure))
  stim_median <- apply(cbind(raw_treated[[1]]$counts, raw_treated[[2]]$counts), 1, median)
  q <- pmin(1, control_expected / pmax(stim_median, 1e-9))
  matched <- control_expected >= 2
  info <- e2_info[e2_info$lineage == lineage & e2_info$programme == "panel_10" & e2_info$stim == "B", ]
  info <- info[match(core, info$gene), ]
  check(paste(lineage, "E2 retention"), c(control_expected, q, matched), c(info$ctrl_expected_count_half, info$q, info$information_matchable))
  q <- q[matched]
  for (pc in c(.5, 1, 2)) {
    e2_score <- function(y, exposure, retention) {
      colMeans(log2(1e6 * sweep(sweep(y + pc, 2, exposure, "/"), 1, retention, "/")))
    }
    full_score <- function(parts, retention) {
      e2_score(parts[[1]]$counts + parts[[2]]$counts,
               parts[[1]]$exposure + parts[[2]]$exposure, retention)
    }
    selected_control <- lapply(raw_control, function(part) {
      part$counts <- part$counts[matched, , drop = FALSE]
      part
    })
    baseline <- full_score(selected_control, 1)
    control_halves <- lapply(selected_control, function(part) e2_score(part$counts, part$exposure, 1))
    draws <- sapply(seq_len(20), function(draw) {
      set.seed(20261127L + draw)
      thinned <- lapply(raw_treated, function(part) {
        counts <- part$counts[matched, , drop = FALSE]
        part$counts <- matrix(rbinom(length(counts), counts, q), nrow = nrow(counts))
        part
      })
      stim <- full_score(thinned, q)
      stim_halves <- lapply(thinned, function(part) e2_score(part$counts, part$exposure, q))
      shared <- cov(stim_halves[[1]], stim_halves[[2]])
      c(convergence(baseline, stim),
        if (shared > 0) log2(cov(control_halves[[1]], control_halves[[2]]) / shared) else NA_real_,
        var(stim_halves[[1]] - stim_halves[[2]]) / 4)
    })
    estimate <- apply(draws, 1, median, na.rm = TRUE)
    ceiling <- log2(var(baseline) / estimate[3])
    row <- e2_results[e2_results$lineage == lineage & e2_results$programme == "panel_10" &
                        e2_results$stim == "B" & e2_results$pseudocount == pc, ]
    check(paste(lineage, "E2 resampling at pseudocount", pc), c(estimate, ceiling), unlist(row[c("C_obs_E2_median", "C_shared_E2_median",
                                                    "noise_S_E2", "ceiling_C_obs_E2")]))
    emit(paste(lineage, "E2 matched genes, pseudocount, observed C, shared C, ceiling"),
         c(sum(matched), pc, estimate[1:2], ceiling))
  }

  joint <- common_norm[[lineage]]
  p_beta <- get_profiles(common, lineage, "B")
  p_r848 <- get_profiles(common, lineage, "R")
  p_base <- get_profiles(common, lineage, "C")
  for (programme in c("panel_10", "hallmark_ifna_minus_panel")) {
    genes <- if (programme == "panel_10") core else second_programme
    beta <- panel_score(joint$full, genes, p_beta)
    r848 <- panel_score(joint$full, genes, p_r848)
    diff <- r848 - beta
    shared_l <- function(p) sum(cross_cov(joint$halves, genes, p)) / length(genes)^2
    estimate <- c(summarise_delta(diff)[1:4], tost(diff), convergence(r848, beta),
                  log2(shared_l(p_r848) / shared_l(p_beta)))
    row <- contrast_rows[contrast_rows$programme == programme & contrast_rows$lineage == lineage, ]
    check(paste(lineage, programme, "R848-B contrast"), estimate, unlist(row[c("n", "mean_diff_R_minus_beta", "diff_lo", "diff_hi",
                                         "tost_p", "L", "L_shared")]))
    emit(paste(lineage, programme, "R minus B (n, difference, t interval, TOST p, L, shared L)"), estimate)
    set.seed(7816L)
    contrast_boot <- boot_ratio(length(common), function(i) convergence(r848[i], beta[i]))
    emit(paste(lineage, programme, "R versus B observed L, fresh bootstrap interval"), c(estimate[6], quantiles(contrast_boot)))
    if (programme == "panel_10") {
      donor_scores[[lineage]] <- data.frame(donor = common, lineage = lineage,
                                           baseline = panel_score(joint$full, genes, p_base),
                                           code_B = beta, code_R = r848, row.names = NULL)
    }
  }
}
theta <- summarise_delta(primary_delta$mono - primary_delta$nk)
theta_row <- read_result(file.path(assay, "theta_pool_aware.csv"))
check("GSE181897 theta", theta, unlist(theta_row[c("n", "theta", "ci_lower", "ci_upper", "n_positive")]))
emit("GSE181897 paired theta (n, estimate, t interval, positives)", theta)

if (length(args) == 1L) write.csv(do.call(rbind, donor_scores), args[1], row.names = FALSE)
cat("All numerical reconciliation assertions passed. Treatment labels and upstream cache construction were outside this check.\n")
