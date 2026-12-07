source("analysis/presentation/utils_publication.R")

OUT <- "results/presentation"
individual_exports <- "--individual-exports" %in% commandArgs(trailingOnly = TRUE)
rd <- function(...) utils::read.csv(file.path(...), stringsAsFactors = FALSE)
state <- "results/stimulated-state"
lineage_factor <- function(x) factor(LINEAGE[x], levels = unname(LINEAGE))
t_interval <- function(x) mean(x) + c(-1, 1) * stats::qt(0.975, length(x) - 1) * stats::sd(x) / sqrt(length(x))
paired_theme <- theme(panel.grid.major.y = element_line(colour = PAL[["grid"]], linewidth = 0.25))
tables <- list()
uses <- function(name, ...) tables[[name]] <<- c(tables[[name]], ...)

levels_beta <- rd(state, "gse181897-audit", "levels_panel_ifnb_halves.csv")
mono <- subset(levels_beta, lineage == "mono")
nk <- subset(levels_beta, lineage == "nk")
stopifnot(identical(mono$donor, nk$donor))
pool <- rd(state, "gse181897-audit", "theta_pool_aware.csv")
gse181897 <- data.frame(donor = mono$donor, D_B = mono$B - nk$B, D_S = mono$S - nk$S)
gse181897$delta <- gse181897$D_S - gse181897$D_B
stopifnot(abs(mean(gse181897$delta) - pool$theta) < 1e-12, sum(gse181897$delta > 0) == pool$n_positive)

decomposition <- subset(rd("results/sbs2026/baseline/decomposition_by_donor.csv"), transformation == "prior2" & gene_set == "panel_10")
stopifnot(max(abs(decomposition$delta - (decomposition$D_S - decomposition$D_B))) < 1e-9)
cohort_meta <- data.frame(
  code = c("GSE96583", "GSE181897", "HIRISA_separated", "GSE226572_4h", "GSE226572_24h", "HCD"),
  name = c("GSE96583", "GSE181897", "HIRISA", "GSE226572", "GSE226572", "Cytokine Dictionary"),
  setting = c("6 h, SLE PBMC", "9 h, PBMC", "21 h, separated cells", "4 h, PBMC", "24 h, PBMC", "24 h, PBMC")
)
cohort_donors <- rbind(decomposition[, c("cohort", "donor", "D_B", "D_S", "delta")],
                       data.frame(cohort = "GSE181897", donor = as.character(gse181897$donor), gse181897[, c("D_B", "D_S", "delta")]))
stopifnot(setequal(cohort_donors$cohort, cohort_meta$code))
n_by_cohort <- table(cohort_donors$cohort)[cohort_meta$code]
cohort_meta$label <- sprintf("%s, %s, n = %d", cohort_meta$name, cohort_meta$setting, as.integer(n_by_cohort))
cohort_donors$cohort <- factor(cohort_meta$label[match(cohort_donors$cohort, cohort_meta$code)], rev(cohort_meta$label))
primary_contrast <- rd("results/primary-contrast/primary-estimate/donor_contrasts.csv")
stopifnot(max(abs(sort(primary_contrast$delta) - sort(cohort_donors$delta[grepl("^GSE96583", cohort_donors$cohort)]))) < 1e-9)
uses("monocyte_nk_contrast", "primary-contrast/primary-estimate/donor_contrasts.csv", "sbs2026/baseline/decomposition_by_donor.csv", "stimulated-state/gse181897-audit/levels_panel_ifnb_halves.csv", "stimulated-state/gse181897-audit/theta_pool_aware.csv")

summarise_t <- function(d, value, by) do.call(rbind, lapply(split(d, d[by], drop = TRUE), function(z) {
  ci <- t_interval(z[[value]])
  data.frame(z[1, by, drop = FALSE], estimate = mean(z[[value]]), lo = ci[1], hi = ci[2], positive = sum(z[[value]] > 0), n = nrow(z))
}))

donor_forest <- function(d, s, x_label) {
  ggplot(d, aes(value, cohort)) + ref_line() +
    geom_point(position = position_jitter(height = 0.12, width = 0, seed = 1), colour = PAL[["reference"]], size = 0.9) +
    geom_errorbar(data = s, aes(xmin = lo, xmax = hi, y = cohort), inherit.aes = FALSE, orientation = "y", width = 0.25, linewidth = 0.4, colour = PAL[["primary"]]) +
    geom_point(data = s, aes(estimate, cohort), inherit.aes = FALSE, shape = 23, size = 1.8, fill = PAL[["primary"]], colour = "white", stroke = 0.3) +
    labs(x = x_label, y = NULL) + theme_publication()
}

contrast_donors <- transform(cohort_donors, value = delta)
contrast_summary <- summarise_t(contrast_donors, "value", "cohort")
figure <- list()
side_labels <- function(f, labels) scale_y_discrete(sec.axis = dup_axis(labels = function(x) unname(labels[if (is.numeric(x)) levels(f)[x] else as.character(x)])))
contrast_labels <- setNames(sprintf("%+.2f  %d/%d", contrast_summary$estimate, contrast_summary$positive, contrast_summary$n), as.character(contrast_summary$cohort))
figure$monocyte_nk_contrast <- donor_forest(contrast_donors, contrast_summary, AXIS$contrast) +
  side_labels(contrast_summary$cohort, contrast_labels) +
  theme(axis.line.y.right = element_blank(), axis.ticks.y.right = element_blank())

parts <- c(D_B = "Untreated", D_S = STIM[["ifnb"]], delta = "Induction")
parts_long <- do.call(rbind, lapply(names(parts), function(q) data.frame(cohort = cohort_donors$cohort, part = parts[[q]], value = cohort_donors[[q]])))
parts_long$part <- factor(parts_long$part, parts)
parts_summary <- summarise_t(parts_long, "value", c("cohort", "part"))
figure$lineage_difference_decomposition <- donor_forest(parts_long, parts_summary, "Monocyte − NK difference (log₂ CPM)") +
  facet_wrap(~part, nrow = 1)
tables$lineage_difference_decomposition <- tables$monocyte_nk_contrast

beta_long <- rbind(data.frame(levels_beta[, c("donor", "lineage")], arm = STIM[["untreated"]], score = levels_beta$B),
                   data.frame(levels_beta[, c("donor", "lineage")], arm = STIM[["ifnb"]], score = levels_beta$S))
beta_long$arm <- factor(beta_long$arm, STIM[c("untreated", "ifnb")])
beta_long$lineage <- lineage_factor(beta_long$lineage)
paired_plot <- function(d, colours) {
  ggplot(d, aes(arm, score, group = donor)) +
    geom_line(colour = PAL[["reference"]], linewidth = 0.25, alpha = 0.7) +
    geom_point(aes(colour = arm), size = 0.8) +
    scale_colour_manual(values = colours, guide = "none") +
    labs(x = NULL, y = AXIS$score) + theme_publication() + paired_theme
}
figure$donor_scores_untreated_ifnb <- paired_plot(beta_long, STIM_COLOURS) + facet_wrap(~lineage, nrow = 1)
uses("donor_scores_untreated_ifnb", "stimulated-state/gse181897-audit/levels_panel_ifnb_halves.csv")

audit <- function(n) rd(state, "gse181897-audit", paste0(n, ".csv"))
measurement <- function(n) rd(state, "measurement", paste0(n, ".csv"))
cv <- audit("convergence_panel_ifnb_measurement_aware")
old <- subset(audit("thinning"), mode == "panel" & stat == "C")
e1 <- subset(measurement("e1_summary"), pseudocount == 0.5 & grepl("exposure-aware", readout))
e2 <- subset(measurement("e2_summary"), programme == "panel_10" & stim == "B" & pseudocount == 0.5)
e3 <- subset(measurement("e3_summary"), programme == "panel_10" & stim == "B" & variant == "primary")
stopifnot(all(measurement("e4_gates")$E2_gate), all(measurement("e4_gates")$E3_gate))
moment <- subset(rd(state, "context", "phase2_moment_estimator.csv"), case == "panel_10 B")
methods <- c("Observed", "Split-cell shared signal", "Thinning, original", "Matched depth (E1)", "Matched information (E2)",
             "Count model (E3)", "Split-cell moments (C_mom)")
row <- function(d, m, centre, lo, hi, interval = "Donor bootstrap") data.frame(lineage = d$lineage, method = m, estimate = d[[centre]], lo = d[[lo]], hi = d[[hi]], interval = interval)
ladder <- rbind(row(cv, methods[1], "C", "C_lower", "C_upper"), row(cv, methods[2], "C_signal", "C_signal_lower", "C_signal_upper"),
                row(old, methods[3], "median", "q025", "q975", "Draw 2.5–97.5%"), row(e1, methods[4], "C_obs_median", "C_obs_min", "C_obs_max", "Draw minimum–maximum"),
                row(e2, methods[5], "C_obs_E2_median", "C_obs_E2_boot_lo", "C_obs_E2_boot_hi"), row(e3, methods[6], "C_count_sum", "boot_lo", "boot_hi"),
                row(moment, methods[7], "C_mom", "C_mom_lo", "C_mom_hi"))
unstable <- e3$lineage[e3$boot_any_boundary > 0.5]
ladder$status <- ifelse(ladder$method == methods[6] & ladder$lineage %in% unstable, "Unstable", "Estimate")
ceiling_rows <- data.frame(lineage = lineage_factor(e2$lineage), method = factor(methods[5], rev(methods)), ceiling = e2$ceiling_C_obs_E2)
ladder$lineage <- lineage_factor(ladder$lineage)
ladder$method <- factor(ladder$method, rev(methods))
dodge <- position_dodge(width = 0.55)
figure$variance_reduction_estimators <- ggplot(ladder, aes(estimate, method, colour = lineage, group = lineage)) + ref_line() +
  geom_errorbar(aes(xmin = lo, xmax = hi, linetype = interval), orientation = "y", width = 0, linewidth = 0.4, position = dodge) +
  geom_point(aes(shape = status), size = 1.4, stroke = 0.5, fill = "white", position = dodge) +
  geom_point(data = ceiling_rows, aes(ceiling, method, colour = lineage, group = lineage, shape = "Information ceiling"), inherit.aes = FALSE, size = 1.4, position = dodge) +
  scale_colour_manual(values = LINEAGE_COLOURS) + scale_shape_manual(values = c(Estimate = 16, Unstable = 21, "Information ceiling" = 4)) +
  scale_linetype_manual(values = c("Donor bootstrap" = "solid", "Draw 2.5–97.5%" = "dotted", "Draw minimum–maximum" = "dashed")) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2), linetype = guide_legend(order = 3)) +
  labs(x = AXIS$convergence, y = NULL) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
uses("variance_reduction_estimators", "stimulated-state/gse181897-audit/convergence_panel_ifnb_measurement_aware.csv", "stimulated-state/gse181897-audit/thinning.csv",
     "stimulated-state/measurement/e1_summary.csv", "stimulated-state/measurement/e2_summary.csv", "stimulated-state/measurement/e3_summary.csv",
     "stimulated-state/measurement/e4_gates.csv", "stimulated-state/context/phase2_moment_estimator.csv")

source("analysis/stimulated-state/utils_gse181897.R")
common <- eligible(10, c("C", "B", "R"))
joint <- norm_set(common, c("C", "B", "R"))
sets <- list(panel_10 = intersect(CORE, rownames(joint$Y)), hallmark_ifna_minus_panel = intersect(setdiff(IFNA, CORE), Reduce(intersect, joint$keep)))
ligand <- subset(measurement("phase5_r848_vs_ifnb"), lineage == "nk")
programme_labels <- setNames(c("Ten-gene ISG panel", sprintf("Hallmark IFN-α minus panel (%d genes)", length(sets[[2]]))), names(sets))
nk_ligand <- do.call(rbind, lapply(names(sets), function(p) {
  b <- levels_of(joint, sets[[p]], "B", common, "nk")
  r <- levels_of(joint, sets[[p]], "R", common, "nk")
  ref <- ligand[ligand$programme == p, ]
  stopifnot(identical(b$donor, r$donor), length(common) == ref$n,
            max(abs(c(mean(b$S), mean(r$S), log2(stats::var(r$S) / stats::var(b$S))) - unlist(ref[, c("mean_S_beta", "mean_S_R848", "L")]))) < 1e-11)
  rbind(data.frame(donor = b$donor, arm = STIM[["ifnb"]], score = b$S, programme = programme_labels[[p]]),
        data.frame(donor = r$donor, arm = STIM[["r848"]], score = r$S, programme = programme_labels[[p]]))
}))
nk_ligand$arm <- factor(nk_ligand$arm, STIM[c("ifnb", "r848")])
nk_ligand$programme <- factor(nk_ligand$programme, unname(programme_labels))
figure$nk_ifnb_r848_scores <- paired_plot(nk_ligand, STIM_COLOURS) + facet_wrap(~programme, nrow = 1) +
  labs(y = paste("NK", AXIS$score))
ligand$label <- factor(programme_labels[ligand$programme], rev(unname(programme_labels)))
figure$ifnb_r848_variance_ratio <- ggplot(ligand, aes(L, label)) + ref_line() +
  geom_errorbar(aes(xmin = L_lo, xmax = L_hi), orientation = "y", width = 0, linewidth = 0.4, colour = PAL[["primary"]]) +
  geom_point(shape = 23, size = 1.8, fill = PAL[["primary"]], colour = "white", stroke = 0.3) +
  labs(x = paste("NK", sub("V", "v", AXIS$stimulus_ratio)), y = NULL) + theme_publication()
uses("nk_ifnb_r848_scores", "stimulated-state/measurement/phase5_r848_vs_ifnb.csv", "cache: GSE181897 pseudobulk via utils_gse181897.R")
uses("ifnb_r848_variance_ratio", "stimulated-state/measurement/phase5_r848_vs_ifnb.csv")

rest <- subset(rd(state, "context", "phase8_absolute_decomposition.csv"), donors == "D10" & cond %in% c("C", "B") & quantity == "coordination_term")
rest$condition <- factor(ifelse(rest$cond == "C", STIM[["untreated"]], STIM[["ifnb"]]), STIM[c("ifnb", "untreated")])
rest$lineage <- lineage_factor(rest$lineage)
stopifnot(all(rest$boot_lo > 0), all(rest$coherent_median > 0))
figure$resting_coordination <- ggplot(rest, aes(observed, condition, colour = lineage)) +
  geom_segment(aes(x = coherent_median, xend = coherent_q95, yend = condition), colour = PAL[["reference"]], linewidth = 1.6) +
  geom_errorbar(aes(xmin = boot_lo, xmax = boot_hi), orientation = "y", width = 0, linewidth = 0.4) +
  geom_point(size = 1.4) + facet_wrap(~lineage, ncol = 1) +
  scale_x_log10() + scale_colour_manual(values = LINEAGE_COLOURS, guide = "none") +
  labs(x = "Between-gene covariance term (log₂ CPM²)", y = NULL) + theme_publication()
uses("resting_coordination", "stimulated-state/context/phase8_absolute_decomposition.csv")

shape <- subset(rd(state, "extensions", "ws1_decomposition.csv"), programme == "panel_10" & stim == "B" & mode == "total")
stopifnot(max(abs(shape$delta - shape$delta_D - shape$delta_R)) < 1e-12)
terms <- c("Gene-wise variance", "Inter-gene correlation")
components <- rbind(data.frame(lineage = shape$lineage, term = terms[1], value = shape$delta_D, lo = shape$delta_D_lo, hi = shape$delta_D_hi),
                    data.frame(lineage = shape$lineage, term = terms[2], value = shape$delta_R, lo = shape$delta_R_lo, hi = shape$delta_R_hi))
components$lineage <- lineage_factor(components$lineage)
components$term <- factor(components$term, rev(terms))
figure$variance_reduction_components <- ggplot(components, aes(value, term, colour = lineage)) + ref_line() +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 0.4) + geom_point(size = 1.4) +
  facet_wrap(~lineage, ncol = 1) + scale_colour_manual(values = LINEAGE_COLOURS, guide = "none") +
  labs(x = "Contribution to variance reduction (log₂)", y = NULL) + theme_publication()
uses("variance_reduction_components", "stimulated-state/extensions/ws1_decomposition.csv")

blood <- function(n) rd(state, "gse85176", paste0(n, ".csv"))
wb <- blood("levels_by_donor")
wb_c <- subset(blood("convergence"), programme == "primary" & normalisation == "normalisation_primary" & stim == "B")
stopifnot(nrow(wb) == wb_c$n, abs(log2(stats::var(wb$null) / stats::var(wb$ifnb)) - wb_c$C) < 1e-12)
wb_long <- rbind(data.frame(donor = wb$donor, arm = STIM[["untreated"]], score = wb$null), data.frame(donor = wb$donor, arm = STIM[["ifnb"]], score = wb$ifnb))
wb_long$arm <- factor(wb_long$arm, STIM[c("untreated", "ifnb")])
figure$whole_blood_scores <- paired_plot(wb_long, STIM_COLOURS) + labs(y = "ISG score (log₂ NanoString)")
uses("whole_blood_scores", "stimulated-state/gse85176/levels_by_donor.csv", "stimulated-state/gse85176/convergence.csv")

sim <- subset(rd(state, "extensions", "ws3_attenuation.csv"), programme == "gse85176_primary")
sim_labels <- c("Whole blood", "Fixed shares", "Donor-specific shares", "Permuted shares, paired", "Permuted shares, independent")
attenuation <- data.frame(
  estimate = c(wb_c$C, sim$C_fixed, sim$C_observed, sim$C_perm_paired_median, sim$C_perm_indep_median),
  lo = c(wb_c$C_lo, sim$C_fixed_lo, sim$C_observed_lo, sim$C_perm_paired_lo, sim$C_perm_indep_lo),
  hi = c(wb_c$C_hi, sim$C_fixed_hi, sim$C_observed_hi, sim$C_perm_paired_hi, sim$C_perm_indep_hi),
  kind = c("Measured", rep("Simulated", 4)), interval = c(rep("Donor bootstrap", 3), rep("Permutation range", 2)),
  label = factor(sim_labels, rev(sim_labels)))
figure$synthetic_bulk_attenuation <- ggplot(attenuation, aes(estimate, label, colour = kind)) + ref_line() +
  geom_errorbar(aes(xmin = lo, xmax = hi, linetype = interval), orientation = "y", width = 0, linewidth = 0.4) +
  geom_point(aes(shape = kind), size = 1.4) +
  scale_colour_manual(values = c(Measured = PAL[["measured"]], Simulated = PAL[["simulated"]])) +
  scale_shape_manual(values = c(Measured = 16, Simulated = 17)) +
  scale_linetype_manual(values = c("Donor bootstrap" = "solid", "Permutation range" = "dotted")) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  labs(x = AXIS$convergence, y = NULL) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
uses("synthetic_bulk_attenuation", "stimulated-state/gse85176/convergence.csv", "stimulated-state/extensions/ws3_attenuation.csv")

hcd <- subset(rd("results/cytokine-dictionary/estimates.csv"), control %in% c("pooled_PBS", "mean_of_6_single_PBS_wells"))
transforms <- c(prior2 = "Prior count 2", prior0.5 = "Prior count 0.5", log2_cpm1 = "log₂(CPM + 1)", tmm_ifn_excluded = "TMM without IFN genes")
hcd$label <- paste0(transforms[hcd$transformation], ifelse(hcd$control == "pooled_PBS", "", ", single-well control"))
hcd$label <- factor(hcd$label, rev(unique(hcd$label[order(hcd$control != "pooled_PBS", match(hcd$transformation, names(transforms)))])))
gene_sets <- c(panel_10 = "Ten-gene panel", hallmark_93 = "Hallmark IFN-α (93)", hallmark_minus_panel_88 = "Hallmark minus panel (88)")
hcd$gene_set <- factor(gene_sets[hcd$gene_set], gene_sets)
hcd$primary <- hcd$transformation == "prior2" & hcd$control == "pooled_PBS"
figure$hcd_specification_sensitivity <- ggplot(hcd, aes(theta, label, colour = primary)) + ref_line() +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0, linewidth = 0.4) + geom_point(size = 1.4) +
  facet_wrap(~gene_set, nrow = 1) + scale_colour_manual(values = c(`TRUE` = PAL[["primary"]], `FALSE` = PAL[["secondary"]]), guide = "none") +
  labs(x = AXIS$contrast, y = NULL) + theme_publication()
uses("hcd_specification_sensitivity", "cytokine-dictionary/estimates.csv")

subtype <- subset(rd("results/subtypes/subtype_contrasts.csv"), !is.na(theta))
contrasts <- c(Mono_vs_NK = "All monocytes vs all NK", CD14_vs_NK = "CD14 monocytes vs all NK", CD14_vs_NK_bright = "CD14 vs CD56-bright NK",
               CD14_vs_NK_dim = "CD14 vs CD56-dim NK", CD16_vs_NK = "CD16 monocytes vs all NK")
subtype$contrast <- factor(contrasts[subtype$contrast], rev(contrasts))
subtype$transformation <- factor(c(prior2 = "Prior count 2", log2_cpm1 = "log₂(CPM + 1)")[subtype$transformation], c("Prior count 2", "log₂(CPM + 1)"))
subtype$cohort <- factor(ifelse(subtype$cohort == "HCD", "Cytokine Dictionary", subtype$cohort))
subtype$cohort_n <- sprintf("%s (n = %s)", subtype$cohort, ave(subtype$n_donors, subtype$cohort, FUN = function(n) if (length(unique(n)) == 1) n[1] else paste(range(n), collapse = "–")))
figure$lineage_subtype_sensitivity <- ggplot(subtype, aes(theta, contrast, colour = transformation)) + ref_line() +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(size = 1.2, position = position_dodge(0.5)) + facet_wrap(~cohort_n, scales = "free_x") +
  scale_colour_manual(values = c(PAL[["primary"]], PAL[["secondary"]])) +
  labs(x = AXIS$contrast, y = NULL) + theme_publication()
uses("lineage_subtype_sensitivity", "subtypes/subtype_contrasts.csv")

routes <- data.frame(x = rep(c(1, 3.1, 5.3, 7.6), 2), y = rep(c(2, 1), each = 4),
                     text = c("IFN-β", "IFNAR1/IFNAR2", "JAK1/TYK2\nSTAT1/STAT2/IRF9", "ISG transcription", "R848", "TLR7/TLR8", "Accessory-cell\nsignals", "NK ISG response"),
                     stimulus = rep(c("ifnb", "r848"), each = 4))
arrows <- data.frame(x = c(1.55, 3.95, 6.35, 1.55, 3.95, 6.3), xend = c(2.25, 4.45, 6.85, 2.25, 4.45, 6.85), y = c(2, 2, 2, 1, 1, 1),
                     hypothesised = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
figure$ifn_route_schematic <- ggplot(routes, aes(x, y)) +
  geom_label(aes(label = text, colour = stimulus), family = FONT, size = 6.5 / .pt, lineheight = 0.9, linewidth = 0.4, label.padding = unit(1.5, "mm"), fill = "white") +
  geom_segment(data = arrows, aes(xend = xend, yend = y, linetype = hypothesised), colour = PAL[["secondary"]], linewidth = 0.35,
               arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed")) +
  scale_colour_manual(values = c(ifnb = PAL[["ifnb"]], r848 = PAL[["r848"]]), guide = "none") +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), labels = c("Established", "Hypothesised")) +
  coord_cartesian(xlim = c(0.4, 8.4), ylim = c(0.55, 2.45), expand = FALSE) +
  theme_void(base_family = FONT, base_size = 7) + theme(legend.position = "bottom", legend.title = element_blank(), plot.background = element_rect(fill = "white", colour = NA))
tables$ifn_route_schematic <- "none (conceptual)"

steps <- data.frame(x = rep(c(1, 2.9, 4.9, 7.1), 2), y = rep(c(2, 1), each = 4), lineage = rep(c("mono", "nk"), each = 4),
                    text = c("Classical\nmonocytes", "Untreated B\nIFN-β S", "R = S − B\n(10 ISGs)", "δ = R_mono − R_NK", "NK cells", "Untreated B\nIFN-β S", "R = S − B\n(10 ISGs)", ""))
steps <- steps[steps$text != "", ]
steps$y[steps$text == "δ = R_mono − R_NK"] <- 1.5
steps$lineage[steps$text == "δ = R_mono − R_NK"] <- "contrast"
flow <- data.frame(x = c(1.6, 3.7, 1.6, 3.7, 5.7, 5.7), xend = c(2.2, 4.25, 2.2, 4.25, 6.0, 6.0), y = c(2, 2, 1, 1, 2, 1), yend = c(2, 2, 1, 1, 1.6, 1.4))
figure$induction_contrast_schematic <- ggplot(steps, aes(x, y)) +
  geom_segment(data = flow, aes(xend = xend, yend = yend), colour = PAL[["secondary"]], linewidth = 0.35, arrow = grid::arrow(length = unit(1.2, "mm"), type = "closed")) +
  geom_label(aes(label = text, colour = lineage), family = FONT, size = 6.5 / .pt, lineheight = 0.9, linewidth = 0.4, label.padding = unit(1.5, "mm"), fill = "white") +
  scale_colour_manual(values = c(mono = PAL[["mono"]], nk = PAL[["nk"]], contrast = PAL[["primary"]]), guide = "none") +
  coord_cartesian(xlim = c(0.3, 8.1), ylim = c(0.55, 2.45), expand = FALSE) +
  theme_void(base_family = FONT, base_size = 7) + theme(plot.background = element_rect(fill = "white", colour = NA))
tables$induction_contrast_schematic <- "none (conceptual)"

signed_paired <- function(d, m) {
  ggplot(d, aes(arm, delta)) + ref_line(axis = "y") +
    geom_line(aes(group = donor), colour = PAL[["reference"]], linewidth = 0.25) +
    geom_point(aes(colour = sign_label(delta)), size = 0.9) +
    geom_errorbar(data = m, aes(x = arm, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.08, linewidth = 0.4, colour = PAL[["primary"]]) +
    geom_point(data = m, aes(arm, estimate), inherit.aes = FALSE, shape = 23, size = 1.8, fill = PAL[["primary"]], colour = "white", stroke = 0.3) +
    scale_colour_manual(values = SIGN_COLOURS, drop = FALSE) +
    labs(x = NULL, y = AXIS$contrast) + theme_publication() + paired_theme
}
fixed <- utils::read.csv("results/primary-contrast/fixed-offset-measurement/fixed_offset_donor_contrasts.csv", colClasses = c(donor = "character"))
fixed_summary <- rd("results/primary-contrast/fixed-offset-measurement/fixed_offset_summary.csv")
fixed_specs <- c("edgeR logCPM, prior count 2 (primary)" = "Primary", "log2(CPM + 1), fixed offset" = "Fixed offset")
fixed_summary <- fixed_summary[match(names(fixed_specs), fixed_summary$measurement), ]
stopifnot(nrow(fixed) == 8, abs(mean(fixed$delta_primary) - fixed_summary$theta[1]) < 1e-12, abs(mean(fixed$delta_alt) - fixed_summary$theta[2]) < 1e-12,
          identical(fixed$donor[sign(fixed$delta_primary) != sign(fixed$delta_alt)], "1016"))
fixed_long <- rbind(data.frame(donor = fixed$donor, arm = fixed_specs[[1]], delta = fixed$delta_primary), data.frame(donor = fixed$donor, arm = fixed_specs[[2]], delta = fixed$delta_alt))
fixed_long$arm <- factor(fixed_long$arm, fixed_specs)
fixed_means <- data.frame(arm = factor(fixed_specs, fixed_specs), estimate = fixed_summary$theta, lo = fixed_summary$ci_lower, hi = fixed_summary$ci_upper)
figure$fixed_offset_sensitivity <- signed_paired(fixed_long, fixed_means)
uses("fixed_offset_sensitivity", "primary-contrast/fixed-offset-measurement/fixed_offset_donor_contrasts.csv", "primary-contrast/fixed-offset-measurement/fixed_offset_summary.csv")

course <- subset(rd("results/time-course/g3_gamma_by_donor.csv"), setting == "primary")
course_summary <- rd("results/time-course/g3_summary.csv")
course_value <- function(q) as.numeric(course_summary$value[course_summary$quantity == q])
stopifnot(nrow(course) == 3, abs(mean(course$delta_early) - course_value("theta_4h")) < 1e-12, abs(mean(course$delta_late) - course_value("theta_24h")) < 1e-12,
          abs(mean(course$gamma) - course_value("Gamma")) < 1e-12, all(course$gamma > 0))
course_long <- rbind(data.frame(donor = course$donor, arm = "4 h", delta = course$delta_early), data.frame(donor = course$donor, arm = "24 h", delta = course$delta_late))
course_long$arm <- factor(course_long$arm, c("4 h", "24 h"))
course_means <- do.call(rbind, lapply(split(course_long, course_long$arm), function(z) { ci <- t_interval(z$delta); data.frame(arm = z$arm[1], estimate = mean(z$delta), lo = ci[1], hi = ci[2]) }))
figure$time_course_contrast <- signed_paired(course_long, course_means)
uses("time_course_contrast", "time-course/g3_gamma_by_donor.csv", "time-course/g3_summary.csv")

families <- c("IFN-beta" = "Type I IFN", "IFN-alpha1" = "Type I IFN", "IFN-omega" = "Type I IFN", "IFN-epsilon" = "Type I IFN", "IFN-gamma" = "Type II IFN",
              "IFN-lambda1" = "Type III IFN", "IFN-lambda2" = "Type III IFN", "IFN-lambda3" = "Type III IFN", "TNF-alpha" = "Other cytokine", "IL-6" = "Other cytokine", "IL-15" = "Other cytokine")
FAMILY_COLOURS <- c("Type I IFN" = PAL[["ifnb"]], "Type II IFN" = PAL[["ifng"]], "Type III IFN" = PAL[["ifnl"]], "Other cytokine" = PAL[["secondary"]])
cytokine_names <- c("IFN-beta" = "IFN-β", "IFN-alpha1" = "IFN-α1", "IFN-omega" = "IFN-ω", "IFN-epsilon" = "IFN-ε", "IFN-gamma" = "IFN-γ",
                    "IFN-lambda1" = "IFN-λ1", "IFN-lambda2" = "IFN-λ2", "IFN-lambda3" = "IFN-λ3", "TNF-alpha" = "TNF-α", "IL-6" = "IL-6", "IL-15" = "IL-15")
ligands <- subset(rd("results/cytokine-dictionary/ligand_summary.csv"), transformation == "prior2")
stopifnot(setequal(ligands$cytokine, names(families)))
ligands$family <- factor(families[ligands$cytokine], names(FAMILY_COLOURS))
ligands$cytokine <- factor(cytokine_names[ligands$cytokine], rev(cytokine_names))
ligands$induced <- factor(ifelse(ligands$responsive, "Panel induced", "Panel not induced"), c("Panel induced", "Panel not induced"))
figure$ligand_contrasts <- ggplot(ligands, aes(theta, cytokine, colour = family)) + ref_line() +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0, linewidth = 0.4) +
  geom_point(aes(shape = induced), size = 1.4, stroke = 0.5, fill = "white") +
  scale_colour_manual(values = FAMILY_COLOURS) + scale_shape_manual(values = c("Panel induced" = 16, "Panel not induced" = 21)) +
  guides(colour = guide_legend(order = 1, ncol = 2), shape = guide_legend(order = 2, ncol = 2)) +
  labs(x = AXIS$contrast, y = NULL) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
induction <- rbind(data.frame(cytokine = ligands$cytokine, lineage = "mono", R = ligands$mean_R_mono), data.frame(cytokine = ligands$cytokine, lineage = "nk", R = ligands$mean_R_nk))
induction$lineage <- lineage_factor(induction$lineage)
figure$ligand_induction <- ggplot(induction, aes(R, cytokine, fill = lineage)) + ref_line() +
  geom_col(position = position_dodge(0.7, reverse = TRUE), width = 0.65) + scale_fill_manual(values = LINEAGE_COLOURS) +
  labs(x = "Mean ten-gene induction R (log₂)", y = NULL) + theme_publication()
uses("ligand_contrasts", "cytokine-dictionary/ligand_summary.csv")
uses("ligand_induction", "cytokine-dictionary/ligand_summary.csv")

genes <- subset(rd("results/cytokine-dictionary/ligand_gene_lfc.csv"), transformation == "prior2")
genes$cytokine <- factor(cytokine_names[genes$cytokine], cytokine_names)
genes$lineage <- lineage_factor(genes$lineage)
genes$gene <- factor(genes$gene, unique(genes$gene))
genes$donor <- factor(genes$donor, rev(unique(genes$donor[order(as.integer(sub("Donor", "", genes$donor)))])))
lfc_limit <- max(abs(genes$lfc))
figure$ligand_gene_heatmap <- ggplot(genes, aes(gene, donor, fill = lfc)) + geom_tile() +
  facet_grid(cytokine ~ lineage, switch = "y") +
  scale_fill_gradient2(low = PAL[["decrease"]], mid = "white", high = PAL[["increase"]], limits = c(-lfc_limit, lfc_limit), name = "log₂ fold change") +
  labs(x = NULL, y = NULL) + theme_publication() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.y.left = element_text(angle = 0, hjust = 1), strip.placement = "outside", panel.spacing.y = unit(1, "pt"),
        legend.title = element_text(size = 7), legend.key.width = unit(14, "pt"), legend.key.height = unit(5, "pt"))
uses("ligand_gene_heatmap", "cytokine-dictionary/ligand_gene_lfc.csv")

levels_hcd <- rd("results/cytokine-dictionary/baseline_stimulated_levels.csv")
high_baseline <- paste0("Donor", c(1, 3, 4, 10))
stopifnot(all(high_baseline %in% levels_hcd$donor))
levels_hcd$group <- factor(ifelse(levels_hcd$donor %in% high_baseline, "High baseline ISG (4)", "Other donors (8)"), c("High baseline ISG (4)", "Other donors (8)"))
hcd_long <- rbind(data.frame(levels_hcd[, c("donor", "lineage", "group")], arm = STIM[["untreated"]], score = levels_hcd$B),
                  data.frame(levels_hcd[, c("donor", "lineage", "group")], arm = STIM[["ifnb"]], score = levels_hcd$S))
hcd_long$arm <- factor(hcd_long$arm, STIM[c("untreated", "ifnb")])
hcd_long$lineage <- lineage_factor(hcd_long$lineage)
figure$hcd_baseline_groups <- ggplot(hcd_long, aes(arm, score, group = interaction(donor, lineage), colour = lineage)) +
  geom_line(linewidth = 0.25, alpha = 0.6) + geom_point(size = 0.8) + facet_wrap(~group, nrow = 1) +
  scale_colour_manual(values = LINEAGE_COLOURS) +
  labs(x = NULL, y = "Ten-gene score (log₂ CPM + 1)") + theme_publication() + paired_theme
uses("hcd_baseline_groups", "cytokine-dictionary/baseline_stimulated_levels.csv")

phospho <- utils::read.delim("results/signalling/mono_vs_nk_comparison.tsv", stringsAsFactors = FALSE)
phospho <- subset(phospho, protein %in% c("pSTAT1", "pSTAT3", "pSTAT5") & nk_lineage %in% c("NK_CD56lo", "NK_CD56hi"))
stopifnot(all(phospho$n_donors == 1))
subsets <- c(mono = "Classical monocytes", NK_CD56lo = "CD56-low NK", NK_CD56hi = "CD56-high NK")
phospho_long <- rbind(unique(data.frame(phospho[, c("duration", "concentration_U_per_ml", "protein")], subset = "mono", delta = phospho$mono_delta)),
                      data.frame(phospho[, c("duration", "concentration_U_per_ml", "protein")], subset = phospho$nk_lineage, delta = phospho$nk_delta))
phospho_long$lineage <- lineage_factor(ifelse(phospho_long$subset == "mono", "mono", "nk"))
phospho_long$subset <- factor(subsets[phospho_long$subset], subsets)
phospho_long$condition <- paste0(phospho_long$duration, ", ", formatC(phospho_long$concentration_U_per_ml, big.mark = ",", format = "d"), " U/mL")
phospho_long$condition <- factor(phospho_long$condition, unique(phospho_long$condition[order(match(phospho_long$duration, c("15 min", "90 min", "24 h")), phospho_long$concentration_U_per_ml)]))
figure$phospho_signalling <- ggplot(phospho_long, aes(condition, delta, colour = lineage, shape = subset)) + ref_line(axis = "y") +
  geom_point(size = 1.2, position = position_dodge(0.5)) + facet_wrap(~protein, ncol = 1) +
  scale_colour_manual(values = LINEAGE_COLOURS, guide = "none") + scale_shape_manual(values = c(16, 17, 2)) +
  guides(shape = guide_legend(override.aes = list(colour = unname(PAL[c("mono", "nk", "nk")])))) +
  labs(x = NULL, y = "Stimulated − unstimulated (arcsinh median)") + theme_publication() + paired_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))
uses("phospho_signalling", "signalling/mono_vs_nk_comparison.tsv")

count_genes <- rd("results/count-model/comparison_by_gene.csv")
count_genes$cohort <- factor(c(GSE96583 = "GSE96583", HIRISA = "HIRISA", GSE226572_4h = "GSE226572, 4 h", GSE226572_24h = "GSE226572, 24 h", HCD = "Cytokine Dictionary")[count_genes$cohort],
                             c("GSE96583", "HIRISA", "GSE226572, 4 h", "GSE226572, 24 h", "Cytokine Dictionary"))
stopifnot(!anyNA(count_genes$cohort))
figure$count_model_triangulation <- ggplot(count_genes, aes(theta_g.prior2, gamma)) +
  geom_abline(linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]]) + ref_line() + ref_line(axis = "y") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0, linewidth = 0.3, colour = PAL[["reference"]]) +
  geom_point(size = 0.9, colour = PAL[["primary"]]) + facet_wrap(~cohort, nrow = 1, scales = "free") +
  labs(x = "Gene contrast θ_g (log₂ CPM)", y = "Count-model interaction γ_g (log₂)") + theme_publication()
uses("count_model_triangulation", "count-model/comparison_by_gene.csv")

short_cohort <- setNames(paste0(cohort_meta$name, ", ", sub(",.*", "", cohort_meta$setting)), cohort_meta$code)
cohort_factor <- function(code, rev = FALSE) { stopifnot(all(code %in% names(short_cohort))); l <- unname(short_cohort[intersect(names(short_cohort), code)]); factor(short_cohort[code], if (rev) rev(l) else l) }
cohort_strip <- as_labeller(function(x) gsub("([0-9]) h\\b", "\\1\u00a0h", x))
mean_point <- function(...) geom_point(..., shape = 23, size = 1.8, fill = PAL[["primary"]], colour = "white", stroke = 0.3)
endpoint <- function(n) rd(state, "endpoints", paste0(n, ".csv"))

levels_all <- subset(endpoint("levels_by_donor"), gene_set == "panel_10" & transformation == "prior2")
stopifnot(max(abs(levels_all$delta - (levels_all$D_S - levels_all$D_B))) < 1e-9)
cohort_levels <- rbind(data.frame(levels_all[, c("context", "donor")], lineage = "mono", arm = STIM[["untreated"]], score = levels_all$B_mono),
                       data.frame(levels_all[, c("context", "donor")], lineage = "mono", arm = STIM[["ifnb"]], score = levels_all$S_mono),
                       data.frame(levels_all[, c("context", "donor")], lineage = "nk", arm = STIM[["untreated"]], score = levels_all$B_nk),
                       data.frame(levels_all[, c("context", "donor")], lineage = "nk", arm = STIM[["ifnb"]], score = levels_all$S_nk))
cohort_levels$arm <- factor(cohort_levels$arm, STIM[c("untreated", "ifnb")])
cohort_levels$context <- cohort_factor(cohort_levels$context)
cohort_levels$lineage <- lineage_factor(cohort_levels$lineage)
figure$cohort_donor_levels <- ggplot(cohort_levels, aes(arm, score, group = interaction(donor, lineage), colour = lineage)) +
  geom_line(linewidth = 0.25, alpha = 0.6) + geom_point(size = 0.7) + facet_wrap(~context, nrow = 1, labeller = cohort_strip) +
  scale_colour_manual(values = LINEAGE_COLOURS) + labs(x = NULL, y = "Ten-gene score (log₂ CPM, prior count 2)") + theme_publication() + paired_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
uses("cohort_donor_levels", "stimulated-state/endpoints/levels_by_donor.csv")

ratio_names <- c(V_mono = "Monocyte score", V_nk = "NK score", V_delta = "Monocyte − NK contrast")
vr <- subset(endpoint("variance_ratios"), transformation == "prior2" & gene_set == "panel_10")
stopifnot(max(abs(vr$log2_ratio - log2(vr$estimate))) < 1e-9)
gv <- endpoint("gene_variance_ratios")
gv_long <- do.call(rbind, lapply(names(ratio_names), function(r) data.frame(context = gv$context, ratio = r, value = gv[[sub("V_", "log2_V_", r)]])))
vr$ratio <- factor(ratio_names[vr$ratio], ratio_names); gv_long$ratio <- factor(ratio_names[gv_long$ratio], ratio_names)
vr$context <- cohort_factor(vr$context, TRUE); gv_long$context <- cohort_factor(gv_long$context, TRUE)
figure$cohort_variance_ratios <- ggplot(vr, aes(log2_ratio, context)) + ref_line() +
  geom_point(data = gv_long, aes(value, context), colour = PAL[["reference"]], size = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  geom_errorbar(aes(xmin = log2(boot_lower), xmax = log2(boot_upper)), orientation = "y", width = 0, linewidth = 0.4, colour = PAL[["primary"]], na.rm = TRUE) +
  mean_point() + facet_wrap(~ratio, nrow = 1) +
  labs(x = "Variance ratio (log₂ stimulated / untreated)", y = NULL) + theme_publication()
uses("cohort_variance_ratios", "stimulated-state/endpoints/variance_ratios.csv", "stimulated-state/endpoints/gene_variance_ratios.csv")

levels_all$context_f <- cohort_factor(levels_all$context)
figure$stimulated_vs_untreated_difference <- ggplot(levels_all, aes(D_B, D_S)) +
  geom_abline(linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]]) + ref_line(axis = "y") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = PAL[["secondary"]], linewidth = 0.5) +
  geom_point(size = 0.9, colour = PAL[["primary"]]) + facet_wrap(~context_f, nrow = 1, scales = "free_x", labeller = cohort_strip) +
  labs(x = "Untreated difference D_B (log₂ CPM)", y = "IFN-β difference D_S (log₂ CPM)") + theme_publication()
uses("stimulated_vs_untreated_difference", "stimulated-state/endpoints/levels_by_donor.csv")

slope_names <- c(slope_S_mono = "Monocyte IFN-β score on untreated score", slope_delta = "Contrast δ on D_B")
draws <- subset(rd(state, "simulation", "simulation_draws.csv"), scenario == "endpoint_slope_sweep" & k_wells == 6)
observed_slopes <- unique(subset(rd(state, "simulation", "simulation_summary.csv"), statistic %in% names(slope_names))[, c("statistic", "observed_hcd")])
stopifnot(nrow(observed_slopes) == 2, length(unique(draws$beta)) > 1)
slopes <- do.call(rbind, lapply(names(slope_names), function(s) data.frame(beta = factor(draws$beta), statistic = slope_names[[s]], value = draws[[s]])))
slopes$statistic <- factor(slopes$statistic, slope_names)
observed_slopes$statistic <- factor(slope_names[observed_slopes$statistic], slope_names)
figure$endpoint_slope_simulation <- ggplot(slopes, aes(beta, value)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, fill = "white", colour = PAL[["simulated"]], width = 0.6) +
  geom_hline(data = observed_slopes, aes(yintercept = observed_hcd, linetype = "Observed, Cytokine Dictionary"), colour = PAL[["measured"]], linewidth = 0.4) +
  scale_linetype_manual(values = "solid") + facet_wrap(~statistic, nrow = 1, scales = "free_y") +
  labs(x = "Simulated dependence of the IFN-β score on the untreated score (β)", y = "OLS slope") + theme_publication()
uses("endpoint_slope_simulation", "stimulated-state/simulation/simulation_draws.csv", "stimulated-state/simulation/simulation_summary.csv")

programme_names <- c(panel_10 = "Ten-gene panel", hallmark_ifna_minus_panel = "Hallmark IFN-α minus panel", ifna_ifng_shared = "IFN-α and IFN-γ shared",
                     ifng_only = "IFN-γ only", hallmark_ifng_200 = "Hallmark IFN-γ")
ligand_names <- c("IFN-beta" = "IFN-β", "IFN-alpha1" = "IFN-α1", "IFN-omega" = "IFN-ω", "IFN-gamma" = "IFN-γ")
lig_state <- subset(rd(state, "ligands", "ligand_summary.csv"), quantity %in% c("R_mono", "R_nk"))
stopifnot(setequal(lig_state$ligand, names(ligand_names)), all(lig_state$gene_set %in% names(programme_names)))
lig_state$programme <- factor(programme_names[lig_state$gene_set], programme_names)
lig_state$ligand <- factor(ligand_names[lig_state$ligand], ligand_names)
lig_state$lineage <- lineage_factor(sub("R_", "", lig_state$quantity))
figure$ligand_programme_induction <- ggplot(lig_state, aes(ligand, mean, colour = lineage)) + ref_line(axis = "y") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0, linewidth = 0.4, position = position_dodge(0.5)) +
  geom_point(size = 1.2, position = position_dodge(0.5)) + facet_wrap(~programme, ncol = 3) +
  scale_colour_manual(values = LINEAGE_COLOURS) + labs(x = NULL, y = "Mean induction R (log₂)") + theme_publication() + paired_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
uses("ligand_programme_induction", "stimulated-state/ligands/ligand_summary.csv")

q_donor <- subset(rd(state, "ligands", "paired_vs_ifnb_by_donor.csv"), ligand == "IFN-gamma")
q_sum <- subset(rd(state, "ligands", "paired_vs_ifnb.csv"), ligand == "IFN-gamma")
stopifnot(all(abs(tapply(q_donor$Q, q_donor$gene_set, mean)[q_sum$gene_set] - q_sum$Q) < 1e-9))
q_donor$programme <- factor(programme_names[q_donor$gene_set], rev(programme_names)); q_sum$programme <- factor(programme_names[q_sum$gene_set], rev(programme_names))
q_sum$estimate <- q_sum$Q; q_sum$lo <- q_sum$ci_lower; q_sum$hi <- q_sum$ci_upper
figure$ifng_ifnb_paired_contrast <- ggplot(q_donor, aes(Q, programme)) + ref_line() +
  geom_point(colour = PAL[["reference"]], size = 0.8, position = position_jitter(height = 0.12, width = 0, seed = 2)) +
  geom_errorbar(data = q_sum, aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.4, colour = PAL[["primary"]]) +
  mean_point(data = q_sum, aes(estimate, programme)) +
  labs(x = "IFN-γ − IFN-β contrast Q (log₂)", y = NULL) + theme_publication()
uses("ifng_ifnb_paired_contrast", "stimulated-state/ligands/paired_vs_ifnb_by_donor.csv", "stimulated-state/ligands/paired_vs_ifnb.csv")

gq_names <- c(panel_10 = "Ten-gene panel", hallmark_ifna_minus_panel = "IFN-α minus panel", hallmark_ifng_200 = "Hallmark IFN-γ", ifng_only = "IFN-γ only",
              tnfa_nfkb = "TNF–NF-κB", inflammatory_response = "Inflammatory response", il6_jak_stat3 = "IL-6–STAT3")
gq <- audit("ifn_gamma_minus_beta")
stopifnot(setequal(gq$gene_set, names(gq_names)))
gq$programme <- factor(gq_names[gq$gene_set], rev(gq_names))
gq_R <- do.call(rbind, lapply(list(c("IFN-β", "beta"), c("IFN-γ", "gamma")), function(l) rbind(
  data.frame(programme = gq$programme, ligand = l[1], lineage = "mono", R = gq[[paste0("R_mono_", l[2])]]),
  data.frame(programme = gq$programme, ligand = l[1], lineage = "nk", R = gq[[paste0("R_nk_", l[2])]]))))
hc_all <- subset(rd(state, "cross-cytokine", "convergence_matrix.csv"), ligand %in% c("IFN-beta", "IFN-gamma") & gene_set %in% names(gq_names))
hc_R <- data.frame(programme = factor(gq_names[hc_all$gene_set], rev(gq_names)), ligand = ligand_names[hc_all$ligand], lineage = hc_all$lineage, R = hc_all$mean_R)
gq_both <- rbind(transform(gq_R, cohort = "GSE181897, 9 h"), transform(hc_R, cohort = "Cytokine Dictionary, 24 h"))
gq_both$lineage <- lineage_factor(gq_both$lineage)
gq_both$cohort <- factor(gq_both$cohort, c("GSE181897, 9 h", "Cytokine Dictionary, 24 h"))
figure$ifng_ifnb_gse181897 <- ggplot(gq_both, aes(R, programme, colour = lineage)) + ref_line() + geom_point(size = 1.2) +
  facet_grid(cohort ~ ligand) + scale_colour_manual(values = LINEAGE_COLOURS) +
  labs(x = "Mean induction R (log₂)", y = NULL) + theme_publication()
gq_labels <- setNames(sprintf("%d/%d", gq$n_positive, gq$n), as.character(gq$programme))
figure$ifng_ifnb_contrast_gse181897 <- ggplot(gq, aes(Q, programme)) + ref_line() +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0, linewidth = 0.4, colour = PAL[["primary"]]) + mean_point() +
  side_labels(gq$programme, gq_labels) +
  labs(x = "IFN-γ − IFN-β contrast Q (log₂)", y = NULL) + theme_publication() + theme(axis.line.y.right = element_blank(), axis.ticks.y.right = element_blank())
uses("ifng_ifnb_gse181897", "stimulated-state/gse181897-audit/ifn_gamma_minus_beta.csv", "stimulated-state/cross-cytokine/convergence_matrix.csv")
uses("ifng_ifnb_contrast_gse181897", "stimulated-state/gse181897-audit/ifn_gamma_minus_beta.csv")

norm_names <- c(tmm_per_lineage = "TMM within lineage (primary)", tmm_joint = "TMM across lineage and condition", reference_genes = "Ten reference genes", raw_cpm = "No normalisation (CPM)")
nt <- subset(rd(state, "normalisation", "theta_by_normalisation.csv"), gene_set == "panel_10")
stopifnot(setequal(nt$method, names(norm_names)))
nt$method_f <- factor(norm_names[nt$method], rev(norm_names)); nt$context <- cohort_factor(nt$context)
nt$primary <- nt$method == "tmm_per_lineage"
figure$normalisation_sensitivity <- ggplot(nt, aes(theta, method_f, colour = primary)) + ref_line() +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0, linewidth = 0.4) + geom_point(size = 1.3) +
  facet_wrap(~context, nrow = 1, scales = "free_x", labeller = cohort_strip) +
  scale_colour_manual(values = c(`TRUE` = PAL[["primary"]], `FALSE` = PAL[["secondary"]]), guide = "none") +
  labs(x = AXIS$contrast, y = NULL) + theme_publication() + theme(strip.clip = "off", plot.margin = margin(3, 12, 3, 3))
uses("normalisation_sensitivity", "stimulated-state/normalisation/theta_by_normalisation.csv")

traj <- subset(rd(state, "dose-time", "gse226572_trajectories.csv"), gene_set == "panel_10")
hours <- setdiff(sort(unique(traj$hours)), c(1, 2))
traj_long <- rbind(data.frame(donor = traj$donor, hours = traj$hours, lineage = "mono", score = traj$S_mono), data.frame(donor = traj$donor, hours = traj$hours, lineage = "nk", score = traj$S_nk))
traj_long$lineage <- lineage_factor(traj_long$lineage)
figure$time_course_levels <- ggplot(traj_long, aes(hours, score, colour = lineage, group = interaction(donor, lineage))) +
  geom_line(linewidth = 0.3, alpha = 0.7) + geom_point(size = 0.7) + scale_colour_manual(values = LINEAGE_COLOURS) + scale_x_continuous(breaks = hours) +
  labs(x = "Hours of IFN-β", y = "Ten-gene score (log₂ CPM)") + theme_publication() + paired_theme
figure$time_course_trajectory <- ggplot(traj, aes(hours, delta, group = donor)) + ref_line(axis = "y") +
  geom_line(colour = PAL[["reference"]], linewidth = 0.3) + geom_point(aes(colour = sign_label(delta)), size = 0.9) +
  scale_colour_manual(values = SIGN_COLOURS, drop = FALSE) + scale_x_continuous(breaks = hours) +
  labs(x = "Hours of IFN-β", y = AXIS$contrast) + theme_publication() + paired_theme
uses("time_course_levels", "stimulated-state/dose-time/gse226572_trajectories.csv")
uses("time_course_trajectory", "stimulated-state/dose-time/gse226572_trajectories.csv")

wells <- endpoint("hcd_control_wells")
hcd_lv <- subset(levels_all, context == "HCD")
stopifnot(setequal(wells$donor, hcd_lv$donor))
well_long <- rbind(data.frame(donor = wells$donor, lineage = "mono", arm = "PBS wells", score = wells$panel_mono), data.frame(donor = wells$donor, lineage = "nk", arm = "PBS wells", score = wells$panel_nk),
                   data.frame(donor = hcd_lv$donor, lineage = "mono", arm = "IFN-β well", score = hcd_lv$S_mono), data.frame(donor = hcd_lv$donor, lineage = "nk", arm = "IFN-β well", score = hcd_lv$S_nk))
well_long$donor <- factor(well_long$donor, hcd_lv$donor[order(hcd_lv$B_mono)])
well_long$lineage <- lineage_factor(well_long$lineage)
well_long$arm <- factor(well_long$arm, c("PBS wells", "IFN-β well"))
figure$hcd_control_wells <- ggplot(well_long, aes(donor, score, colour = arm, shape = arm)) + geom_point(size = 0.9) + facet_wrap(~lineage, nrow = 1) +
  scale_colour_manual(values = c("PBS wells" = PAL[["untreated"]], "IFN-β well" = PAL[["ifnb"]])) + scale_shape_manual(values = c(16, 17)) +
  labs(x = "Donor, ordered by untreated monocyte score", y = "Ten-gene score (log₂ CPM, prior count 2)") + theme_publication() + paired_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
uses("hcd_control_wells", "stimulated-state/endpoints/hcd_control_wells.csv", "stimulated-state/endpoints/levels_by_donor.csv")

scenario_names <- c(panel_only = "Panel induced only", broad_mono_programme = "30% of genes induced in monocytes", lineage_total_rna = "Monocytes have 2× total RNA",
                    stim_total_rna_mono = "IFN-β raises monocyte total RNA 1.5×", nk_shallow_libraries = "NK libraries 10× shallower")
estimand_names <- c(bias_vs_absolute = "Absolute per cell", bias_vs_relative = "Relative to transcriptome", bias_vs_unchanged_reference = "Relative to unchanged genes")
nsim <- rd(state, "normalisation", "simulation_summary.csv")
stopifnot(setequal(nsim$scenario, names(scenario_names)), setequal(nsim$method, names(norm_names)))
bias <- do.call(rbind, lapply(names(estimand_names), function(e) data.frame(scenario = nsim$scenario, method = nsim$method, estimand = estimand_names[[e]], bias = nsim[[e]])))
bias$scenario <- factor(scenario_names[bias$scenario], scenario_names); bias$method <- factor(norm_names[bias$method], rev(norm_names))
bias$estimand <- factor(bias$estimand, estimand_names)
figure$normalisation_simulation <- ggplot(bias, aes(bias, method, colour = estimand, shape = estimand)) + ref_line() +
  geom_point(size = 1.2, position = position_dodge(0.5)) + facet_wrap(~scenario, ncol = 3) +
  scale_colour_manual(values = unname(PAL[c("primary", "ifnl", "r848")])) + scale_shape_manual(values = c(15, 16, 17)) + scale_x_continuous(breaks = c(-0.6, -0.3, 0, 0.3)) +
  labs(x = "Bias of the estimated contrast (log₂)", y = NULL) + theme_publication()
uses("normalisation_simulation", "stimulated-state/normalisation/simulation_summary.csv")

condition_names <- c(C = "Untreated", B = "IFN-β", G = "IFN-γ", R = "R848", A = "TNF-α", P = "PMA/ionomycin")
design <- audit("design_donor_condition_pool")
stopifnot(setequal(design$cond, names(condition_names)))
design$donor <- factor(design$exp_id, rev(unique(design$exp_id[order(as.integer(design$exp_id))])))
design$pool <- factor(design$batch, sort(unique(design$batch)))
design$condition <- factor(condition_names[design$cond], condition_names)
figure$gse181897_design <- ggplot(design, aes(pool, donor, fill = condition)) + geom_tile(colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c(Untreated = PAL[["untreated"]], "IFN-β" = PAL[["ifnb"]], "IFN-γ" = PAL[["ifng"]], R848 = PAL[["r848"]], "TNF-α" = PAL[["ifnl"]], "PMA/ionomycin" = PAL[["decrease"]])) +
  labs(x = "Sequencing pool", y = sprintf("Donor (%d)", length(unique(design$exp_id)))) + theme_publication() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "right")
uses("gse181897_design", "stimulated-state/gse181897-audit/design_donor_condition_pool.csv")

slope_strip <- setNames(sprintf("%s: slope %.2f (%.2f to %.2f)", LINEAGE[cv$lineage], cv$slope, cv$slope_lower, cv$slope_upper), LINEAGE[cv$lineage])
beta_wide <- transform(levels_beta, lineage = lineage_factor(lineage))
figure$gse181897_endpoint_slopes <- ggplot(beta_wide, aes(B, S, colour = lineage)) +
  geom_abline(linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]]) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.4, fill = PAL[["grid"]]) + geom_point(size = 0.8) +
  facet_wrap(~lineage, nrow = 1, scales = "free", labeller = as_labeller(slope_strip)) + scale_colour_manual(values = LINEAGE_COLOURS, guide = "none") +
  labs(x = "Untreated score B (log₂ CPM)", y = "IFN-β score S (log₂ CPM)") + theme_publication()
uses("gse181897_endpoint_slopes", "stimulated-state/gse181897-audit/levels_panel_ifnb_halves.csv", "stimulated-state/gse181897-audit/convergence_panel_ifnb_measurement_aware.csv")

xc <- audit("cross_cytokine_convergence")
xc <- xc[xc$gene_set == "panel_10" | (xc$gene_set == "tnfa_nfkb" & xc$ligand %in% c("A", "R", "P")) | (xc$gene_set == "ifng_only" & xc$ligand == "G"), ]
xc$programme <- factor(ifelse(xc$gene_set == "panel_10", "Ten-gene ISG panel", "Cognate programme"), c("Ten-gene ISG panel", "Cognate programme"))
xc$stimulus <- factor(condition_names[xc$ligand], condition_names[-1])
xc$lineage <- lineage_factor(xc$lineage)
figure$convergence_vs_induction <- ggplot(xc, aes(mean_R, C, colour = lineage, shape = programme)) + ref_line(axis = "y") +
  geom_errorbar(aes(ymin = C_lower, ymax = C_upper), width = 0, linewidth = 0.3, alpha = 0.6) + geom_point(size = 1.4, stroke = 0.5, fill = "white") +
  ggrepel::geom_text_repel(data = function(d) d[d$programme == "Ten-gene ISG panel", ], aes(label = stimulus), size = 6 / .pt, family = FONT, seed = 1,
                           min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.3, show.legend = FALSE) +
  scale_colour_manual(values = LINEAGE_COLOURS) + scale_shape_manual(values = c("Ten-gene ISG panel" = 16, "Cognate programme" = 21)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = "Mean induction R (log₂)", y = AXIS$convergence) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
uses("convergence_vs_induction", "stimulated-state/gse181897-audit/cross_cytokine_convergence.csv")

vr_lin <- subset(endpoint("variance_ratios"), transformation == "prior2" & gene_set == "panel_10" & ratio %in% c("V_mono", "V_nk"))
cc <- rbind(data.frame(context = vr_lin$context, lineage = sub("V_", "", vr_lin$ratio), n = vr_lin$n, C = -vr_lin$log2_ratio, lo = -log2(vr_lin$boot_upper), hi = -log2(vr_lin$boot_lower)),
            data.frame(context = "GSE181897", lineage = cv$lineage, n = cv$n, C = cv$C, lo = cv$C_lower, hi = cv$C_upper))
cc$size <- factor(ifelse(cc$n <= 5, "n ≤ 5 donors", "n > 5 donors"), c("n > 5 donors", "n ≤ 5 donors"))
cc$context <- cohort_factor(cc$context, TRUE); cc$lineage <- lineage_factor(cc$lineage)
figure$cross_cohort_convergence <- ggplot(cc, aes(C, context, colour = lineage, shape = size)) + ref_line() +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 0.4, position = position_dodge(0.5), na.rm = TRUE) +
  geom_point(size = 1.4, stroke = 0.5, fill = "white", position = position_dodge(0.5)) +
  scale_colour_manual(values = LINEAGE_COLOURS) + scale_shape_manual(values = c("n > 5 donors" = 16, "n ≤ 5 donors" = 21)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = AXIS$convergence, y = NULL) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
uses("cross_cohort_convergence", "stimulated-state/endpoints/variance_ratios.csv", "stimulated-state/gse181897-audit/convergence_panel_ifnb_measurement_aware.csv")

mono_ligand <- subset(measurement("phase5_r848_vs_ifnb"), lineage == "mono")
mono_scores <- do.call(rbind, lapply(names(sets), function(p) {
  b <- levels_of(joint, sets[[p]], "B", common, "mono")
  r <- levels_of(joint, sets[[p]], "R", common, "mono")
  ref <- mono_ligand[mono_ligand$programme == p, ]
  stopifnot(identical(b$donor, r$donor), max(abs(c(mean(b$S), mean(r$S), log2(stats::var(r$S) / stats::var(b$S))) - unlist(ref[, c("mean_S_beta", "mean_S_R848", "L")]))) < 1e-11)
  rbind(data.frame(donor = b$donor, arm = STIM[["ifnb"]], score = b$S, programme = programme_labels[[p]]),
        data.frame(donor = r$donor, arm = STIM[["r848"]], score = r$S, programme = programme_labels[[p]]))
}))
mono_scores$arm <- factor(mono_scores$arm, STIM[c("ifnb", "r848")])
mono_scores$programme <- factor(mono_scores$programme, unname(programme_labels))
figure$monocyte_ifnb_r848_scores <- paired_plot(mono_scores, STIM_COLOURS) + facet_wrap(~programme, nrow = 1)
mono_ligand$label <- factor(programme_labels[mono_ligand$programme], rev(unname(programme_labels)))
figure$monocyte_ifnb_r848_variance_ratio <- ggplot(mono_ligand, aes(L, label)) + ref_line() +
  geom_errorbar(aes(xmin = L_lo, xmax = L_hi), orientation = "y", width = 0, linewidth = 0.4, colour = PAL[["primary"]]) + mean_point() +
  labs(x = AXIS$stimulus_ratio, y = NULL) + theme_publication()
uses("monocyte_ifnb_r848_scores", "stimulated-state/measurement/phase5_r848_vs_ifnb.csv", "cache: GSE181897 pseudobulk via utils_gse181897.R")
uses("monocyte_ifnb_r848_variance_ratio", "stimulated-state/measurement/phase5_r848_vs_ifnb.csv")

k1 <- measurement("phase6_decomposition_vs_K1")
k1 <- k1[grepl("_(genewise_term|covariance_term)$", k1$quantity), ]
k1$condition <- factor(ifelse(startsWith(k1$quantity, "C_"), STIM[["untreated"]], STIM[["ifnb"]]), STIM[c("untreated", "ifnb")])
k1$term <- factor(ifelse(grepl("genewise", k1$quantity), "Gene-wise variance", "Between-gene covariance"), c("Gene-wise variance", "Between-gene covariance"))
stopifnot(all(table(k1$lineage, k1$condition, k1$term) == 1), all(k1$K1_median > 0))
k1_long <- rbind(data.frame(k1[, c("lineage", "condition", "term")], panel = "ISG panel", value = k1$observed_panel),
                 data.frame(k1[, c("lineage", "condition", "term")], panel = "Matched random panels (median)", value = k1$K1_median))
k1_long$lineage <- lineage_factor(k1_long$lineage)
k1_long$panel <- factor(k1_long$panel, c("ISG panel", "Matched random panels (median)"))
figure$panel_vs_random_decomposition <- ggplot(k1_long, aes(condition, pmax(value, 1e-4), colour = panel, group = panel)) +
  geom_line(linewidth = 0.4) + geom_point(size = 1.2) + facet_grid(term ~ lineage, scales = "free_y") + scale_y_log10() +
  scale_colour_manual(values = c(PAL[["primary"]], PAL[["reference"]])) +
  labs(x = NULL, y = "Contribution to score variance (log₂ CPM²)") + theme_publication() + paired_theme
uses("panel_vs_random_decomposition", "stimulated-state/measurement/phase6_decomposition_vs_K1.csv")

ppc <- subset(rd(state, "context", "phase1_ppc_by_case.csv"), !(case == "panel_10 R" & cond == "C"))
cond_names <- c(C = "untreated", B = "IFN-β", R = "R848")
ppc$cell <- factor(paste(c(mono = "Monocyte", nk = "NK")[ppc$lineage], cond_names[ppc$cond], sep = ", "),
                   as.vector(outer(c("Monocyte", "NK"), cond_names, paste, sep = ", ")))
ppc_long <- rbind(data.frame(cell = ppc$cell, lineage = ppc$lineage, stat = "Variance", obs = ppc$obs_halfdiff_var, sim = ppc$sim_median, lo = ppc$sim_lo, hi = ppc$sim_hi),
                  data.frame(cell = ppc$cell, lineage = ppc$lineage, stat = "Covariance", obs = ppc$obs_cross_half_cov, sim = ppc$sim_cov_median, lo = ppc$sim_cov_lo, hi = ppc$sim_cov_hi))
ppc_long$lineage <- lineage_factor(ppc_long$lineage)
ppc_long$stat <- factor(ppc_long$stat, c("Variance", "Covariance"))
ppc_row <- function(st, x_label, top) {
  ggplot(ppc_long[ppc_long$stat == st, ], aes(obs, sim, colour = lineage)) + geom_abline(linewidth = 0.3, linetype = "dashed", colour = PAL[["secondary"]]) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3, alpha = 0.6) + geom_point(size = 0.8) +
    facet_wrap(~cell, nrow = 1, scales = "free") + scale_colour_manual(values = LINEAGE_COLOURS) +
    scale_x_continuous(n.breaks = 3) + scale_y_continuous(n.breaks = 4) +
    labs(x = x_label, y = "Simulated") + theme_publication() + theme(strip.clip = "off", panel.spacing.x = unit(10, "pt")) + if (top) theme() else theme(strip.text = element_blank())
}
figure$count_model_ppc <- ppc_row("Variance", "Observed half-split variance", TRUE) / ppc_row("Covariance", "Observed cross-half covariance", FALSE) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
uses("count_model_ppc", "stimulated-state/context/phase1_ppc_by_case.csv")

coord_x <- rd(state, "context", "phase8_cross_cohort.csv")
d8 <- subset(rd(state, "context", "phase8_absolute_decomposition.csv"), quantity == "mean_pairwise_cor" & donors == "D10" & cond %in% c("C", "B"))
g85 <- rd(state, "gse85176", "decomposition_vs_random.csv")
bulk_cor <- g85$observed[match(c("Null.mean_pairwise_cor", "B.mean_pairwise_cor"), g85$quantity)]
stopifnot(!anyNA(bulk_cor), nrow(d8) == 4)
coord <- rbind(data.frame(cohort = coord_x$cohort, lineage = coord_x$lineage, state = ifelse(coord_x$cond %in% c("ctrl", "PBS"), "untreated", "ifnb"), r = coord_x$mean_pairwise_cor),
               data.frame(cohort = "GSE181897", lineage = d8$lineage, state = ifelse(d8$cond == "C", "untreated", "ifnb"), r = d8$observed),
               data.frame(cohort = "GSE85176", lineage = "blood", state = c("untreated", "ifnb"), r = bulk_cor))
coord$cohort <- c(short_cohort, GSE85176 = "GSE85176, 22 h")[ifelse(coord$cohort == "HIRISA", "HIRISA_separated", coord$cohort)]
stopifnot(!anyNA(coord$cohort))
coord$state <- factor(STIM[coord$state], STIM[c("untreated", "ifnb")])
coord$lineage <- factor(c(mono = "Classical monocytes", nk = "NK cells", blood = "Whole blood")[coord$lineage], c("Classical monocytes", "NK cells", "Whole blood"))
figure$cross_cohort_coordination <- ggplot(coord, aes(state, r, group = interaction(cohort, lineage), colour = lineage)) + geom_line(linewidth = 0.4) + geom_point(size = 1.1) +
  ggrepel::geom_text_repel(data = coord[coord$state == STIM[["untreated"]], ], aes(label = cohort), size = 6 / .pt, family = FONT, nudge_x = -0.3, direction = "y", hjust = 1,
                           segment.colour = PAL[["reference"]], segment.size = 0.2, show.legend = FALSE, seed = 1) +
  scale_colour_manual(values = c(LINEAGE_COLOURS, "Whole blood" = PAL[["secondary"]])) + scale_x_discrete(expand = expansion(add = c(1.1, 0.3))) +
  labs(x = NULL, y = "Mean pairwise gene correlation") + theme_publication() + paired_theme
uses("cross_cohort_coordination", "stimulated-state/context/phase8_cross_cohort.csv", "stimulated-state/context/phase8_absolute_decomposition.csv", "stimulated-state/gse85176/decomposition_vs_random.csv")

x9 <- rd(state, "context", "phase9_cross_lineage_by_programme.csv")
stopifnot(sum(x9$programme == "panel_10") == 1)
measure_names <- c(median_cross_lineage_r = "Raw", median_r_disattenuated = "Disattenuated", median_r_tech_residual = "Technical covariates removed")
x9_long <- do.call(rbind, lapply(names(measure_names), function(m) data.frame(programme = ifelse(x9$programme == "panel_10", "Ten-gene ISG panel", "Non-IFN Hallmark programme"), measure = measure_names[[m]], r = x9[[m]])))
x9_long$measure <- factor(x9_long$measure, measure_names)
x9_long$programme <- factor(x9_long$programme, c("Ten-gene ISG panel", "Non-IFN Hallmark programme"))
figure$cross_lineage_state <- ggplot(x9_long, aes(measure, r, colour = programme, size = programme)) + ref_line(axis = "y") +
  geom_point(data = function(d) d[d$programme != "Ten-gene ISG panel", ], position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_point(data = function(d) d[d$programme == "Ten-gene ISG panel", ]) +
  scale_colour_manual(values = c("Ten-gene ISG panel" = PAL[["mono"]], "Non-IFN Hallmark programme" = PAL[["reference"]])) +
  scale_size_manual(values = c("Ten-gene ISG panel" = 1.8, "Non-IFN Hallmark programme" = 0.8)) +
  labs(x = NULL, y = "Median cross-lineage correlation, untreated") + theme_publication() + paired_theme
uses("cross_lineage_state", "stimulated-state/context/phase9_cross_lineage_by_programme.csv")

ws1x <- rd(state, "extensions", "ws1_cross_cohort.csv")
arch <- rbind(shape[, c("lineage", "delta_D", "delta_R")] |> transform(cohort = "GSE181897"), ws1x[, c("cohort", "lineage", "delta_D", "delta_R")])
arch$cohort <- c(short_cohort, HIRISA = short_cohort[["HIRISA_separated"]])[arch$cohort]
stopifnot(!anyNA(arch$cohort))
arch_long <- rbind(data.frame(arch[, c("cohort", "lineage")], term = terms[1], value = arch$delta_D), data.frame(arch[, c("cohort", "lineage")], term = terms[2], value = arch$delta_R))
arch_long$term <- factor(arch_long$term, rev(terms)); arch_long$lineage <- lineage_factor(arch_long$lineage)
arch_long$cohort <- factor(arch_long$cohort, rev(intersect(short_cohort, arch_long$cohort)))
figure$cross_cohort_decomposition <- ggplot(arch_long, aes(value, cohort, fill = term)) + geom_col(width = 0.65) + ref_line() + facet_wrap(~lineage, nrow = 1) +
  scale_fill_manual(values = c("Gene-wise variance" = PAL[["primary"]], "Inter-gene correlation" = PAL[["reference"]]), breaks = terms) +
  labs(x = "Contribution to variance reduction (log₂)", y = NULL) + theme_publication()
uses("cross_cohort_decomposition", "stimulated-state/extensions/ws1_decomposition.csv", "stimulated-state/extensions/ws1_cross_cohort.csv")

dir_d <- subset(rd(state, "extensions", "ws3_dirichlet.csv"), programme == "gse85176_primary")
stopifnot(nrow(dir_d) >= 1)
dir_rows <- data.frame(label = sprintf("Dirichlet shares, %s× observed SD", format(dir_d$sd_scale)), estimate = dir_d$C_median, lo = dir_d$C_lo, hi = dir_d$C_hi)
dir_rows <- rbind(data.frame(label = c("Whole blood", "Fixed shares"), estimate = c(wb_c$C, sim$C_fixed), lo = c(wb_c$C_lo, sim$C_fixed_lo), hi = c(wb_c$C_hi, sim$C_fixed_hi)), dir_rows)
dir_rows$label <- factor(dir_rows$label, rev(dir_rows$label))
dir_rows$kind <- c("Measured", rep("Simulated", nrow(dir_d) + 1))
dir_rows$interval <- c("Donor bootstrap", "Donor bootstrap", rep("Draw 2.5–97.5%", nrow(dir_d)))
figure$composition_dirichlet <- ggplot(dir_rows, aes(estimate, label, colour = kind)) + ref_line() +
  geom_errorbar(aes(xmin = lo, xmax = hi, linetype = interval), orientation = "y", width = 0, linewidth = 0.4) +
  geom_point(aes(shape = kind), size = 1.4) +
  scale_colour_manual(values = c(Measured = PAL[["measured"]], Simulated = PAL[["simulated"]])) + scale_shape_manual(values = c(Measured = 16, Simulated = 17)) +
  scale_linetype_manual(values = c("Donor bootstrap" = "solid", "Draw 2.5–97.5%" = "dotted")) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  labs(x = AXIS$convergence, y = NULL) + theme_publication() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
uses("composition_dirichlet", "stimulated-state/extensions/ws3_dirichlet.csv", "stimulated-state/extensions/ws3_attenuation.csv", "stimulated-state/gse85176/convergence.csv")

individual <- read.csv(text = "name,theme,width,height,status,purpose
monocyte_nk_contrast,cross-cohort,150,70,observed,Monocyte minus NK ten-gene ISG induction per donor across six cohorts
lineage_difference_decomposition,baseline,183,70,observed (exploratory; platforms not calibrated),Untreated and stimulated lineage differences and their difference
hcd_specification_sensitivity,cross-cohort,183,60,observed,Cytokine Dictionary contrast across gene sets transformations and control wells
lineage_subtype_sensitivity,cross-cohort,183,60,observed,Contrast under alternative monocyte and NK subtype definitions
donor_scores_untreated_ifnb,convergence,89,65,observed (design-verified treatment codes),GSE181897 donor ISG scores untreated and after IFN-beta
variance_reduction_estimators,convergence,120,75,observed; NK count model unstable,Variance reduction after IFN-beta under seven estimators
whole_blood_scores,convergence,60,60,observed,GSE85176 whole-blood donor ISG scores untreated and after IFN-beta
nk_ifnb_r848_scores,stimulus,120,65,observed (single cohort),Paired NK ISG scores after IFN-beta and R848
ifnb_r848_variance_ratio,stimulus,100,40,observed (single cohort; not replicated),Log2 ratio of NK donor variance R848 over IFN-beta
resting_coordination,covariance,89,65,observed,Between-gene covariance term versus coherent non-IFN Hallmark comparators
variance_reduction_components,covariance,89,65,observed,Shapley split of variance reduction into gene-wise variance and correlation
synthetic_bulk_attenuation,measurement,120,55,measured and simulated (exploratory),Whole-blood variance reduction against synthetic PBMC mixtures
ifn_route_schematic,signalling,140,40,conceptual (not data),Direct IFNAR exposure versus upstream TLR7/8 sensing; relay hypothesised
induction_contrast_schematic,measurement,183,45,conceptual (not data),How the per-donor monocyte minus NK induction contrast is formed
fixed_offset_sensitivity,measurement,89,65,observed,GSE96583 donor contrasts under prior count 2 and log2(CPM + 1)
time_course_contrast,cross-cohort,89,65,observed (3 donors),GSE226572 donor contrasts at 4 h and 24 h after IFN-beta
ligand_contrasts,stimulus,100,75,observed,Cytokine Dictionary monocyte minus NK contrast by cytokine
ligand_induction,stimulus,83,75,observed,Cytokine Dictionary mean ten-gene induction by cytokine and lineage
ligand_gene_heatmap,stimulus,183,230,observed,Donor-resolved ten-gene induction by cytokine and lineage
hcd_baseline_groups,baseline,120,60,observed,Cytokine Dictionary ten-gene scores by the authors' baseline-ISG donor groups
phospho_signalling,signalling,120,110,observed (one donor; descriptive),IFN-beta phospho-STAT responses in monocytes and NK subsets (Rigby et al.)
count_model_triangulation,measurement,183,55,observed (exploratory),Count-model interaction against the log-CPM gene contrast
cohort_donor_levels,baseline,183,65,observed (platforms not calibrated),Untreated and IFN-beta ten-gene scores per donor and lineage in five cohort settings
cohort_variance_ratios,convergence,183,65,observed,Stimulated over untreated donor variance by cohort with per-gene ratios
stimulated_vs_untreated_difference,baseline,183,55,observed,IFN-beta lineage difference against the untreated difference per cohort
endpoint_slope_simulation,convergence,120,60,simulated with observed reference,Simulated OLS slopes by latent endpoint dependence against the observed Cytokine Dictionary slopes
ligand_programme_induction,stimulus,183,110,observed,Cytokine Dictionary induction by ligand programme and lineage
ifng_ifnb_paired_contrast,stimulus,89,55,observed,Paired IFN-gamma minus IFN-beta contrast by programme in the Cytokine Dictionary
ifng_ifnb_gse181897,stimulus,120,90,observed (cohorts differ in dose and time),Within-lineage IFN-beta and IFN-gamma induction by programme in GSE181897 and the Cytokine Dictionary
ifng_ifnb_contrast_gse181897,stimulus,89,60,observed,Paired IFN-gamma minus IFN-beta contrast by programme in GSE181897
normalisation_sensitivity,cross-cohort,183,50,observed,Ten-gene contrast under four normalisations per cohort
time_course_levels,cross-cohort,89,65,observed (3 donors; descriptive),GSE226572 ten-gene scores over the IFN-beta time course
time_course_trajectory,cross-cohort,89,60,observed (3 donors; descriptive),GSE226572 monocyte minus NK contrast over the IFN-beta time course
hcd_control_wells,convergence,120,60,observed,Cytokine Dictionary single PBS wells against the IFN-beta well per donor
normalisation_simulation,measurement,183,95,simulated,Bias of the contrast under four normalisations against three target estimands
gse181897_design,measurement,120,90,design,GSE181897 donor by sequencing pool layout and condition
gse181897_endpoint_slopes,convergence,183,80,observed,GSE181897 IFN-beta score against untreated score per lineage
convergence_vs_induction,stimulus,100,75,observed,GSE181897 variance reduction against mean induction by stimulus and programme
cross_cohort_convergence,convergence,100,65,observed,Ten-gene variance reduction per lineage across six cohort settings
monocyte_ifnb_r848_scores,stimulus,120,65,observed (single cohort),Paired monocyte ISG scores after IFN-beta and R848
monocyte_ifnb_r848_variance_ratio,stimulus,100,40,observed (single cohort; means not equivalent),Log2 ratio of monocyte donor variance R848 over IFN-beta
panel_vs_random_decomposition,covariance,100,75,observed,Gene-wise and covariance terms of the ISG panel against matched random panels
count_model_ppc,measurement,183,90,observed against simulated,Count-model posterior predictive check by lineage and condition
cross_cohort_coordination,covariance,100,70,observed,Mean pairwise ISG correlation untreated and after IFN-beta across cohorts
cross_lineage_state,covariance,89,65,observed (acceptance criterion not met),Cross-lineage correlation of untreated scores for the ISG panel and non-IFN programmes
cross_cohort_decomposition,covariance,183,55,observed,Gene-wise and correlation parts of the variance reduction across cohorts
composition_dirichlet,measurement,100,55,simulated (exploratory),Synthetic bulk variance reduction under Dirichlet composition variability")

collections <- list(
  list(name = "context_dependence", tier = "main", panels = c("monocyte_nk_contrast", "lineage_difference_decomposition"), width = 183, height = 150,
       layout = function(p) { p[[2]] <- p[[2]] + theme(axis.text.y = element_blank()); assemble_collection(p, ncol = 1, heights = c(1, 1)) },
       purpose = "The monocyte-NK contrast varies across cohorts and the variation sits mainly in the untreated difference"),
  list(name = "stimulated_state_convergence", tier = "main", panels = c("donor_scores_untreated_ifnb", "variance_reduction_estimators"), width = 183, height = 80,
       layout = function(p) assemble_collection(p, widths = c(1, 1.5)),
       purpose = "Between-donor variance of the ISG score is lower after IFN-beta under all estimators"),
  list(name = "ifnb_r848_comparison", tier = "main", panels = c("nk_ifnb_r848_scores", "ifnb_r848_variance_ratio"), width = 183, height = 125,
       layout = function(p) assemble_collection(p, ncol = 1, heights = c(1.6, 1)),
       purpose = "Matched NK means after IFN-beta and R848 with unequal donor variance"),
  list(name = "resting_covariance", tier = "supplementary", panels = c("resting_coordination", "variance_reduction_components"), width = 183, height = 70,
       layout = function(p) assemble_collection(p, widths = c(1.2, 1)),
       purpose = "Resting ISG covariance and the components of its reduction"),
  list(name = "measurement_boundary", tier = "supplementary", panels = c("whole_blood_scores", "synthetic_bulk_attenuation"), width = 183, height = 70,
       layout = function(p) assemble_collection(p, widths = c(0.7, 1.4)),
       purpose = "Whole blood did not reproduce the PBMC variance reduction; synthetic mixtures show composition can attenuate it"),
  list(name = "contrast_sensitivity", tier = "supplementary", panels = c("hcd_specification_sensitivity", "lineage_subtype_sensitivity"), width = 183, height = 120,
       layout = function(p) assemble_collection(p, ncol = 1),
       purpose = "Specification and subtype sensitivity of the lineage contrast"),
  list(name = "ligand_specificity", tier = "supplementary", panels = c("ligand_contrasts", "ligand_induction"), width = 183, height = 80,
       layout = function(p) assemble_collection(p, widths = c(1.2, 1)),
       purpose = "The Cytokine Dictionary contrast by cytokine, with the induction that makes it interpretable"),
  list(name = "hic2026", tier = "poster", panels = c("induction_contrast_schematic", "monocyte_nk_contrast", "fixed_offset_sensitivity", "time_course_contrast"),
       width = 183, height = 175, layout = function(p) { p[[2]] <- free(p[[2]]); assemble_collection(p, design = "AA\nBB\nCD", heights = c(0.45, 1, 1), guides = "collect") & theme(legend.position = "bottom") },
       purpose = "HIC 2026 poster results: contrast definition, cross-cohort contrast, analytical sensitivity and time course")
)

stopifnot(setequal(names(figure), individual$name), all(unlist(lapply(collections, `[[`, "panels")) %in% individual$name),
          all(vapply(figure, function(g) all(vapply(c("title", "subtitle", "caption"), function(k) is.null(g$labels[[k]]), TRUE)), TRUE)))

if (SBS) {
  zoom <- c(donor_scores_untreated_ifnb = 0.85, whole_blood_scores = 0.85, resting_coordination = 0.85, variance_reduction_components = 0.85,
            ifn_route_schematic = 0.85, variance_reduction_estimators = 0.97, ifnb_r848_variance_ratio = 0.9, monocyte_nk_contrast = 0.8)
  save_sbs <- function(plot, name, width, height) {
    z <- if (name %in% names(zoom)) zoom[[name]] else 0.7
    save_publication_figure(plot, file.path(OUT, "sbs", name), width * z, height * 0.9, dpi = 600 / z)
  }
  figure <- lapply(figure, function(g) {
    if (!is.null(g$labels$x)) g$labels$x <- sub(" \\(", "\n(", g$labels$x)
    if (inherits(g$facet, "FacetWrap")) g$facet$params$labeller <- label_wrap_gen(22)
    g
  })
  collections <- Filter(function(k) k$name %in% c("context_dependence", "stimulated_state_convergence", "ifnb_r848_comparison", "resting_covariance"), collections)
  for (n in c(unlist(lapply(collections, `[[`, "panels")), "whole_blood_scores", "ifn_route_schematic")) {
    f <- individual[individual$name == n, ]
    save_sbs(figure[[n]], n, f$width, f$height)
  }
  for (k in collections) {
    if (k$name == "stimulated_state_convergence") {
      k$layout <- function(p) assemble_collection(p, ncol = 1, heights = c(1, 1.5))
      k$height <- 185
    }
    save_sbs(k$layout(figure[k$panels]), k$name, k$width, k$height)
  }
  source("analysis/presentation/poster_sbs.R")
  quit(save = "no")
}

manifest <- list()
for (i in seq_len(nrow(individual))) {
  f <- individual[i, ]
  path <- file.path(OUT, "individual", f$theme, f$name)
  export_path <- if (individual_exports) file.path("cache/presentation/individual", f$theme, f$name)
  save_publication_figure(figure[[f$name]], path, f$width, f$height, export_path = export_path)
  manifest[[length(manifest) + 1]] <- data.frame(name = f$name, tier = "individual", path = paste0(path, ".svg"), purpose = f$purpose,
                                                 panels = "", source_tables = paste(tables[[f$name]], collapse = "; "), width_mm = f$width, height_mm = f$height, status = f$status)
}
for (k in collections) {
  path <- file.path(OUT, "collections", k$tier, k$name)
  save_publication_figure(k$layout(figure[k$panels]), path, k$width, k$height)
  manifest[[length(manifest) + 1]] <- data.frame(name = k$name, tier = paste("collection", k$tier), path = paste0(path, ".{svg,pdf,png}"), purpose = k$purpose,
                                                 panels = paste(paste0(letters[seq_along(k$panels)], "=", k$panels), collapse = "; "),
                                                 source_tables = "see panels", width_mm = k$width, height_mm = k$height,
                                                 status = paste(unique(individual$status[match(k$panels, individual$name)]), collapse = "; "))
}
utils::write.csv(do.call(rbind, manifest), file.path(OUT, "figure_manifest.csv"), row.names = FALSE)
cat(nrow(individual), "individual figures and", length(collections), "collections written\n")
