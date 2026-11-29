for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/time-course/utils_gse226572.R", "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
D <- "analysis/cytokine-dictionary"; OUT <- "results/cytokine-dictionary"
if (!spec_gate(file.path(D, "specification.tsv"), file.path(D, "spec_history.tsv"))) stop("specification.tsv differs from spec_history.tsv", call. = FALSE)
sha <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), error = function(e) "nogit")
dirty <- length(system2("git", c("status", "--porcelain", "--", D, "analysis/shared", "analysis/inputs"), stdout = TRUE)) > 0
RUN_ID <- paste0(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), "-", sha[1], if (dirty) "-dirty" else "")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261126; B_BOOT <- 10000; N_REF <- 1000; K_REF <- 50
chk <- list()
add <- function(check, pass, value = NA) chk[[length(chk) + 1]] <<- data.frame(check = check, pass = isTRUE(pass), value = as.character(value))
out <- function(df, name) write_result(df, paste0(name, ".csv"), RUN_ID, dir = OUT)

man <- utils::read.delim(file.path(D, "downloads.tsv"), stringsAsFactors = FALSE)
add("66 cached files match downloads.tsv md5", nrow(man) == 66 && all(unname(tools::md5sum(man$file)) == man$md5), nrow(man))

MONO_T <- "CD14_Mono"; NK_T <- c("NK_CD56hi", "NK_CD56low")
DONORS <- sort(read_hcd(hcd_file(MONO_T, "PBS"))$obs$donor)
add("12 donors", length(DONORS) == 12, paste(DONORS, collapse = ";"))
for (ct in c(MONO_T, NK_T)) {
  p <- read_hcd(hcd_file(ct, "PBS")); w <- read_hcd(hcd_well_file(ct))
  s <- sapply(DONORS, function(d) Matrix::rowSums(w$X[, w$obs$donor == d, drop = FALSE]))
  add(sprintf("%s pooled PBS equals sum of 6 by-well profiles", ct), max(abs(s - as.matrix(p$X[, match(DONORS, p$obs$donor)]))) == 0 && all(table(w$obs$donor) == 6))
}
wn <- read_hcd(hcd_well_file("NK")); wh <- read_hcd(hcd_well_file("NK_CD56hi")); wl <- read_hcd(hcd_well_file("NK_CD56low"))
add("NK by-well equals CD56hi + CD56low", max(abs(as.matrix(wn$X) - as.matrix(wh$X) - as.matrix(wl$X[, match(wh$obs$id, wl$obs$id)]))) == 0)
WELLS <- sort(unique(wh$obs$well)); rm(wn, wh, wl)

core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
el <- utils::read.delim("analysis/hallmark/eligible_genes.tsv", stringsAsFactors = FALSE); el <- el[el$eligible, ]
PB <- hcd_pb(MONO_T, NK_T, "IFN-beta", DONORS)
add("IFN-beta counts are non-negative integers", counts_valid(PB$counts))
add("aggregation conserves counts", abs(sum(PB$counts) - sum(sapply(PB$parts, function(z) sum(z$p$X)))) == 0)
sym <- rownames(PB$counts)
gmap <- rbind(data.frame(set = "panel_10", map_genes(core, sym, sym)),
              data.frame(set = "hallmark_93", map_genes(el$symbol, sym, sym)))
out(gmap, "gene_mapping")
add("all 10 panel genes uniquely mapped", all(gmap$status[gmap$set == "panel_10"] == "mapped"))
GS <- list(panel_10 = stats::setNames(core, core))
if (all(gmap$status[gmap$set == "hallmark_93"] == "mapped")) {
  GS$hallmark_93 <- stats::setNames(el$symbol, el$symbol)
  GS$hallmark_minus_panel_88 <- stats::setNames(el$symbol[!el$in_core], el$symbol[!el$in_core])
}
ifn_linked <- intersect(sym, union(core, union(hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"), hallmark_symbols("analysis/inputs/hallmark_ifng.tsv"))))

groups <- PB$meta; out(groups, "groups")
lib <- data.frame(profile = colnames(PB$counts), lib_size = colSums(PB$counts)); out(lib, "library_sizes")

summ <- function(delta) {
  set.seed(SEED); n <- length(delta)
  bt <- replicate(B_BOOT, mean(delta[sample.int(n, n, TRUE)]))
  ci <- ci_t(delta)
  data.frame(n_donors = n, theta = mean(delta), median = stats::median(delta), sd = stats::sd(delta), ci_lower = ci[1], ci_upper = ci[2],
             boot_lower = qtl(bt, 0.025), boot_upper = qtl(bt, 0.975), n_positive = sum(delta > 0),
             signflip_p_two_sided = mean(abs(as.vector(as.matrix(expand.grid(rep(list(c(-1, 1)), n))) %*% delta) / n) >= abs(mean(delta)) - 1e-12),
             sign_test_p = stats::binom.test(sum(delta > 0), sum(delta != 0))$p.value)
}

transform_set <- function(pb) {
  nm <- logcpm_by_lineage(pb, 2)
  eff <- stats::setNames(nm$norm$eff_lib_size, nm$norm$profile)[colnames(pb$counts)]
  Y05 <- logcpm_by_lineage(pb, 0.5)$Y
  Yfx <- logcpm_fixed(pb$counts, eff, 1)
  Yalt <- do.call(cbind, lapply(c(MONO, NK), function(L) {
    a <- norm_lineage(pb, L, ifn_linked)
    logcpm_hand(a$cnt, a$eff, 2 / mean(eff[a$profiles]))
  }))[, colnames(pb$counts)]
  list(Y = list(prior2 = nm$Y, prior0.5 = Y05, log2_cpm1 = Yfx, tmm_ifn_excluded = Yalt), norm = nm$norm)
}

contrast_of <- function(Y, pb, genes) donor_contrasts(induction(Y, pb$meta, genes), MONO, NK)

TS <- transform_set(PB)
off <- do.call(rbind, lapply(c(MONO, NK), function(L) {
  e <- mean(TS$norm$eff_lib_size[TS$norm$lineage == L])
  data.frame(lineage = L, mean_eff_lib = e, ctrl_mean_lib = mean(TS$norm$lib_size[TS$norm$lineage == L & grepl("ctrl", TS$norm$profile)]),
             stim_mean_lib = mean(TS$norm$lib_size[TS$norm$lineage == L & grepl("stim", TS$norm$profile)]),
             c_prior2_cpm = 2e6 / e, c_prior0.5_cpm = 0.5e6 / e)
}))
out(TS$norm, "normalization"); out(off, "offsets")

est <- list(); dv <- list()
for (gs in names(GS)) for (tr in names(TS$Y)) {
  d <- contrast_of(TS$Y[[tr]], PB, GS[[gs]])
  est[[length(est) + 1]] <- data.frame(gene_set = gs, transformation = tr, control = "pooled_PBS", summ(d$delta))
  dv[[length(dv) + 1]] <- data.frame(gene_set = gs, transformation = tr, control = "pooled_PBS", d)
}
for (w in WELLS) {
  pw <- hcd_pb(MONO_T, NK_T, "IFN-beta", DONORS, ctrl_well = w)
  tw <- transform_set(pw)
  for (tr in c("prior2", "log2_cpm1")) {
    d <- contrast_of(tw$Y[[tr]], pw, GS$panel_10)
    est[[length(est) + 1]] <- data.frame(gene_set = "panel_10", transformation = tr, control = paste0("PBS_well_", w), summ(d$delta))
    dv[[length(dv) + 1]] <- data.frame(gene_set = "panel_10", transformation = tr, control = paste0("PBS_well_", w), d)
  }
}
est <- do.call(rbind, est); dv <- do.call(rbind, dv)
sw <- est[grepl("well", est$control), ]
est <- rbind(est, do.call(rbind, lapply(c("prior2", "log2_cpm1"), function(tr) {
  x <- sw[sw$transformation == tr, ]
  m <- stats::aggregate(delta ~ donor, dv[grepl("well", dv$control) & dv$transformation == tr, ], mean)
  data.frame(gene_set = "panel_10", transformation = tr, control = "mean_of_6_single_PBS_wells", summ(m$delta))
})))
for (thr in c(50, 100)) {
  keep_d <- names(which(tapply(PB$meta$n_cells, PB$meta$donor, min) >= thr))
  for (tr in c("prior2", "log2_cpm1")) {
    if (length(keep_d) < 3) next
    sub <- list(counts = PB$counts[, PB$meta$donor %in% keep_d], meta = PB$meta[PB$meta$donor %in% keep_d, ])
    ts <- transform_set(sub)
    d <- contrast_of(ts$Y[[tr]], sub, GS$panel_10)
    est <- rbind(est, data.frame(gene_set = "panel_10", transformation = tr, control = sprintf("pooled_PBS_min_cells_%d", thr), summ(d$delta)))
  }
}
out(est, "estimates"); out(dv, "donor_contrasts")

prim <- dv[dv$gene_set == "panel_10" & dv$transformation == "prior2" & dv$control == "pooled_PBS", ]
out(loo(prim$delta, prim$donor), "leave_one_donor_out")

gc_by <- function(Y) {
  gc <- gene_contrasts(Y, PB$meta, GS$panel_10)
  data.frame(gene = core, mono = rowMeans(gc$mono), nk = rowMeans(gc$nk), theta_g = rowMeans(gc$mono - gc$nk),
             n_donors_positive = rowSums(gc$mono - gc$nk > 0))
}
gl <- rbind(data.frame(transformation = "prior2", gc_by(TS$Y$prior2)), data.frame(transformation = "log2_cpm1", gc_by(TS$Y$log2_cpm1)))
gl$theta_leave_gene_out <- unlist(lapply(split(gl$theta_g, gl$transformation)[unique(gl$transformation)], function(x) (sum(x) - x) / (length(x) - 1)))
ba <- do.call(rbind, lapply(c(MONO, NK), function(L) {
  j <- PB$meta$profile[PB$meta$lineage == L & PB$meta$cond == "ctrl"]
  s <- PB$meta$profile[PB$meta$lineage == L & PB$meta$cond == "stim"]
  e <- stats::setNames(TS$norm$eff_lib_size, TS$norm$profile)
  cpm <- t(t(PB$counts[core, c(j, s)]) / e[c(j, s)]) * 1e6
  data.frame(gene = core, lineage = L, ctrl_mean_count = rowMeans(PB$counts[core, j]), ctrl_mean_cpm = rowMeans(cpm[, j]),
             stim_mean_cpm = rowMeans(cpm[, s]), ctrl_detected_donors = rowSums(PB$counts[core, j] > 0))
}))
out(gl, "gene_contributions"); out(ba, "gene_baseline_abundance")

Yf <- TS$Y$log2_cpm1
bsr <- do.call(rbind, lapply(DONORS, function(d) do.call(rbind, lapply(c(MONO, NK), function(L) {
  p <- function(c) PB$meta$profile[PB$meta$donor == d & PB$meta$lineage == L & PB$meta$cond == c]
  data.frame(donor = d, lineage = L, B = mean(Yf[core, p("ctrl")]), S = mean(Yf[core, p("stim")]))
}))))
bsr$R <- bsr$S - bsr$B
w <- stats::reshape(bsr, idvar = "donor", timevar = "lineage", direction = "wide")
w$delta_ctrl <- w$B.mono - w$B.nk; w$delta_stim <- w$S.mono - w$S.nk; w$theta_d <- w$R.mono - w$R.nk
add("theta = Delta_stim - Delta_ctrl", max(abs(w$theta_d - (w$delta_stim - w$delta_ctrl))) < 1e-10)
out(bsr, "baseline_stimulated_levels"); out(w, "baseline_decomposition")

set.seed(SEED)
base <- sapply(c(MONO, NK), function(L) rowMeans(TS$Y$prior2[, PB$meta$profile[PB$meta$lineage == L & PB$meta$cond == "ctrl"], drop = FALSE]))
eligible <- setdiff(intersect(TS$norm$profile[0], character()), character())
nmk <- logcpm_by_lineage(PB, 2)$keep
eligible <- setdiff(intersect(nmk[[MONO]], nmk[[NK]]), ifn_linked)
pools <- ref_pools(base, core, eligible, K_REF)
rp <- t(replicate(N_REF, sample_panel(pools)))
ref_theta <- apply(rp, 1, function(g) mean(contrast_of(TS$Y$prior2, PB, g)$delta))
hk <- c("ACTB", "PPIA", "TBP", "HPRT1", "PGK1", "GUSB", "YWHAZ", "SDHA", "HMBS", "POLR2A")
hk_ok <- all(map_genes(hk, sym, sym)$status == "mapped")
hk_d <- if (hk_ok) contrast_of(TS$Y$prior2, PB, hk) else NULL
th0 <- mean(prim$delta)
refs <- data.frame(panel = c("panel_10", "housekeeping_10", "matched_random_q025", "matched_random_median", "matched_random_q975"),
                   theta = c(th0, if (hk_ok) mean(hk_d$delta) else NA, qtl(ref_theta, 0.025), stats::median(ref_theta), qtl(ref_theta, 0.975)),
                   frac_abs_ge_panel = c(NA, NA, mean(abs(ref_theta) >= abs(th0)), NA, NA), n_eligible = length(eligible))
out(refs, "reference_panels"); out(data.frame(draw = seq_along(ref_theta), theta = ref_theta), "reference_panel_draws")

LIG <- c("IFN-alpha1", "IFN-omega", "IFN-epsilon", "IFN-gamma", "IFN-lambda1", "IFN-lambda2", "IFN-lambda3", "TNF-alpha", "IL-6", "IL-15")
lig_d <- list(); lig_g <- list()
for (cy in c("IFN-beta", LIG)) {
  p <- if (cy == "IFN-beta") PB else hcd_pb(MONO_T, NK_T, cy, DONORS)
  add(sprintf("%s counts valid", cy), counts_valid(p$counts))
  t2 <- transform_set(p)
  for (tr in c("prior2", "log2_cpm1")) {
    R <- induction(t2$Y[[tr]], p$meta, GS$panel_10)
    d <- donor_contrasts(R, MONO, NK)
    lig_d[[length(lig_d) + 1]] <- data.frame(cytokine = cy, transformation = tr, d)
    gcy <- gene_contrasts(t2$Y[[tr]], p$meta, GS$panel_10)
    lig_g[[length(lig_g) + 1]] <- rbind(
      data.frame(cytokine = cy, transformation = tr, lineage = MONO, gene = rep(core, ncol(gcy$mono)), donor = rep(gcy$donors, each = length(core)), lfc = as.vector(gcy$mono)),
      data.frame(cytokine = cy, transformation = tr, lineage = NK, gene = rep(core, ncol(gcy$nk)), donor = rep(gcy$donors, each = length(core)), lfc = as.vector(gcy$nk)))
  }
}
lig_d <- do.call(rbind, lig_d); lig_g <- do.call(rbind, lig_g)
lig_s <- do.call(rbind, lapply(split(lig_d, list(lig_d$cytokine, lig_d$transformation), drop = TRUE), function(x) {
  ref <- lig_d[lig_d$cytokine == "IFN-beta" & lig_d$transformation == x$transformation[1], ]
  dd <- x$delta - ref$delta[match(x$donor, ref$donor)]
  s <- summ(x$delta)
  data.frame(cytokine = x$cytokine[1], transformation = x$transformation[1], mean_R_mono = mean(x$R_mono), mean_R_nk = mean(x$R_nk),
             responsive = max(mean(x$R_mono), mean(x$R_nk)) > 0.5, s,
             diff_vs_ifnb = if (x$cytokine[1] == "IFN-beta") NA else mean(dd),
             diff_ci_lower = if (x$cytokine[1] == "IFN-beta") NA else ci_t(dd)[1],
             diff_ci_upper = if (x$cytokine[1] == "IFN-beta") NA else ci_t(dd)[2],
             diff_signflip_p = if (x$cytokine[1] == "IFN-beta") NA else mean(abs(as.vector(as.matrix(expand.grid(rep(list(c(-1, 1)), length(dd)))) %*% dd) / length(dd)) >= abs(mean(dd)) - 1e-12))
}))
lig_s$diff_p_holm <- NA
for (tr in unique(lig_s$transformation)) {
  k <- lig_s$transformation == tr & lig_s$cytokine != "IFN-beta"
  lig_s$diff_p_holm[k] <- stats::p.adjust(lig_s$diff_signflip_p[k], "holm")
}
out(lig_s, "ligand_summary"); out(lig_d, "ligand_donor_contrasts"); out(lig_g, "ligand_gene_lfc")

cc <- do.call(rbind, chk); out(cc, "checks")
writeLines(utils::capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
utils::write.table(data.frame(item = c("run_id", "git_sha", "spec_md5", "finished_utc"),
                              value = c(RUN_ID, sha[1], unname(tools::md5sum(file.path(D, "specification.tsv"))), format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))),
                   file.path(OUT, "run_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cc[, 1:3])
if (!all(cc$pass)) stop("checks failed", call. = FALSE)
print(est[, c("gene_set", "transformation", "control", "n_donors", "theta", "ci_lower", "ci_upper", "boot_lower", "boot_upper", "n_positive", "signflip_p_two_sided")], digits = 3)
print(lig_s[lig_s$transformation == "prior2", c("cytokine", "mean_R_mono", "mean_R_nk", "theta", "ci_lower", "ci_upper", "n_positive", "diff_vs_ifnb", "diff_p_holm")], digits = 3)
print(refs); print(off); print(gl, digits = 3)
