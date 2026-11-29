for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/time-course/utils_gse226572.R",
            "analysis/cytokine-dictionary/utils_hcd.R", "analysis/count-model/utils_count_model.R")) source(f)
D <- "analysis/count-model"; OUT <- "results/count-model"
if (!spec_gate(file.path(D, "specification.tsv"), file.path(D, "spec_history.tsv"))) stop("specification.tsv differs from spec_history.tsv", call. = FALSE)
sha <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), error = function(e) "nogit")
dirty <- length(system2("git", c("status", "--porcelain", "--", D, "analysis/shared", "analysis/cytokine-dictionary"), stdout = TRUE)) > 0
RUN_ID <- paste0(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), "-", sha[1], if (dirty) "-dirty" else "")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- 20261126; NBOOT <- as.integer(Sys.getenv("CM_NBOOT", "200"))
out <- function(df, name) write_result(df, paste0(name, ".csv"), RUN_ID, dir = OUT)
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv"); cand <- cand[cand$set == "core", ]

cohorts <- list()
sce <- load_kang("cache/Kang18_8vs8.Rda")
cd <- as.data.frame(SummarizedExperiment::colData(sce)); cnt <- SingleCellExperiment::counts(sce)
lin <- c("CD14+ Monocytes" = MONO, "NK cells" = NK)[as.character(cd$cell)]
keep <- as.character(cd$multiplets) %in% "singlet" & !is.na(cd$ind) & as.character(cd$stim) %in% c("ctrl", "stim") &
  !is.na(cd$cell) & !is.na(lin) & Matrix::colSums(cnt) > 0 & Matrix::colSums(cnt > 0) >= 200
donors_k <- strsplit(utils::read.csv("results/primary-contrast/primary-estimate/analysis_set.csv")$donors, ";")[[1]]
keep <- keep & as.character(cd$ind) %in% donors_k
pk <- pseudobulk(cnt[, keep], data.frame(donor = as.character(cd$ind[keep]), lineage = unname(lin[keep]), cond = as.character(cd$stim[keep])))
pk$counts <- pk$counts[Matrix::rowSums(pk$counts) > 0 | rownames(pk$counts) %in% core, ]
cohorts$GSE96583 <- list(pb = pk, panel = stats::setNames(map_genes(core, rownames(pk$counts), rownames(pk$counts))$row, core), ctrl = "ctrl", stim = "stim", boot = TRUE)
rm(sce, cnt); invisible(gc())

hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
stopifnot(nrow(hs) == 20, all(unname(tools::md5sum(hs$file)) == hs$md5))
hs$profile <- paste(hs$donor, hs$lineage, hs$cond, sep = "|"); hs <- hs[order(hs$profile), ]
pbc <- list(); Gh <- NULL
for (i in seq_len(nrow(hs))) {
  x <- read_hirisa_h5(hs$file[i]); if (is.null(Gh)) Gh <- x$features$id
  stopifnot(identical(x$features$id, Gh))
  k <- (if (hs$lineage[i] == MONO) x$meta$celltype.l2 == "CD14 Mono" else x$meta$celltype.l1 == "NK") & x$meta$n_genes >= 200
  pbc[[i]] <- Matrix::rowSums(x$counts[, k, drop = FALSE]); rm(x); invisible(gc())
}
ph <- list(counts = do.call(cbind, pbc), meta = data.frame(profile = hs$profile, donor = hs$donor, lineage = hs$lineage, cond = hs$cond))
dimnames(ph$counts) <- list(Gh, hs$profile)
ens <- stats::setNames(cand$ENSEMBL[match(core, cand$symbol)], core)
cohorts$HIRISA <- list(pb = ph, panel = ens, ctrl = "ctrl", stim = "stim", boot = TRUE)

DONORS <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
phc <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DONORS); phc$parts <- NULL
cohorts$HCD <- list(pb = phc, panel = stats::setNames(core, core), ctrl = "ctrl", stim = "stim", boot = TRUE)

sel <- readRDS("cache/gse226572/selected_cells.rds")
cm <- sel$meta; pkk <- which(cm$time %in% c("0h", "4h", "24h") & cm$label %in% c("CD14 Mono", "NK"))
pg <- pseudobulk(sel$counts[, pkk], data.frame(donor = cm$donor[pkk], lineage = c("CD14 Mono" = MONO, "NK" = NK)[cm$label[pkk]], cond = cm$time[pkk]))
rm(sel); invisible(gc())
cohorts$GSE226572_4h <- list(pb = pg, panel = ens, ctrl = "0h", stim = "4h", boot = FALSE)
cohorts$GSE226572_24h <- list(pb = pg, panel = ens, ctrl = "0h", stim = "24h", boot = FALSE)

G <- list(); S <- list(); DG <- list(); BT <- list(); LD <- list(); TG <- list()
for (nm in names(cohorts)) {
  z <- cohorts[[nm]]
  stopifnot(counts_valid(z$pb$counts), all(z$panel %in% rownames(z$pb$counts)))
  for (v in list(c("joint", FALSE), c("lineage", FALSE), c("joint", TRUE))) {
    f <- fit_cm(z$pb, z$panel, z$ctrl, z$stim, norm = v[1], force = as.logical(v[2]))
    lab <- paste0(v[1], if (as.logical(v[2])) "_forced" else "")
    G[[length(G) + 1]] <- data.frame(cohort = nm, spec = lab, f$genes)
    S[[length(S) + 1]] <- data.frame(cohort = nm, spec = lab, Gamma_panel = f$Gamma)
    DG[[length(DG) + 1]] <- data.frame(cohort = nm, spec = lab, f$diag)
  }
  TG[[length(TG) + 1]] <- data.frame(cohort = nm, theta_g(z$pb, z$panel, z$ctrl, z$stim))
  LD[[length(LD) + 1]] <- data.frame(cohort = nm, lodo_cm(z$pb, z$panel, z$ctrl, z$stim))
  if (z$boot && NBOOT > 0) {
    b <- boot_cm(z$pb, z$panel, z$ctrl, z$stim, NBOOT)
    BT[[length(BT) + 1]] <- data.frame(cohort = nm, B = NBOOT, n_failed = sum(is.na(b)), boot_lower = qtl(b[!is.na(b)], 0.025),
                                       boot_median = stats::median(b, na.rm = TRUE), boot_upper = qtl(b[!is.na(b)], 0.975))
  }
  message(nm, " done")
}
G <- do.call(rbind, G); S <- do.call(rbind, S); DG <- do.call(rbind, DG); TG <- do.call(rbind, TG); LD <- do.call(rbind, LD)
BT <- if (length(BT)) do.call(rbind, BT) else data.frame(cohort = character(), B = integer(), n_failed = integer(), boot_lower = numeric(), boot_median = numeric(), boot_upper = numeric())
cmp <- merge(G[G$spec == "joint", c("cohort", "gene", "gamma", "ci_lower", "ci_upper")],
             stats::reshape(TG, idvar = c("cohort", "gene"), timevar = "transformation", direction = "wide"), by = c("cohort", "gene"))
agree <- do.call(rbind, lapply(split(cmp, cmp$cohort), function(x) data.frame(cohort = x$cohort[1],
  Gamma_panel = mean(x$gamma), theta_prior2 = mean(x$theta_g.prior2), theta_log2_cpm1 = mean(x$theta_g.log2_cpm1),
  spearman_gamma_theta_prior2 = stats::cor(x$gamma, x$theta_g.prior2, method = "spearman"),
  genes_same_sign_prior2 = sum(sign(x$gamma) == sign(x$theta_g.prior2)), n_genes = nrow(x))))
summ <- merge(merge(S[S$spec == "joint", c("cohort", "Gamma_panel")], BT, by = "cohort", all.x = TRUE), agree[, -2], by = "cohort")
out(G, "gene_interactions"); out(S, "panel_interactions"); out(DG, "diagnostics"); out(TG, "theta_g"); out(LD, "leave_one_donor_out")
out(BT, "bootstrap"); out(cmp, "comparison_by_gene"); out(summ, "summary")
writeLines(utils::capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
utils::write.table(data.frame(item = c("run_id", "git_sha", "spec_md5", "n_boot", "finished_utc"),
                              value = c(RUN_ID, sha[1], unname(tools::md5sum(file.path(D, "specification.tsv"))), NBOOT, format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))),
                   file.path(OUT, "run_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(DG, digits = 3); print(S, digits = 3); print(summ, digits = 3); print(LD, digits = 3)
print(G[G$spec == "joint", c("cohort", "gene", "passed_filter", "gamma", "ci_lower", "ci_upper", "fdr_panel")], digits = 3)
