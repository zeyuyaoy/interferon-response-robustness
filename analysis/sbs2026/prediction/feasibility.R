for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/time-course/utils_gse226572.R",
            "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
OUT <- "results/sbs2026/prediction"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv"); cand <- cand[cand$set == "core", ]
ifna <- unique(utils::read.delim("analysis/inputs/hallmark_ifna.tsv")$gene_symbol)
ifng <- unique(utils::read.delim("analysis/inputs/hallmark_ifng.tsv")$gene_symbol)
GROUPS <- list(core_outcome = core, receptor = c("IFNAR1", "IFNAR2"), signalling = c("JAK1", "TYK2", "STAT1", "STAT2", "IRF9"),
               feedback = c("USP18", "SOCS1", "SOCS3", "ISG15"), hallmark_ifna_minus_core = setdiff(ifna, core),
               hallmark_ifng = ifng, identity_mono = MARKERS[["CD14 Mono"]], identity_nk = MARKERS[["NK"]])

to_symbol <- function(cnt, sym) {
  ok <- !is.na(sym) & !(sym %in% sym[duplicated(sym)])
  x <- cnt[ok, , drop = FALSE]; rownames(x) <- sym[ok]; x
}

pb <- list()
sce <- load_kang("cache/Kang18_8vs8.Rda")
cd <- as.data.frame(SummarizedExperiment::colData(sce)); cnt <- SingleCellExperiment::counts(sce)
lin <- c("CD14+ Monocytes" = MONO, "NK cells" = NK)[as.character(cd$cell)]
keep <- as.character(cd$multiplets) %in% "singlet" & !is.na(cd$ind) & as.character(cd$stim) %in% c("ctrl", "stim") &
  !is.na(cd$cell) & !is.na(lin) & Matrix::colSums(cnt) > 0 & Matrix::colSums(cnt > 0) >= 200
donors_k <- strsplit(utils::read.csv("results/primary-contrast/primary-estimate/analysis_set.csv")$donors, ";")[[1]]
keep <- keep & as.character(cd$ind) %in% donors_k
p <- pseudobulk(cnt[, keep], data.frame(donor = as.character(cd$ind[keep]), lineage = unname(lin[keep]), cond = as.character(cd$stim[keep])))
pb$GSE96583 <- list(counts = to_symbol(p$counts, rownames(p$counts)), lib = colSums(p$counts), meta = p$meta, platform = "10x 3' v2 (droplet)")
rm(sce, cnt); invisible(gc())

hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
stopifnot(nrow(hs) == 20, all(unname(tools::md5sum(hs$file)) == hs$md5))
hs$profile <- paste(hs$donor, hs$lineage, hs$cond, sep = "|"); hs <- hs[order(hs$profile), ]
pbc <- list(); nc <- integer(); Fh <- NULL
for (i in seq_len(nrow(hs))) {
  x <- read_hirisa_h5(hs$file[i]); if (is.null(Fh)) Fh <- x$features
  stopifnot(identical(x$features$id, Fh$id))
  k <- (if (hs$lineage[i] == MONO) x$meta$celltype.l2 == "CD14 Mono" else x$meta$celltype.l1 == "NK") & x$meta$n_genes >= 200
  pbc[[i]] <- Matrix::rowSums(x$counts[, k, drop = FALSE]); nc[i] <- sum(k); rm(x); invisible(gc())
}
ch <- do.call(cbind, pbc); dimnames(ch) <- list(Fh$id, hs$profile)
stopifnot(all(Fh$name[match(cand$ENSEMBL, Fh$id)] == cand$symbol))
pb$HIRISA <- list(counts = to_symbol(ch, Fh$name), lib = colSums(ch),
                  meta = data.frame(profile = hs$profile, donor = hs$donor, lineage = hs$lineage, cond = hs$cond, n_cells = nc), platform = "10x Flex (probe)")

DONORS <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
ph <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DONORS)
pb$HCD <- list(counts = to_symbol(ph$counts, rownames(ph$counts)), lib = colSums(ph$counts), meta = ph$meta, platform = "Parse split-pool")

sel <- readRDS("cache/gse226572/selected_cells.rds")
cm <- sel$meta; pk <- which(cm$label %in% c("CD14 Mono", "NK"))
pg <- pseudobulk(sel$counts[, pk], data.frame(donor = cm$donor[pk], lineage = c("CD14 Mono" = MONO, "NK" = NK)[cm$label[pk]], cond = cm$time[pk]))
stopifnot(identical(sel$features$id, rownames(sel$counts)))
pb$GSE226572 <- list(counts = to_symbol(pg$counts, sel$features$name[match(rownames(pg$counts), sel$features$id)]), lib = colSums(pg$counts), meta = pg$meta, platform = "10x 3' (droplet)")
rm(sel); invisible(gc())

CTRL <- c(GSE96583 = "ctrl", HIRISA = "ctrl", HCD = "ctrl", GSE226572 = "0h")
STIM <- c(GSE96583 = "stim", HIRISA = "stim", HCD = "stim", GSE226572 = "24h")
common <- Reduce(intersect, lapply(pb, function(z) rownames(z$counts)))

rows <- list()
add <- function(cohort, item, value, note = "") rows[[length(rows) + 1]] <<- data.frame(cohort = cohort, item = item, value = as.character(value), note = note)
for (nm in names(pb)) {
  m <- pb[[nm]]$meta
  cells <- function(l, c) m$n_cells[m$lineage == l & m$cond == c]
  pairs <- unique(m[m$cond %in% c(CTRL[nm], STIM[nm]), c("donor", "lineage", "cond")])
  ok_dl <- aggregate(cond ~ donor + lineage, pairs, function(v) all(c(CTRL[nm], STIM[nm]) %in% v))
  ok_d <- tapply(ok_dl$cond, ok_dl$donor, function(v) length(v) == 2 && all(v))
  add(nm, "platform", pb[[nm]]$platform)
  add(nm, "independent_donors", length(unique(m$donor)))
  add(nm, "conditions_available", paste(sort(unique(m$cond)), collapse = ";"))
  add(nm, "control_condition", CTRL[nm]); add(nm, "stimulated_condition_used", STIM[nm], if (nm == "GSE226572") "24 h only; 4 h is closer to GSE96583 6 h but 24 h matches HIRISA/HCD duration; other times not used" else "")
  add(nm, "matched_donor_lineage_pairs", sum(ok_dl$cond), "donor x lineage with both untreated and stimulated pseudobulk")
  add(nm, "donors_with_both_lineages_matched", sum(ok_d))
  add(nm, "min_cells_per_used_profile", min(m$n_cells[m$cond %in% c(CTRL[nm], STIM[nm])]))
  if (nm == "GSE226572") {
    tt <- table(m$donor, m$cond)
    add(nm, "repeated_conditions_per_donor", paste(sprintf("%s:%d", rownames(tt), rowSums(tt > 0) / 1), collapse = ";"), "count of time points with >=1 lineage profile; D38/D39 lack 8h, D34 lacks 1h")
    add(nm, "pairs_if_all_timepoints_used", sum(m$cond != "0h"), "not independent: same donor and same 0h baseline")
  }
  add(nm, "genes_symbol_unique", nrow(pb[[nm]]$counts))
  for (g in names(GROUPS)) add(nm, paste0("genes_present_", g), sprintf("%d/%d", sum(GROUPS[[g]] %in% rownames(pb[[nm]]$counts)), length(GROUPS[[g]])),
                               paste(setdiff(GROUPS[[g]], rownames(pb[[nm]]$counts)), collapse = ";"))
}
add("all", "independent_donors_total", sum(sapply(pb, function(z) length(unique(z$meta$donor)))))
add("all", "cohorts", length(pb))
add("all", "genes_common_all_four", length(common), "exact symbol match after dropping duplicated symbols; HIRISA/GSE226572 mapped by features/name; core genes checked against candidate_rows ENSEMBL")
for (g in names(GROUPS)) add("all", paste0("genes_common_", g), sprintf("%d/%d", sum(GROUPS[[g]] %in% common), length(GROUPS[[g]])), paste(setdiff(GROUPS[[g]], common), collapse = ";"))
n_d <- sapply(pb, function(z) length(unique(z$meta$donor)))
add("all", "gate_20_donors_in_3_cohorts", sum(n_d) >= 20 && length(n_d) >= 3, sprintf("donors per cohort %s; without GSE226572: %d donors in 3 cohorts", paste(n_d, collapse = "/"), sum(n_d[names(n_d) != "GSE226572"])))
add("all", "rows_per_model", 2 * sum(n_d), "one untreated->stimulated pair per donor x lineage, 2 per donor; effective sample size is donors (28) and for LOCO cohorts (4)")
fe <- do.call(rbind, rows)
utils::write.csv(fe, file.path(OUT, "feasibility.csv"), row.names = FALSE)
genes_keep <- unique(c(common[common %in% unlist(GROUPS)], intersect(unlist(GROUPS), common)))
saveRDS(list(pb = lapply(pb, function(z) list(counts = z$counts[intersect(unlist(GROUPS), rownames(z$counts)), , drop = FALSE], lib = z$lib, meta = z$meta)),
             common = common, groups = GROUPS, ctrl = CTRL, stim = STIM), file.path(OUT, "pseudobulk_features.rds"))
print(fe, right = FALSE)
