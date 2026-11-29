for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/time-course/utils_gse226572.R",
            "analysis/cytokine-dictionary/utils_hcd.R")) source(f)
D <- "analysis/subtypes"; OUT <- "results/subtypes"
if (!spec_gate(file.path(D, "specification.tsv"), file.path(D, "spec_history.tsv"))) stop("specification.tsv differs from spec_history.tsv", call. = FALSE)
sha <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), error = function(e) "nogit")
dirty <- length(system2("git", c("status", "--porcelain", "--", D, "analysis/shared", "analysis/cytokine-dictionary"), stdout = TRUE)) > 0
RUN_ID <- paste0(format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"), "-", sha[1], if (dirty) "-dirty" else "")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) write_result(df, paste0(name, ".csv"), RUN_ID, dir = OUT)
MIN_CELLS <- 20
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv")
MARK <- c("CD14", "FCGR3A", "NCAM1", "GNLY", "XCL1")

hcd_sub <- function() {
  donors <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
  types <- c("CD14_Mono", "CD16_Mono", "NK_CD56hi", "NK_CD56low")
  cnt <- list(); cells <- list()
  for (ct in types) {
    m <- list(); n <- c()
    for (cy in c("PBS", "IFN-beta")) {
      x <- read_hcd(hcd_file(ct, cy))
      i <- match(donors, x$obs$donor)
      k <- paste(donors, c(PBS = "ctrl", "IFN-beta" = "stim")[[cy]], sep = "|")
      X <- matrix(0, nrow(x$X), length(donors), dimnames = list(rownames(x$X), k))
      X[, !is.na(i)] <- as.matrix(x$X[, i[!is.na(i)], drop = FALSE])
      m[[cy]] <- X; n[k] <- ifelse(is.na(i), 0L, x$obs$n_cells[i])
    }
    cnt[[ct]] <- do.call(cbind, m); cells[[ct]] <- n
  }
  list(counts = cnt, cells = cells, donors = donors, panel = stats::setNames(core, core), markers = stats::setNames(MARK, MARK))
}

hirisa_sub <- function() {
  hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
  stopifnot(nrow(hs) == 20, all(unname(tools::md5sum(hs$file)) == hs$md5))
  lab <- list(mono = c(CD14_Mono = "CD14 Mono", CD16_Mono = "CD16 Mono"), nk = c(NK_CD56dim = "NK", NK_CD56bright = "NK_CD56bright"))
  cnt <- list(); cells <- list(); G <- NULL
  for (i in seq_len(nrow(hs))) {
    x <- read_hirisa_h5(hs$file[i]); if (is.null(G)) G <- x$features$id
    stopifnot(identical(x$features$id, G))
    key <- paste(hs$donor[i], hs$cond[i], sep = "|")
    for (st in names(lab[[hs$lineage[i]]])) {
      k <- x$meta$celltype.l2 == lab[[hs$lineage[i]]][[st]] & x$meta$n_genes >= 200
      v <- matrix(Matrix::rowSums(x$counts[, k, drop = FALSE]), ncol = 1, dimnames = list(G, key))
      cnt[[st]] <- cbind(cnt[[st]], v); cells[[st]][key] <- sum(k)
    }
    rm(x); invisible(gc())
  }
  list(counts = cnt, cells = cells, donors = sort(unique(hs$donor)),
       panel = stats::setNames(cand$ENSEMBL[cand$set == "core"][match(core, cand$symbol[cand$set == "core"])], core),
       markers = NULL)
}

make_pb <- function(sd, mono_t, nk_t, donors) {
  keys <- as.vector(t(outer(donors, c("ctrl", "stim"), paste, sep = "|")))
  one <- function(types, L) {
    X <- Reduce(`+`, lapply(types, function(t) sd$counts[[t]][, keys, drop = FALSE]))
    n <- Reduce(`+`, lapply(types, function(t) sd$cells[[t]][keys]))
    colnames(X) <- paste(sub("\\|.*", "", keys), L, sub(".*\\|", "", keys), sep = "|")
    list(X = X, meta = data.frame(profile = colnames(X), donor = sub("\\|.*", "", keys), lineage = L, cond = sub(".*\\|", "", keys), n_cells = unname(n)))
  }
  a <- one(mono_t, MONO); b <- one(nk_t, NK)
  cnt <- cbind(a$X, b$X); meta <- rbind(a$meta, b$meta); o <- order(meta$profile)
  list(counts = cnt[, o], meta = meta[o, ])
}

eligible_donors <- function(sd, types) {
  ok <- sapply(sd$donors, function(d) all(sapply(types, function(t) all(sd$cells[[t]][paste(d, c("ctrl", "stim"), sep = "|")] >= MIN_CELLS))))
  sd$donors[ok]
}

contrast_set <- function(sd, defs, cohort) {
  res <- list(); dv <- list()
  for (nm in names(defs)) {
    dn <- eligible_donors(sd, c(defs[[nm]]$mono, defs[[nm]]$nk))
    if (length(dn) < 2) { res[[nm]] <- data.frame(cohort = cohort, contrast = nm, transformation = NA, n_donors = length(dn), theta = NA, ci_lower = NA, ci_upper = NA, n_positive = NA); next }
    pb <- make_pb(sd, defs[[nm]]$mono, defs[[nm]]$nk, dn)
    nmz <- logcpm_by_lineage(pb, 2)
    eff <- stats::setNames(nmz$norm$eff_lib_size, nmz$norm$profile)[colnames(pb$counts)]
    for (tr in c("prior2", "log2_cpm1")) {
      Y <- if (tr == "prior2") nmz$Y else logcpm_fixed(pb$counts, eff, 1)
      d <- donor_contrasts(induction(Y, pb$meta, sd$panel), MONO, NK)
      ci <- ci_t(d$delta)
      res[[paste(nm, tr)]] <- data.frame(cohort = cohort, contrast = nm, transformation = tr, n_donors = nrow(d), theta = mean(d$delta),
                                         ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(d$delta > 0))
      dv[[paste(nm, tr)]] <- data.frame(cohort = cohort, contrast = nm, transformation = tr, d)
    }
  }
  list(res = do.call(rbind, res), dv = do.call(rbind, dv))
}

cpm_raw <- function(X) t(t(X) / colSums(X)) * 1e6

standardize <- function(sd, mono_t, nk_t, cohort, label) {
  dn <- eligible_donors(sd, c(mono_t, nk_t))
  pb <- make_pb(sd, mono_t, nk_t, dn)
  nmz <- logcpm_by_lineage(pb, 2)
  cL <- sapply(c(MONO, NK), function(L) 2e6 / mean(nmz$norm$eff_lib_size[nmz$norm$lineage == L]))
  ctrl_keys <- paste(dn, "ctrl", sep = "|")
  weights <- function(types, scheme, d) {
    if (length(types) == 1) return(stats::setNames(1, types))
    w <- switch(scheme,
                cohort_cells = sapply(types, function(t) sum(sd$cells[[t]][ctrl_keys])),
                donor_cells = sapply(types, function(t) sd$cells[[t]][[paste(d, "ctrl", sep = "|")]]),
                cohort_umis = sapply(types, function(t) sum(sd$counts[[t]][, ctrl_keys])))
    stats::setNames(as.numeric(w) / sum(w), types)
  }
  lin_profile <- function(types, scheme, d, cond) {
    key <- paste(d, cond, sep = "|")
    if (scheme == "aggregate") {
      X <- Reduce(`+`, lapply(types, function(t) sd$counts[[t]][, key, drop = FALSE]))
      return(cpm_raw(X)[sd$panel, 1])
    }
    w <- weights(types, scheme, d)
    Reduce(`+`, lapply(types, function(t) w[[t]] * cpm_raw(sd$counts[[t]][, key, drop = FALSE])[sd$panel, 1]))
  }
  rows <- list()
  for (scheme in c("aggregate", "cohort_cells", "donor_cells", "cohort_umis")) for (off in c("c1", "cL")) {
    delta <- sapply(dn, function(d) {
      R <- sapply(c(MONO, NK), function(L) {
        ty <- if (L == MONO) mono_t else nk_t
        cc <- if (off == "c1") 1 else cL[[L]]
        mean(log2(lin_profile(ty, scheme, d, "stim") + cc) - log2(lin_profile(ty, scheme, d, "ctrl") + cc))
      })
      R[[MONO]] - R[[NK]]
    })
    ci <- ci_t(delta)
    rows[[length(rows) + 1]] <- data.frame(cohort = cohort, contrast = label, weights = scheme, offset = off, n_donors = length(dn),
                                           theta = mean(delta), ci_lower = ci[1], ci_upper = ci[2], n_positive = sum(delta > 0))
  }
  w <- do.call(rbind, lapply(list(mono = mono_t, nk = nk_t), function(ty) if (length(ty) > 1)
    data.frame(cohort = cohort, contrast = label, subtype = ty, cohort_cell_weight = weights(ty, "cohort_cells"), cohort_umi_weight = weights(ty, "cohort_umis"))))
  list(est = do.call(rbind, rows), w = w)
}

composition <- function(sd, groups, cohort) {
  do.call(rbind, lapply(names(groups), function(g) do.call(rbind, lapply(sd$donors, function(d) do.call(rbind, lapply(c("ctrl", "stim"), function(c) {
    k <- paste(d, c, sep = "|"); n <- sapply(groups[[g]], function(t) sd$cells[[t]][[k]])
    data.frame(cohort = cohort, lineage = g, donor = d, cond = c, subtype = groups[[g]], n_cells = n, fraction = n / sum(n))
  }))))))
}

markers <- function(sd, cohort) {
  if (is.null(sd$markers)) return(NULL)
  do.call(rbind, lapply(names(sd$counts), function(t) {
    k <- paste(sd$donors, "ctrl", sep = "|")
    v <- log2(cpm_raw(sd$counts[[t]][, k, drop = FALSE])[sd$markers, , drop = FALSE] + 1)
    data.frame(cohort = cohort, subtype = t, marker = names(sd$markers), mean_log2_cpm1 = rowMeans(v), min = apply(v, 1, min), max = apply(v, 1, max))
  }))
}

H <- hcd_sub()
stopifnot(all(sapply(H$counts, counts_valid)))
defs_h <- list(CD14_vs_NK = list(mono = "CD14_Mono", nk = c("NK_CD56hi", "NK_CD56low")),
               CD14_vs_NK_bright = list(mono = "CD14_Mono", nk = "NK_CD56hi"),
               CD14_vs_NK_dim = list(mono = "CD14_Mono", nk = "NK_CD56low"),
               CD16_vs_NK = list(mono = "CD16_Mono", nk = c("NK_CD56hi", "NK_CD56low")),
               Mono_vs_NK = list(mono = c("CD14_Mono", "CD16_Mono"), nk = c("NK_CD56hi", "NK_CD56low")))
ch <- contrast_set(H, defs_h, "HCD")
sh <- list(standardize(H, "CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "HCD", "CD14_vs_NK"),
           standardize(H, c("CD14_Mono", "CD16_Mono"), c("NK_CD56hi", "NK_CD56low"), "HCD", "Mono_vs_NK"))
comp_h <- composition(H, list(mono = c("CD14_Mono", "CD16_Mono"), nk = c("NK_CD56hi", "NK_CD56low")), "HCD")
mk_h <- markers(H, "HCD")
rm(H); invisible(gc())

R <- hirisa_sub()
stopifnot(all(sapply(R$counts, counts_valid)), all(R$panel %in% rownames(R$counts[[1]])))
defs_r <- list(CD14_vs_NK = list(mono = "CD14_Mono", nk = c("NK_CD56dim", "NK_CD56bright")),
               CD14_vs_NK_bright = list(mono = "CD14_Mono", nk = "NK_CD56bright"),
               CD14_vs_NK_dim = list(mono = "CD14_Mono", nk = "NK_CD56dim"),
               CD16_vs_NK = list(mono = "CD16_Mono", nk = c("NK_CD56dim", "NK_CD56bright")),
               Mono_vs_NK = list(mono = c("CD14_Mono", "CD16_Mono"), nk = c("NK_CD56dim", "NK_CD56bright")))
cr <- contrast_set(R, defs_r, "HIRISA")
sr <- list(standardize(R, "CD14_Mono", c("NK_CD56dim", "NK_CD56bright"), "HIRISA", "CD14_vs_NK"),
           standardize(R, c("CD14_Mono", "CD16_Mono"), c("NK_CD56dim", "NK_CD56bright"), "HIRISA", "Mono_vs_NK"))
comp_r <- composition(R, list(mono = c("CD14_Mono", "CD16_Mono"), nk = c("NK_CD56dim", "NK_CD56bright")), "HIRISA")

est <- rbind(ch$res, cr$res); dv <- rbind(ch$dv, cr$dv)
std <- do.call(rbind, lapply(c(sh, sr), `[[`, "est")); wts <- do.call(rbind, lapply(c(sh, sr), `[[`, "w"))
comp <- rbind(comp_h, comp_r)
out(est, "subtype_contrasts"); out(dv, "subtype_donor_contrasts"); out(std, "standardized"); out(wts, "weights"); out(comp, "composition")
if (!is.null(mk_h)) out(mk_h, "markers")
writeLines(utils::capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
utils::write.table(data.frame(item = c("run_id", "git_sha", "spec_md5", "finished_utc"),
                              value = c(RUN_ID, sha[1], unname(tools::md5sum(file.path(D, "specification.tsv"))), format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))),
                   file.path(OUT, "run_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(est, digits = 3); print(std, digits = 3); print(wts, digits = 3)
print(stats::aggregate(fraction ~ cohort + lineage + subtype + cond, comp, mean), digits = 3)
print(mk_h, digits = 3)
