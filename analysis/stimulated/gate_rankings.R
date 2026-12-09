suppressPackageStartupMessages(library(rhdf5))
for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/shared/utils_annotation.R",
            "analysis/hirisa/utils_hirisa.R", "analysis/synthesis/utils_count_model.R")) source(f)
OUT <- "results/stimulated/ceiling"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0("gate_", name, ".csv")), row.names = FALSE)
SEED <- 20261208L; NB_THETA <- 2000L; NB_GAMMA <- as.integer(Sys.getenv("CM_NBOOT", "200"))
CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
cand <- utils::read.delim("analysis/inputs/annotation/candidate_rows.tsv"); cand <- cand[cand$set == "core", ]
MARGIN <- c(augur = 0.05, scdist = 0.32, theta = 0.25)

load_kang_cells <- function() {
  sce <- load_kang("cache/Kang18_8vs8.Rda")
  cd <- as.data.frame(SummarizedExperiment::colData(sce)); cnt <- SingleCellExperiment::counts(sce)
  lin <- c("CD14+ Monocytes" = MONO, "NK cells" = NK)[as.character(cd$cell)]
  donors <- strsplit(utils::read.csv("results/primary/analysis_set.csv")$donors, ";")[[1]]
  k <- as.character(cd$multiplets) %in% "singlet" & as.character(cd$ind) %in% donors & as.character(cd$stim) %in% c("ctrl", "stim") &
    !is.na(lin) & Matrix::colSums(cnt) > 0 & Matrix::colSums(cnt > 0) >= 200
  X <- methods::as(cnt[, k], "CsparseMatrix")
  list(X = X, meta = data.frame(donor = as.character(cd$ind[k]), lineage = unname(lin[k]), cond = as.character(cd$stim[k])),
       panel = stats::setNames(map_genes(CORE, rownames(X), rownames(X))$row, CORE), ctrl = "ctrl", stim = "stim")
}

load_hirisa_cells <- function() {
  hs <- merge(utils::read.delim("analysis/hirisa/samples.tsv"), utils::read.delim("analysis/hirisa/downloads.tsv")[, c("gsm", "file", "md5")], by = "gsm")
  stopifnot(nrow(hs) == 20, all(unname(tools::md5sum(hs$file)) == hs$md5))
  Xs <- list(); ms <- list(); G <- NULL
  for (i in seq_len(nrow(hs))) {
    x <- read_hirisa_h5(hs$file[i]); if (is.null(G)) G <- x$features$id
    stopifnot(identical(x$features$id, G))
    k <- (if (hs$lineage[i] == MONO) x$meta$celltype.l2 == "CD14 Mono" else x$meta$celltype.l1 == "NK") & x$meta$n_genes >= 200
    Xs[[i]] <- x$counts[, k, drop = FALSE]; colnames(Xs[[i]]) <- paste0(hs$gsm[i], "_", colnames(Xs[[i]]))
    ms[[i]] <- data.frame(donor = hs$donor[i], lineage = hs$lineage[i], cond = hs$cond[i])[rep(1, sum(k)), ]
    rm(x); invisible(gc())
  }
  X <- do.call(cbind, Xs); rownames(X) <- G
  list(X = X, meta = do.call(rbind, ms), panel = stats::setNames(cand$ENSEMBL[match(CORE, cand$symbol)], CORE), ctrl = "ctrl", stim = "stim")
}

load_gse181897_cells <- function(nmax = 100L) {
  F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"
  PB <- readRDS("cache/stimulated_state/gse181897_pseudobulk.rds"); m <- PB$meta
  via <- with(m[m$cond == "ctrl", ], tapply(viability, donor, function(x) x[1]))
  ok <- tapply(m$n_cells >= 10, list(m$donor, paste(m$lineage, m$cond)), all)
  need <- as.vector(outer(c(MONO, NK), c("ctrl", "IFN-beta"), paste))
  donors <- rownames(ok)[apply(ok[, need, drop = FALSE], 1, function(x) all(!is.na(x) & x))]
  donors <- sort(donors[!is.na(via[donors]) & via[donors] >= 50])
  ls <- h5ls(F); cats <- ls$name[ls$group == "/obs/__categories"]
  rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
  o <- data.frame(lapply(stats::setNames(nm = c("cond", "ct2", "exp_id")), rd))
  o$lineage <- c(cM = MONO, NK = NK)[o$ct2]; o$cond2 <- c(C = "ctrl", B = "IFN-beta")[o$cond]
  sel <- which(!is.na(o$lineage) & !is.na(o$cond2) & as.character(o$exp_id) %in% donors)
  key <- paste(o$exp_id[sel], o$lineage[sel], o$cond2[sel])
  set.seed(SEED)
  sel <- sort(unlist(lapply(split(sel, key), function(s) if (length(s) > nmax) sample(s, nmax) else s), use.names = FALSE))
  genes <- as.character(h5read(F, "var/_index")); ip <- as.numeric(h5read(F, "X/indptr"))
  ii <- list(); xx <- list()
  for (k in seq_along(sel)) {
    a <- ip[sel[k]] + 1; b <- ip[sel[k] + 1]
    if (b < a) { ii[[k]] <- integer(0); xx[[k]] <- numeric(0); next }
    ii[[k]] <- as.integer(h5read(F, "X/indices", index = list(a:b))) + 1L
    xx[[k]] <- as.numeric(h5read(F, "X/data", index = list(a:b)))
  }
  h5closeAll()
  X <- Matrix::sparseMatrix(i = unlist(ii), j = rep(seq_along(sel), lengths(ii)), x = unlist(xx), dims = c(length(genes), length(sel)),
                            dimnames = list(genes, paste0("c", sel)))
  k <- Matrix::colSums(X > 0) >= 200
  list(X = X[, k], meta = data.frame(donor = as.character(o$exp_id[sel]), lineage = o$lineage[sel], cond = o$cond2[sel])[k, ],
       panel = stats::setNames(map_genes(CORE, genes, genes)$row, CORE), ctrl = "ctrl", stim = "IFN-beta")
}

thin <- function(d, seed = SEED) {
  tot <- Matrix::colSums(d$X)
  T <- min(tapply(tot, d$meta$lineage, function(x) stats::quantile(x, 0.25, names = FALSE)))
  k <- tot >= T; X <- d$X[, k]; p <- T / tot[k]
  set.seed(seed)
  X@x <- as.numeric(stats::rbinom(length(X@x), X@x, rep(p, diff(X@p))))
  X <- Matrix::drop0(X)
  c(list(X = X, meta = d$meta[k, ], target = T), d[c("panel", "ctrl", "stim")])
}

lognorm <- function(X, scale) { X <- X %*% Matrix::Diagonal(x = scale / Matrix::colSums(X)); X@x <- log1p(X@x); X }
cap <- function(d, n = 200L) {
  set.seed(SEED)
  j <- sort(unlist(lapply(split(seq_len(ncol(d$X)), paste(d$meta$donor, d$meta$lineage, d$meta$cond)), function(s) if (length(s) > n) sample(s, n) else s), use.names = FALSE))
  X <- d$X[, j]; X <- X[Matrix::rowMeans(X > 0) >= 0.01, ]
  list(X = X, meta = d$meta[j, ])
}

augur <- function(d, scale) {
  d <- cap(d); set.seed(SEED)
  r <- Augur::calculate_auc(as.matrix(lognorm(d$X, scale)), meta = data.frame(cell_type = d$meta$lineage, label = d$meta$cond),
                            n_threads = CORES, show_progress = FALSE)
  a <- stats::setNames(r$AUC$auc, r$AUC$cell_type)
  c(mono = a[[MONO]], nk = a[[NK]])
}

scdist <- function(d, scale) {
  d <- cap(d); set.seed(SEED)
  r <- scDist::scDist(as.matrix(lognorm(d$X, scale)), meta.data = data.frame(response = d$meta$cond, patient = d$meta$donor, clusters = d$meta$lineage),
                      fixed.effects = "response", random.effects = "patient", clusters = "clusters")
  c(mono = r$results[MONO, "Dist."], nk = r$results[NK, "Dist."])
}

cm_design <- function(m, stim) {
  block <- factor(paste(m$donor, m$lineage, sep = ":")); s <- as.numeric(m$cond == stim)
  cbind(stats::model.matrix(~ 0 + block), stim = s, stim_mono = s * (m$lineage == MONO))
}

gamma_boot <- function(pb, panel, ctrl, stim, B) {
  k <- pb$meta$cond %in% c(ctrl, stim); cnt <- pb$counts[, k]; m <- pb$meta[k, ]
  grp <- factor(paste(m$lineage, m$cond)); y <- edgeR::DGEList(cnt, group = grp)
  y <- y[edgeR::filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
  stopifnot(all(panel %in% rownames(y)))
  y <- edgeR::estimateDisp(edgeR::normLibSizes(y), cm_design(m, stim), robust = TRUE)
  disp <- y$trended.dispersion[match(panel, rownames(y))]
  gam <- function(idx, donor) {
    mm <- m[idx, ]; mm$donor <- donor; yy <- edgeR::normLibSizes(edgeR::DGEList(y$counts[, idx]))
    f <- edgeR::glmFit(yy$counts[panel, ], cm_design(mm, stim), dispersion = disp, lib.size = yy$samples$lib.size * yy$samples$norm.factors)
    mean(f$coefficients[, "stim_mono"]) / log(2)
  }
  point <- gam(seq_len(ncol(cnt)), m$donor)
  donors <- sort(unique(m$donor)); set.seed(SEED)
  bt <- vapply(seq_len(B), function(b) {
    s <- sample(donors, length(donors), TRUE)
    idx <- unlist(lapply(s, function(x) which(m$donor == x)))
    tryCatch(gam(idx, paste0(m$donor[idx], "_b", rep(seq_along(s), vapply(s, function(x) sum(m$donor == x), 1L)))), error = function(e) NA_real_)
  }, numeric(1))
  list(point = point, boot = bt)
}

pb_of <- function(d) {
  pb <- pseudobulk(d$X, d$meta)
  pb$counts <- pb$counts[Matrix::rowSums(pb$counts) > 0 | rownames(pb$counts) %in% d$panel, ]
  pb
}

theta_ds <- function(pb, d, offset) {
  k <- pb$meta$cond %in% c(d$ctrl, d$stim)
  sub <- list(counts = pb$counts[, k], meta = pb$meta[k, ])
  nm <- logcpm_by_lineage(sub, 2)
  Y <- if (is.na(offset)) nm$Y else logcpm_fixed(sub$counts, stats::setNames(nm$norm$eff_lib_size, nm$norm$profile)[colnames(sub$counts)], offset)
  th <- colMeans(gene_contrasts_cond(Y, sub$meta, unname(d$panel), d$ctrl, d$stim))
  donors <- sort(unique(sub$meta$donor))
  ds <- sapply(donors, function(x) { p <- function(L) sub$meta$profile[sub$meta$donor == x & sub$meta$lineage == L & sub$meta$cond == d$stim]; mean(Y[d$panel, p(MONO)]) - mean(Y[d$panel, p(NK)]) })
  set.seed(SEED); bt <- replicate(NB_THETA, mean(sample(th, length(th), TRUE)))
  list(theta = mean(th), lo = qtl(bt, 0.025), hi = qtl(bt, 0.975), D_S = mean(ds), D_S_pos = sum(ds > 0), n = length(th))
}

run_variant <- function(ds, v, d) {
  pb <- pb_of(d)
  scale <- if (v == "V1_offset") 1e6 else 1e4
  A <- augur(d, scale); S <- scdist(d, scale)
  th <- theta_ds(pb, d, if (v == "V1_offset") 1 else NA)
  gm <- if (v == "V1_offset") NULL else {
    g <- fit_cm(pb, d$panel, d$ctrl, d$stim)$Gamma; gb <- gamma_boot(pb, unname(d$panel), d$ctrl, d$stim, NB_GAMMA)
    stopifnot(abs(gb$point - g) < 0.01); b <- gb$boot[is.finite(gb$boot)]
    c(g, qtl(b, 0.025), qtl(b, 0.975))
  }
  rows <- list(
    data.frame(tool = "augur", estimate = A[["mono"]] - A[["nk"]], lower = NA, upper = NA, mono = A[["mono"]], nk = A[["nk"]]),
    data.frame(tool = "scdist", estimate = log2(S[["mono"]] / S[["nk"]]), lower = NA, upper = NA, mono = S[["mono"]], nk = S[["nk"]]),
    data.frame(tool = "theta", estimate = th$theta, lower = th$lo, upper = th$hi, mono = NA, nk = NA))
  if (!is.null(gm)) rows[[4]] <- data.frame(tool = "gamma", estimate = gm[1], lower = gm[2], upper = gm[3], mono = NA, nk = NA)
  out <- do.call(rbind, rows)
  cbind(data.frame(dataset = ds, variant = v, n_cells = ncol(d$X), n_mono = sum(d$meta$lineage == MONO), n_nk = sum(d$meta$lineage == NK),
                   n_donors = length(unique(d$meta$donor)), thin_target = if (is.null(d$target)) NA else d$target, D_S = th$D_S, D_S_pos = th$D_S_pos), out)
}

decisive <- function(tool, est, lo, hi) {
  s <- sign(est)
  ok <- switch(tool, augur = abs(est) >= MARGIN[["augur"]], scdist = abs(est) >= MARGIN[["scdist"]],
               theta = abs(est) >= MARGIN[["theta"]] && (lo > 0 || hi < 0), gamma = lo > 0 || hi < 0)
  if (isTRUE(ok)) s else 0
}

loaders <- list(GSE96583 = load_kang_cells, HIRISA = load_hirisa_cells, GSE181897 = load_gse181897_cells)
est <- list()
CK <- "cache/stimulated_state/gate"; dir.create(CK, recursive = TRUE, showWarnings = FALSE)
for (ds in names(loaders)) {
  ck <- file.path(CK, paste0(ds, ".rds"))
  if (!file.exists(ck)) {
    d <- loaders[[ds]](); stopifnot(!anyNA(d$panel), all(d$panel %in% rownames(d$X)))
    e <- lapply(c("V0_default", "V1_offset"), function(v) run_variant(ds, v, d))
    e[[3]] <- run_variant(ds, "V2_depth", thin(d))
    saveRDS(do.call(rbind, e), ck); rm(d); invisible(gc())
  }
  est[[length(est) + 1]] <- readRDS(ck); message(ds, " done")
}
est <- do.call(rbind, est)
est$decisive <- mapply(decisive, est$tool, est$estimate, est$lower, est$upper)
wr(est, "estimates")

fl <- do.call(rbind, lapply(split(est, list(est$dataset, est$tool), drop = TRUE), function(e) {
  v0 <- e$decisive[e$variant == "V0_default"]
  do.call(rbind, lapply(setdiff(e$variant, "V0_default"), function(v) {
    vv <- e$decisive[e$variant == v]
    data.frame(dataset = e$dataset[1], tool = e$tool[1], variant = v, v0_sign = v0, variant_sign = vv,
               outcome = if (v0 != 0 && vv == -v0) "flip" else if (v0 != 0 && vv == 0) "loss" else if (v0 == 0 && vv != 0) "gain" else "stable")
  }))
}))
wr(fl, "flips")

flip_ds <- sort(unique(fl$dataset[fl$outcome == "flip" & fl$tool %in% c("augur", "scdist", "theta")]))
g <- est[est$tool == "gamma", ]
gamma_ok <- vapply(flip_ds, function(x) { a <- g$decisive[g$dataset == x & g$variant == "V0_default"]; b <- g[g$dataset == x & g$variant == "V2_depth", ]
  a != 0 && sign(b$estimate) == a }, logical(1))
proceed <- length(flip_ds) >= 2 && all(gamma_ok)
g0 <- g[g$variant == "V0_default", ]
wr(data.frame(datasets_with_flip = length(flip_ds), flip_datasets = paste(flip_ds, collapse = ";"),
              gamma_stable_in_flip_datasets = if (length(flip_ds)) all(gamma_ok) else NA,
              decision = if (proceed) "proceed_methods_note" else "stop",
              gamma_DS_sign_agree_all = all(sign(g0$estimate) == sign(g0$D_S))), "decision")
print(est[, c("dataset", "variant", "tool", "estimate", "lower", "upper", "decisive", "D_S")], digits = 3)
print(utils::read.csv(file.path(OUT, "decision.csv")))
unlink(CK, recursive = TRUE)
