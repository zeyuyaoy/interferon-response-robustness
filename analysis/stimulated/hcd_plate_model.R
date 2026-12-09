source("analysis/hcd/utils_hcd.R")
OUT <- "results/stimulated/ceiling"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0("plate_", name, ".csv")), row.names = FALSE)
SEED <- 20261208L; NB <- 4000L
P <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
TYPES <- list(mono = "CD14_Mono", nk = c("NK_CD56hi", "NK_CD56low"))
man <- utils::read.delim("analysis/stimulated/hcd_plate_downloads.tsv")
stopifnot(nrow(man) == 264, all(file.exists(man$file)), all(unname(tools::md5sum(man$file)) == man$md5))
CYS <- sort(unique(sub("^pseudobulks/pbulk_(CD14_Mono|NK_CD56hi|NK_CD56low)_(.+)\\.h5ad$", "\\2", man$entry)))
CYS <- setdiff(CYS, "PBS")
IFN <- grep("^IFN", CYS, value = TRUE)
DON <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
score <- function(X) colMeans(edgeR::cpm(as.matrix(X), log = TRUE, prior.count = 2)[P, , drop = FALSE])
ROWS <- LETTERS[1:8]

scores <- list()
for (L in names(TYPES)) {
  for (cy in CYS) {
    pr <- lineage_profile(TYPES[[L]], cy, DON)
    w <- unique(unlist(lapply(TYPES[[L]], function(ct) unique(read_hcd(hcd_file(ct, cy))$obs$well))))
    stopifnot(length(w) == 1)
    scores[[length(scores) + 1]] <- data.frame(lineage = L, cytokine = cy, well = w, donor = DON, score = score(pr$X), n_cells = pr$n_cells)
  }
  ys <- lapply(TYPES[[L]], function(ct) read_hcd(hcd_well_file(ct)))
  o <- ys[[1]]$obs; key <- paste(o$donor, o$well)
  X <- Reduce(`+`, lapply(ys, function(y) y$X[, match(key, paste(y$obs$donor, y$obs$well))]))
  nc <- Reduce(`+`, lapply(ys, function(y) y$obs$n_cells[match(key, paste(y$obs$donor, y$obs$well))]))
  scores[[length(scores) + 1]] <- data.frame(lineage = L, cytokine = "PBS", well = o$well, donor = o$donor, score = score(X), n_cells = nc)
}
sc <- do.call(rbind, scores)
sc <- sc[sc$donor %in% DON, ]
pbs <- with(sc[sc$cytokine == "PBS", ], tapply(score, paste(lineage, donor), mean))
sc$y <- sc$score - pbs[paste(sc$lineage, sc$donor)]
sc$row <- substr(sc$well, 1, 1); sc$col <- as.integer(substring(sc$well, 2))
sc$ifn <- sc$cytokine %in% IFN
wr(sc, "scores")

plate <- function(v, wells) { M <- matrix(NA_real_, 8, 12, dimnames = list(ROWS, 1:12)); M[cbind(match(substr(wells, 1, 1), ROWS), as.integer(substring(wells, 2)))] <- v; M }
pos <- function(M) { f <- stats::medpolish(M, na.rm = TRUE, trace.iter = FALSE, maxiter = 50); outer(f$row, f$col, `+`) }
effects <- list(); gaps <- list(); dec <- list()
for (L in names(TYPES)) {
  s <- sc[sc$lineage == L, ]
  W <- sort(unique(s$well)); stopifnot(!anyDuplicated(unique(s[, c("cytokine", "well")])$well[unique(s[, c("cytokine", "well")])$cytokine != "PBS"]))
  A <- sapply(W, function(w) s$y[s$well == w][match(DON, s$donor[s$well == w])])
  ifn_w <- unique(s$well[s$ifn])
  mk <- function(v) { v[W %in% ifn_w] <- NA; plate(v, W) }
  Mobs <- mk(colMeans(A)); Pobs <- pos(Mobs)
  f <- stats::medpolish(Mobs, na.rm = TRUE, trace.iter = FALSE, maxiter = 50)
  effects[[L]] <- rbind(data.frame(lineage = L, axis = "row", level = ROWS, effect = f$row), data.frame(lineage = L, axis = "col", level = as.character(1:12), effect = f$col))
  nonifn <- which(!(W %in% ifn_w))
  pw <- function(PM, w) PM[substr(w, 1, 1), substring(w, 2)]
  stat <- function(PM) stats::sd(sapply(W[nonifn], function(w) pw(PM, w)))
  set.seed(SEED)
  perm <- replicate(NB, { v <- colMeans(A); v[nonifn] <- sample(v[nonifn]); stat(pos(mk(v))) })
  well_of <- function(cy) unique(s$well[s$cytokine == cy])
  set.seed(SEED)
  bt <- t(replicate(NB, { k <- sample.int(length(DON), length(DON), TRUE); PM <- pos(mk(colMeans(A[k, , drop = FALSE])))
    g <- sapply(c("IFN-omega", "IFN-alpha1"), function(cy) mean(A[k, well_of(cy)] - A[k, well_of("IFN-beta")]))
    d <- sapply(c("IFN-omega", "IFN-alpha1"), function(cy) pw(PM, well_of(cy)) - pw(PM, well_of("IFN-beta")))
    c(d, g - d) }))
  for (j in 1:2) {
    cy <- c("IFN-omega", "IFN-alpha1")[j]
    g <- mean(A[, well_of(cy)] - A[, well_of("IFN-beta")]); d <- pw(Pobs, well_of(cy)) - pw(Pobs, well_of("IFN-beta"))
    dci <- stats::quantile(bt[, j], c(.025, .975), names = FALSE); aci <- stats::quantile(bt[, j + 2], c(.025, .975), names = FALSE)
    excl <- function(ci) ci[1] > 0 || ci[2] < 0
    out <- if (excl(dci) && sign(mean(dci)) == sign(g) && !excl(aci)) "position_sufficient" else if (excl(aci) && sign(mean(aci)) == sign(g)) "position_insufficient" else "inconclusive"
    gaps[[length(gaps) + 1]] <- data.frame(lineage = L, ligand = cy, ligand_well = well_of(cy), beta_well = well_of("IFN-beta"), gap = g,
      delta_pos = d, delta_lo95 = dci[1], delta_hi95 = dci[2], adjusted_gap = g - d, adjusted_lo95 = aci[1], adjusted_hi95 = aci[2], decision = out)
  }
  dec[[L]] <- data.frame(lineage = L, n_wells = length(W), n_ifn_wells = length(ifn_w), pos_sd = stat(Pobs), perm_median = stats::median(perm), p_position = mean(perm >= stat(Pobs)))
}
wr(do.call(rbind, effects), "effects"); gaps <- do.call(rbind, gaps); wr(gaps, "gaps")
dec <- merge(do.call(rbind, dec), stats::reshape(gaps[, c("lineage", "ligand", "decision")], idvar = "lineage", timevar = "ligand", direction = "wide"), by = "lineage")
wr(dec, "decision")
print(gaps, digits = 3); print(dec, digits = 3); print(do.call(rbind, effects), digits = 2)
