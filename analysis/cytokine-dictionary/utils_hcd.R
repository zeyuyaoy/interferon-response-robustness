HCD_DIR <- "cache/hcd"

read_hcd <- function(file) {
  have <- rhdf5::h5ls(file, recursive = 2)
  obs_cat <- function(g) {
    if (!g %in% have$name[have$group == "/obs"]) return(NA_character_)
    a <- rhdf5::h5read(file, paste0("/obs/", g))
    if (is.list(a)) as.character(a$categories[a$codes + 1]) else as.vector(a)
  }
  sh <- rhdf5::h5readAttributes(file, "/X")$shape
  genes <- as.character(rhdf5::h5read(file, "/var/_index"))
  X <- Matrix::sparseMatrix(j = rep(seq_len(sh[1]), diff(as.vector(rhdf5::h5read(file, "/X/indptr")))),
                            i = as.vector(rhdf5::h5read(file, "/X/indices")) + 1L,
                            x = as.vector(rhdf5::h5read(file, "/X/data")),
                            dims = c(sh[2], sh[1]), dimnames = list(genes, as.character(rhdf5::h5read(file, "/obs/_index"))))
  obs <- data.frame(id = colnames(X), donor = obs_cat("donor"), well = obs_cat("bc1_well"), cell_type = obs_cat("cell_type"),
                    cytokine = obs_cat("cytokine"), n_cells = as.integer(obs_cat("psbulk_n_cells")),
                    psbulk_counts = as.numeric(obs_cat("psbulk_counts")), stringsAsFactors = FALSE)
  rhdf5::h5closeAll()
  list(X = X, obs = obs)
}

hcd_file <- function(cell_type, cytokine) file.path(HCD_DIR, sprintf("pbulk_%s_%s.h5ad", cell_type, cytokine))
hcd_well_file <- function(cell_type) file.path(HCD_DIR, sprintf("PBS_by_well__pbulk_%s_PBS_sum.h5ad", cell_type))

by_donor <- function(x, donors) {
  stopifnot(!anyDuplicated(x$obs$donor), all(donors %in% x$obs$donor))
  i <- match(donors, x$obs$donor)
  list(X = x$X[, i, drop = FALSE], n_cells = x$obs$n_cells[i], well = x$obs$well[i])
}

lineage_profile <- function(cell_types, cytokine, donors, well = NULL) {
  parts <- lapply(cell_types, function(ct) {
    x <- if (is.null(well)) read_hcd(hcd_file(ct, cytokine)) else {
      y <- read_hcd(hcd_well_file(ct)); k <- y$obs$well == well
      list(X = y$X[, k, drop = FALSE], obs = y$obs[k, ])
    }
    by_donor(x, donors)
  })
  g <- rownames(parts[[1]]$X)
  stopifnot(all(vapply(parts, function(p) identical(rownames(p$X), g), logical(1))))
  list(X = Reduce(`+`, lapply(parts, `[[`, "X")), n_cells = Reduce(`+`, lapply(parts, `[[`, "n_cells")),
       sub_cells = sapply(parts, `[[`, "n_cells"), sub_umis = sapply(parts, function(p) Matrix::colSums(p$X)),
       sub_cpm = lapply(parts, function(p) t(t(as.matrix(p$X)) / Matrix::colSums(p$X)) * 1e6))
}

hcd_pb <- function(mono_types, nk_types, stim, donors, ctrl_well = NULL) {
  pr <- list(
    list(lineage = MONO, cond = "ctrl", p = lineage_profile(mono_types, "PBS", donors, ctrl_well)),
    list(lineage = MONO, cond = "stim", p = lineage_profile(mono_types, stim, donors)),
    list(lineage = NK, cond = "ctrl", p = lineage_profile(nk_types, "PBS", donors, ctrl_well)),
    list(lineage = NK, cond = "stim", p = lineage_profile(nk_types, stim, donors)))
  cnt <- do.call(cbind, lapply(pr, function(z) z$p$X))
  meta <- do.call(rbind, lapply(pr, function(z) data.frame(donor = donors, lineage = z$lineage, cond = z$cond, n_cells = z$p$n_cells)))
  meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
  colnames(cnt) <- meta$profile
  o <- order(meta$profile)
  list(counts = as.matrix(cnt[, o]), meta = meta[o, c("profile", "donor", "lineage", "cond", "n_cells")], parts = pr)
}
