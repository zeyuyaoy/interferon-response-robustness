ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); ok <<- ok + 1L; cat("ok -", msg, "\n") }
g <- read.csv("results/stimulated-state/gse181897-audit/gene_level_convergence_model.csv")
chk(!"ifn_gene_se" %in% names(g), "gene-independent SE is not published under the unqualified name")
chk(all(c("ifn_gene_se_donor_boot", "ifn_gene_lo_donor_boot", "ifn_gene_hi_donor_boot", "ifn_gene_se_genes_independent", "n_donors") %in% names(g)), "gene-level model carries donor-bootstrap columns")
h <- g[is.finite(g$ifn_gene_effect), ]
chk(all(h$ifn_gene_se_donor_boot > 0 & h$ifn_gene_lo_donor_boot < h$ifn_gene_hi_donor_boot), "donor-bootstrap SE positive and interval ordered")
chk(all(g$n_donors >= 25), "every fit uses at least 25 donors")
src <- readLines("analysis/presentation/fig_publication.R")
chk(!any(grepl("cross_cytokine_levels", src)), "R848 score panels no longer read per-stimulus normalised levels")
chk(any(grepl('norm_set\\(common, c\\("C", "B", "R"\\)\\)', src)) && any(grepl("stopifnot", src)), "R848 score panels use joint C+B+R normalisation and assert L")
cat(ok, "checks passed\n")
