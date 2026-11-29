for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/cytokine-dictionary/utils_hcd.R", "analysis/count-model/utils_count_model.R")) source(f)
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED <- as.integer(Sys.getenv("AUDIT_BOOT_SEED", "20261127")); NB <- as.integer(Sys.getenv("AUDIT_NBOOT", "300"))
core <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
DONORS <- sort(read_hcd(hcd_file("CD14_Mono", "PBS"))$obs$donor)
PB <- hcd_pb("CD14_Mono", c("NK_CD56hi", "NK_CD56low"), "IFN-beta", DONORS); PB$parts <- NULL
t0 <- Sys.time()
b <- boot_cm(PB, stats::setNames(core, core), "ctrl", "stim", NB)
utils::write.csv(data.frame(draw = seq_along(b), seed = SEED, Gamma = b, label = "exploratory_post_hoc"), file.path(OUT, "d_hcd_count_model_boot_draws_extra.csv"), row.names = FALSE)
message(sprintf("done %d draws, %d failed, %.1f min", NB, sum(is.na(b)), as.numeric(Sys.time() - t0, units = "mins")))
