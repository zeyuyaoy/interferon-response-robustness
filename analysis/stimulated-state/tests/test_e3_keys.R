ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); ok <<- ok + 1L; cat("ok -", msg, "\n") }
D <- "analysis/stimulated-state"; V3 <- Sys.getenv("E3_V3", "results/stimulated-state/measurement")
src <- function(f) readLines(file.path(D, f))

s13 <- src("measurement_validation.R")
cases <- regmatches(s13, regexpr("^e3_cases <- .*$", s13))
labs <- regmatches(cases, gregexpr('list\\("[BR]", [^)]*"[A-Za-z0-9_]+"\\)', cases))[[1]]
key_of <- function(x) paste(sub('^.*"([A-Za-z0-9_]+)"\\)$', "\\1", x), sub('^list\\("([BR])".*$', "\\1", x))
expected <- as.vector(outer(vapply(labs, key_of, ""), c("mono", "nk"), paste))
chk(length(labs) == 4 && !anyDuplicated(vapply(labs, key_of, "")), "every E3 case has a distinct programme x stimulus key")

asg <- grep("E3FITS\\[\\[.*\\]\\] <-", s13, value = TRUE)
chk(length(asg) == 1 && grepl("stopifnot\\(is.null\\(E3FITS\\[\\[k\\]\\]\\)\\)", asg) && any(grepl("k <- paste\\(lab, st, L\\)", s13)), "script 13 keys E3 fits by programme, stimulus and lineage and refuses to overwrite")
rx <- "FITS\\[\\[paste\\(|fit\\(paste\\("
srcs <- list(s13, src("measurement_simulation.R"), src("context_dependence.R"))
reads <- unlist(lapply(srcs, grep, pattern = rx, value = TRUE))
chk(length(reads) >= 5 && all(vapply(srcs, function(x) any(grepl("fit <- function\\(k\\) \\{ f <- (E3)?FITS\\[\\[k\\]\\]; stopifnot\\(!is.null\\(f\\)\\); f \\}", x)), TRUE)) &&
    !any(grepl("FITS\\[\\[paste\\(", unlist(srcs)) & !grepl("E3FITS\\[\\[k\\]\\] <-", unlist(srcs))), "scripts 13, 16 and 18 read fits only through a lookup that fails on a missing key")
bad <- reads[!grepl('paste\\("[A-Za-z0-9_]+ [BR]"|paste\\(cs\\$key|paste\\(lab, st, L\\)', reads)]
chk(length(bad) == 0, "every E3 fit lookup in scripts 13, 16 and 18 names the stimulus")

F <- readRDS(file.path(V3, "e3_fits.rds"))
chk(setequal(names(F), expected) && length(F) == length(expected), "stored E3 fits are exactly the expected programme x stimulus x lineage set")
for (L in c("mono", "nk")) chk(max(abs(F[[paste("panel_10 B", L)]]$S - F[[paste("panel_10 R", L)]]$S), na.rm = TRUE) > 1e-3,
                                paste("IFN-beta and R848 stimulated fits are distinct objects in", L))
g <- utils::read.csv(file.path(V3, "e3_gene_level.csv"))
hit <- vapply(split(g, ~ programme + stim + lineage, drop = TRUE), function(k) {
  f <- F[[paste(k$programme[1], k$stim[1], k$lineage[1])]]$S
  others <- setdiff(grep(paste0(" ", k$lineage[1], "$"), names(F), value = TRUE), paste(k$programme[1], k$stim[1], k$lineage[1]))
  own <- max(abs(f[k$gene, "sigma_b"] - k$sigma_b_S))
  own < 1e-10 && all(vapply(others, function(o) { h <- F[[o]]$S; !all(k$gene %in% rownames(h)) || max(abs(h[k$gene, "sigma_b"] - k$sigma_b_S)) > 1e-6 }, TRUE))
}, TRUE)
chk(all(hit), "each gene-level row matches its own stored fit and no other case's fit")

pp <- utils::read.csv(file.path(V3, "e3_posterior_predictive_halfdiff.csv"))
e2 <- utils::read.csv(file.path(V3, "e2_retention.csv"))
chk("case" %in% names(e2) && !anyDuplicated(e2[, c("case", "lineage", "stim", "gene")]), "E2 retention output carries the case key with no duplicated rows")
chk("case" %in% names(pp) && !anyDuplicated(pp[, c("case", "lineage", "cond", "gene")]) && setequal(unique(pp$case), expected),
    "posterior predictive output carries the full case key with no duplicated rows")
cat(ok, "checks passed\n")
