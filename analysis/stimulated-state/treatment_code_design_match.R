fig <- read.csv("analysis/inputs/gse181897_dissertation_fig3_3b.csv", stringsAsFactors = FALSE)
d <- read.csv("results/stimulated-state/gse181897-audit/design_donor_condition_pool.csv", colClasses = "character")
d <- d[d$cond != "0", ]; d$batch <- as.integer(d$batch)
stopifnot(nrow(fig) == 384, length(unique(d$exp_id)) == 64)
nm <- sort(unique(fig$treatment)); codes <- c("A", "B", "C", "G", "P", "R")
perms <- function(v) if (length(v) == 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
sig <- function(b, t) { o <- order(b); paste(b[o], t[o], sep = ":", collapse = "|") }
score <- function(rowmap) {
  fs <- tapply(seq_len(nrow(fig)), fig$column, function(i) sig(rowmap[fig$pool_row[i] + 1], fig$treatment[i]))
  do.call(rbind, lapply(perms(nm), function(p) {
    m <- setNames(p, codes)
    ds <- tapply(seq_len(nrow(d)), d$exp_id, function(i) sig(d$batch[i], m[d$cond[i]]))
    data.frame(mapping = paste(codes, p, sep = "=", collapse = ","), donors_exact = sum(ds %in% fs))
  }))
}
res <- rbind(cbind(pool_order = "figure rows = pools 0-11", score(0:11)), cbind(pool_order = "figure rows reversed", score(11:0)))
res <- res[order(-res$donors_exact), ]
best <- res[1, ]
pl <- paste(codes, c("TNFa", "IFNb", "Unstim", "IFNg", "PMA/I", "R848"), sep = "=", collapse = ",")
stopifnot(best$mapping == pl, best$donors_exact == 63, sum(res$donors_exact >= 10) == 1)
out <- data.frame(pool_order = res$pool_order, mapping = res$mapping, donors_exact = res$donors_exact,
                  permutations_tested = nrow(res), second_best = sort(res$donors_exact, decreasing = TRUE)[2])
utils::write.csv(head(out, 10), "results/stimulated-state/gse181897-audit/treatment_code_design_match.csv", row.names = FALSE)
cat("best:", best$mapping, best$donors_exact, "/64; second best:", out$second_best[1], "\n")
