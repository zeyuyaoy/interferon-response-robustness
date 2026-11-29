ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); ok <<- ok + 1L; cat("ok -", msg, "\n") }
X6 <- "results/stimulated-state/extensions"

Vf <- function(d, R) sum(outer(d, d) * R) / length(d)^2
set.seed(1); A <- crossprod(matrix(rnorm(200), 20)); B <- crossprod(matrix(rnorm(200), 20)) / 9
dr <- function(S) { d <- sqrt(diag(S)); list(d = d, R = S / outer(d, d)) }
a <- dr(A); b <- dr(B)
chk(abs(Vf(a$d, a$R) - sum(A) / 100) < 1e-12, "V(D, R) equals the programme-score variance")
dD <- (log2(Vf(a$d, a$R) / Vf(b$d, a$R)) + log2(Vf(a$d, b$R) / Vf(b$d, b$R))) / 2
dR <- (log2(Vf(a$d, a$R) / Vf(a$d, b$R)) + log2(Vf(b$d, a$R) / Vf(b$d, b$R))) / 2
chk(abs(dD + dR - log2(sum(A) / sum(B))) < 1e-12, "Shapley parts sum exactly to the total log2 variance ratio")
w <- read.csv(file.path(X6, "ws1_decomposition.csv")); t <- w[w$mode == "total", ]
chk(max(abs(t$delta_D + t$delta_R - t$delta)) < 1e-10, "stored decomposition satisfies Delta = Delta_D + Delta_R")
chk(all(w$class[w$mode == "noise_corrected"] == "not identified (undefined > 20%)"), "noise-corrected decomposition is recorded as not identified, not repaired")

p <- c(.2, .5, .1); h <- c(2, 3, NA); l <- c(1, 1.2, 0.8); m <- p * ifelse(is.na(h), 0, h) + (1 - p) * l
chk(isTRUE(all.equal(m, c(.2 * 2 + .8, .5 * 3 + .6, .9 * .8))), "donor mean equals prevalence-weighted state means")
d2 <- read.csv(file.path(X6, "ws2_identifiability.csv"))
chk(all(d2$prevalence_identifiable == (d2$frac_cells_high >= 0.01 & d2$frac_donors_with_high >= 0.5)), "prevalence identifiability follows the spec v6 rule")

m0 <- c(.5, .3, .2); a0 <- 20; set.seed(2); g <- matrix(rgamma(3e5, shape = rep(m0 * a0, each = 1e5)), 1e5)
g <- g / rowSums(g); chk(max(abs(apply(g, 2, var) - m0 * (1 - m0) / (a0 + 1))) < 5e-4, "gamma-normalised Dirichlet draws have the targeted share variance")
r3 <- read.csv(file.path(X6, "ws3_attenuation.csv"))
chk(max(abs(r3$A_obs - (r3$C_fixed - r3$C_observed))) < 1e-12 && max(abs(r3$dependence_component - (r3$A_obs - r3$A_perm_paired))) < 1e-12,
    "attenuation components are differences of the stored C values")
cat(ok, "checks passed\n")
