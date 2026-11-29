OUT <- "results/sbs2026/prediction"
P <- utils::read.csv(file.path(OUT, "predictions.csv"))
P <- P[P$variant == "absolute", ]
P$err_c <- P$err - stats::ave(P$err, P$validation, P$model, P$cohort)
D <- aggregate(cbind(e = abs(err), e_c = abs(err_c)) ~ validation + model + cohort + donor, P, mean)
S <- aggregate(cbind(MAE = e, MAE_bias_removed = e_c) ~ validation + model, D, mean)
C <- aggregate(cbind(MAE = e, MAE_bias_removed = e_c) ~ validation + model + cohort, D, mean)
S$cohort <- "pooled"; S$note <- "oracle: per-cohort mean error removed using held-out outcomes; descriptive only, not achievable prospectively"
C$note <- S$note[1]
R <- rbind(S[, names(C)], C); R <- R[order(R$validation, R$cohort, R$model), ]
utils::write.csv(R, file.path(OUT, "bias_removed_mae.csv"), row.names = FALSE)
print(R[, 1:5], digits = 3, row.names = FALSE)
