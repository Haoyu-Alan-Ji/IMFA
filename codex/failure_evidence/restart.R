# One named intervention in the historical nested experiment.
# Rscript restart.R REPO OUTPUT_DIR P mclust|truth
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
root <- normalizePath(args[1])
out <- normalizePath(args[2])
p <- as.integer(args[3])
start <- match.arg(args[4], c("mclust", "truth"))
library(mclust)
source(file.path(root, "R", "simfun.R"))
source(file.path(root, "R", "rs_imifa_mcmc.R"))
source(file.path(root, "R", "rs_imifa.R"))
master <- simfun_study(n = 50, p = 240, q = c(2,3,4), active = 5,
                       loadings = c(2,4,6), psi = 1, seed = 200)
X <- master$X[, seq_len(p), drop = FALSE]
fit <- group_sparse_mifa(X, G = 3L, K = 8L, n_iter = 300L, burn = 100L,
  thin = 4L, init_method = "mclust", init_projection = TRUE, spectral_init = "pooled",
  z_init = if (start == "truth") master$z_true else NULL,
  a_psi = 20, bpsi_shape = 38, bpsi_rate = 2, seed = 700L,
  verbose = FALSE, mcmc_backend = rs_imifa_mcmc_current)
initial <- fit$data_info$initial_partition
stopifnot(length(initial) == nrow(X), length(fit$z_hat) == nrow(X))
summ <- data.frame(p, start, initial_ARI = adjustedRandIndex(initial, master$z_true),
  ARI = adjustedRandIndex(fit$z_hat, master$z_true), occupied = length(unique(fit$z_hat)),
  sizes = paste(table(fit$z_hat), collapse = "/"),
  initial_sizes = paste(table(initial), collapse = "/"),
  first_half_ARI = mean(apply(head(fit$z_store,25),1,adjustedRandIndex,master$z_true)),
  second_half_ARI = mean(apply(tail(fit$z_store,25),1,adjustedRandIndex,master$z_true)))
write.csv(summ, file.path(out,sprintf("restart_%s_%d.csv",start,p)),row.names=FALSE)
write.csv(data.frame(i=seq_len(nrow(X)),truth=master$z_true,start=initial,final=fit$z_hat),
          file.path(out,sprintf("labels_%s_%d.csv",start,p)),row.names=FALSE)
print(summ)
