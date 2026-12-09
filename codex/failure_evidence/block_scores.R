# Run after paired.R (prepare, rs). Arguments: repo, RDS directory, output CSV.
# Final-draw and modal-mean plug-in diagnostics for all three candidate components.
args <- commandArgs(TRUE)
source(file.path(args[1], "R", "simfun.R"))
master <- simfun_study(n=50, p=240, q=c(2,3,4), active=5,
                       loadings=c(2,4,6), psi=1, seed=200)
# Same independent test set as archived diagnostic_counterfactuals.R::diag_test_data.
set.seed(700200)
n_test <- 200L
test <- do.call(rbind, lapply(seq_len(master$G), function(g) {
  L <- master$Lambda[[g]]
  eta <- matrix(rnorm(n_test*ncol(L)), n_test)
  eta %*% t(L) + matrix(rnorm(n_test*nrow(L)), n_test)
}))
test_z <- rep(seq_len(master$G), each=n_test)
log_density <- function(X, mu, Sigma) {
  R <- chol(Sigma)
  U <- forwardsolve(t(R), t(sweep(X, 2, mu)))
  -ncol(X)*log(2*pi)/2 - sum(log(diag(R))) - colSums(U^2)/2
}
S <- seq_len(5L)
oracle_test <- vapply(master$Sigma, function(sig)
  log_density(test[, S], rep(0,5), sig[S,S]), numeric(nrow(test)))
stopifnot(abs(mclust::adjustedRandIndex(test_z, max.col(oracle_test)) - .773054) < .000001)
rows <- list()
for (p in c(20,60,150,240)) {
  d <- readRDS(file.path(args[2],sprintf("data_p%d.rds",p)))
  fit <- readRDS(file.path(args[2],sprintf("rs_p%d.rds",p)))
  a <- fit$details
  stopifnot(identical(d$X,master$X[,seq_len(p),drop=FALSE]),length(a$mix)==3L)
  for (representation in c("last_draw", "modal_mean")) {
    if (representation == "last_draw") {
      mu <- a$mu
      weight <- a$mix
      covariance <- lapply(1:3, function(g) tcrossprod(a$Lambda[[g]]) + diag(a$psi[,g]))
    } else {
      stopifnot(identical(as.integer(a$reported_clusters),1:3),ncol(a$mu_mean)==3L)
      mu <- a$mu_mean
      weight <- colMeans(a$mix_store[fit$G_trace == 3,,drop=FALSE])
      covariance <- a$Sigma
    }
    for (split in c("train","test")) {
      obs <- if (split=="train") d$X else test[,seq_len(p)]
      z <- if (split=="train") d$truth else test_z
      full <- signal <- matrix(NA_real_, nrow(obs), 3)
      for (g in 1:3) {
        Sigma <- covariance[[g]]
        full[,g] <- log(weight[g]) + log_density(obs,mu[,g],Sigma)
        signal[,g] <- log(weight[g]) + log_density(obs[,S],mu[S,g],Sigma[S,S])
      }
      # log p(noise | signal, g) by the Gaussian density chain rule, even with cross covariance.
      cond <- full - signal
      pair_sd <- combn(3, 2, function(gh) sd(cond[,gh[1]] - cond[,gh[2]]))
      z_full <- max.col(full, ties.method="first")
      z_signal <- max.col(signal, ties.method="first")
      rows[[length(rows)+1L]] <- data.frame(p, representation, split, full_ARI=mclust::adjustedRandIndex(z,z_full),
        signal_ARI=mclust::adjustedRandIndex(z,z_signal),
        signal_equal_weights_ARI=mclust::adjustedRandIndex(z,max.col(sweep(signal,2,log(weight)),ties.method="first")),
        full_equal_weights_ARI=mclust::adjustedRandIndex(z,max.col(sweep(full,2,log(weight)),ties.method="first")),
        changed=mean(z_full!=z_signal),
        pair_sd_min=min(pair_sd), pair_sd_max=max(pair_sd),
        full_sizes=paste(tabulate(z_full,3),collapse="/"), signal_sizes=paste(tabulate(z_signal,3),collapse="/"))
    }
  }
}
out <- do.call(rbind,rows)
write.csv(out,args[3],row.names=FALSE)
print(out,digits=4)
