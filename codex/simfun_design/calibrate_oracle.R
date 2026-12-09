# Rscript --vanilla calibrate_oracle.R <directory of simfun_candidate.R> <output directory>
args <- commandArgs(TRUE)
source(file.path(args[1L], "simfun_candidate.R"))
out <- args[2L]
dir.create(out, recursive=TRUE, showWarnings=FALSE)

oracle_scores <- function(X, truth) {
  vapply(seq_len(truth$G), function(g) {
    R <- chol(truth$Sigma[[g]])
    scaled <- forwardsolve(t(R), t(sweep(X, 2L, truth$mu[,g])))
    log(truth$weights[g]) - sum(log(diag(R))) - colSums(scaled^2)/2
  }, numeric(nrow(X)))
}
frob <- function(a) sqrt(sum(a^2))
ldet <- function(a) as.numeric(determinant(a, logarithm=TRUE)$modulus)
# Check the Anderson-Rubin row-deletion sufficient condition on active rows.
two_bases_after_deletion <- function(L) {
  all(vapply(seq_len(nrow(L)), function(i) {
    rows <- setdiff(seq_len(nrow(L)), i)
    any(combn(rows, 2L, FUN=function(first) {
      qr(L[first,,drop=FALSE])$rank == 2L &&
        qr(L[setdiff(rows,first),,drop=FALSE])$rank == 2L
    }))
  }, logical(1L)))
}

metrics <- pairs <- list()
for (family in c("A","B","C")) {
  truth <- candidate_truth(family)
  for(g in 1:3) {
    L <- truth$Lambda[[g]]
    active <- truth$support[[g]]
    stopifnot(two_bases_after_deletion(L[active,,drop=FALSE]),
              max(abs(crossprod(L) - 48 * diag(2))) < 1e-10)
  }
  for (ij in combn(1:3, 2L, simplify=FALSE)) {
    g <- ij[1L]; h <- ij[2L]; V <- truth$Sigma[[g]]; W <- truth$Sigma[[h]]
    tr_wv <- sum(diag(solve(W,V))); tr_vw <- sum(diag(solve(V,W)))
    pairs[[length(pairs)+1L]] <- data.frame(family, g, h,
      symmetric_KL_mean=(tr_wv+tr_vw-2*truth$p)/4,
      Bhattacharyya=ldet((V+W)/2)/2 - (ldet(V)+ldet(W))/4,
      mean_Mahalanobis=0, expected_sq_Mahalanobis_g_under_h=tr_wv,
      within_g_expected_sq_Mahalanobis=truth$p, covariance_Frobenius=frob(V-W))
  }
  for (seed in c(3101L,3102L,83101L)) {
    n <- if(seed == 83101L) 2000L else 100L
    clean <- candidate_sample(family,seed,n)
    augmented <- candidate_sample(family,seed,n,n_noise=6L)
    stopifnot(identical(clean$X,augmented$X[,seq_len(clean$p0),drop=FALSE]),
              identical(clean$z_true,augmented$z_true),
              identical(clean$Lambda,truth$Lambda))
    clean_s <- oracle_scores(clean$X,clean)
    full_s <- oracle_scores(augmented$X,augmented)
    delta <- full_s - clean_s
    err <- max(abs(delta - delta[,1L]))
    pred <- max.col(clean_s,ties.method="first")
    stopifnot(err < 1e-10, identical(pred,max.col(full_s,ties.method="first")))
    ari <- mclust::adjustedRandIndex(clean$z_true,pred)
    metrics[[length(metrics)+1L]] <- data.frame(family,data_seed=seed,p0=clean$p0,
      n_per_group=n,role=if(seed==83101L) "independent oracle check" else "calibration data",
      oracle_ARI_signal=ari,oracle_ARI_full_plus_six=mclust::adjustedRandIndex(clean$z_true,max.col(full_s)),
      accuracy=mean(clean$z_true==pred),max_abs_noise_logodds=err,
      X_sha256=digest::digest(clean$X,algo="sha256",serializeVersion=2L))
    if(n==100L) saveRDS(clean,file.path(out,sprintf("candidate_%s_%d.rds",family,seed)),version=2)
  }
}
write.csv(do.call(rbind, metrics),file.path(out,"oracle.csv"),row.names=FALSE)
write.csv(do.call(rbind, pairs),file.path(out,"pairwise.csv"),row.names=FALSE)
print(do.call(rbind,metrics)[,c("family","data_seed","oracle_ARI_signal","max_abs_noise_logodds")],row.names=FALSE)
