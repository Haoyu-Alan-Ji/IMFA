# Rscript --vanilla known_z_clean.R <repo_root> <run_root> <output_dir>
# Conditional plug-in covariance diagnostic only. Uses the training truth; no MCMC.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L,dir.exists(args[3L]))
source(file.path(args[1L],"codex","simfun_design","simfun_candidate.R"))
ari <- function(a,b) {
  tab <- table(a,b); n <- length(a); pt <- sum(choose(rowSums(tab),2))
  pe <- sum(choose(colSums(tab),2)); expected <- pt*pe/choose(n,2)
  (sum(choose(tab,2))-expected)/((pt+pe)/2-expected)
}
classifier <- function(X,mu,Sigma) {
  scores <- vapply(1:3,function(g) {
    R <- chol(Sigma[[g]]); Y <- forwardsolve(t(R),t(sweep(X,2,mu[[g]],"-")))
    -sum(log(diag(R)))-colSums(Y^2)/2
  },numeric(nrow(X)))
  max.col(scores,ties.method="first")
}
out <- covs <- list()
test <- lapply(93101:93105,function(seed) candidate_sample("B",seed,50L))
for(seed in c(3101L,3102L)) {
  d <- readRDS(file.path(args[2L],"data",sprintf("B_p12_d%d.rds",seed)))
  samples <- lapply(1:3,function(g)d$X[d$z_true==g,,drop=FALSE])
  means <- lapply(samples,colMeans)
  sigmas <- lapply(samples,cov)
  for(g in 1:3) covs[[length(covs)+1L]] <- data.frame(data_seed=seed,truth=g,n=50,
       cov_relative_frobenius=norm(sigmas[[g]]-d$Sigma[[g]],"F")/norm(d$Sigma[[g]],"F"),
       sample_mean_error=sqrt(sum(means[[g]]^2)))
  for(t in test) {
    oracle <- classifier(t$X,lapply(1:3,function(g)d$mu[,g]),d$Sigma)
    zhat <- classifier(t$X,means,sigmas)
    out[[length(out)+1L]] <- data.frame(data_seed=seed,test_seed=t$data_seed,
        rule="training_true_z_sample_mu_cov_equal_weights",ARI=ari(t$z_true,zhat),
        accuracy=mean(t$z_true==zhat),oracle_ARI=ari(t$z_true,oracle))
  }
}
write.csv(do.call(rbind,out),file.path(args[3L],"known_z_test.csv"),row.names=FALSE)
write.csv(do.call(rbind,covs),file.path(args[3L],"known_z_covariance.csv"),row.names=FALSE)

