# Rscript --vanilla compare_models.R <generator dir> <native dir> <rs dir> <output dir>
args <- commandArgs(TRUE)
source(file.path(args[1], "simfun_candidate.R"))
native <- readRDS(file.path(args[2], "native_parameters.rds"))
score <- function(X, mu, Sigma, reference) {
  # Use fitted representative partition frequencies for both methods, without true labels.
  weights <- as.numeric(table(reference)) / length(reference)
  G <- length(Sigma)
  stopifnot(ncol(mu) == G, length(weights) == G)
  logp <- vapply(seq_len(G), function(g) {
    R <- chol(Sigma[[g]])
    a <- forwardsolve(t(R),t(sweep(X,2,mu[,g])))
    log(weights[g]) - sum(log(diag(R))) - colSums(a^2)/2
  }, numeric(nrow(X)))
  max.col(logp, ties.method="first")
}
ari <- mclust::adjustedRandIndex
cases <- list()
for (key in names(native)) {
  fit <- native[[key]]
  file <- file.path(args[3],sprintf("rs_%s_fit.rds",key))
  if(!file.exists(file)) stop("Missing paired RS fit: ",key)
  rs <- readRDS(file)
  family <- substr(key,1L,1L)
  obs_seed <- as.integer(sub(".*_d([0-9]+)_s.*","\\1",key))
  chain_seed <- as.integer(sub(".*_s","",key))
  dat <- candidate_sample(family,obs_seed)
  test <- candidate_sample(family,93101L,n_per_group=1000L)
  hash <- digest::digest(dat$X,algo="sha256",serializeVersion=2L)
  stopifnot(identical(hash,fit$x_sha256),identical(hash,rs$info$data_sha256),
            identical(dat$Sigma,test$Sigma))
  native_pred <- score(test$X,fit$mu,fit$Sigma, fit$reference)
  rs_pred <- score(test$X,rs$mu,rs$Sigma,rs$z)
  oracle_pred <- score(test$X,test$mu,test$Sigma,rep(seq_len(test$G),each=1L))
  cases[[key]] <- data.frame(family,data_seed=obs_seed,fit_seed=chain_seed,
      train_native=ari(dat$z_true,fit$reference), train_RS=ari(dat$z_true,rs$z),
      truth_free_agreement_train=ari(fit$reference,rs$z),
      test_seed=test$data_seed,n_test=nrow(test$X), oracle_test=ari(test$z_true,oracle_pred),
      test_native=ari(test$z_true,native_pred),test_RS=ari(test$z_true,rs_pred),
      truth_free_agreement_test=ari(native_pred,rs_pred),X_sha256=hash)
}
d <- do.call(rbind,cases)
d$train_RS_minus_native <- d$train_RS - d$train_native
d$test_RS_minus_native <- d$test_RS - d$test_native
write.csv(d,file.path(args[4],"paired_models.csv"),row.names=FALSE)
print(d[,c("family","data_seed","fit_seed","train_native","train_RS","oracle_test","test_native","test_RS")],row.names=FALSE)
