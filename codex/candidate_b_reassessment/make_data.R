# Rscript --vanilla make_data.R <repo> <working directory> <p>
args <- commandArgs(TRUE)
repo <- args[1L]; work <- args[2L]; p <- as.integer(args[3L])
source(file.path(repo,"codex/simfun_design/simfun_candidate.R"))
dims <- c(12L,20L,60L,150L,240L)
stopifnot(p %in% dims)
out <- file.path(work,"data")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
score <- function(d) {
  vapply(seq_len(d$G),function(g) {
    L <- chol(d$Sigma[[g]])
    y <- forwardsolve(t(L),t(sweep(d$X,2L,d$mu[,g])))
    log(d$weights[g]) - sum(log(diag(L))) - colSums(y^2)/2
  },numeric(nrow(d$X)))
}
hash <- function(x) digest::digest(x,algo="sha256",serializeVersion=2L)
info <- list()
for(seed in c(3101L,3102L,93101:93105)) {
  clean <- candidate_sample("B",seed,50L)
  d <- candidate_sample("B",seed,50L,n_noise=p-12L)
  S <- seq_len(12L); U <- setdiff(seq_len(p),S)
  prev <- dims[dims<p]
  stopifnot(identical(d$X[,S,drop=FALSE],clean$X),identical(d$z_true,clean$z_true),
            identical(as.integer(table(d$z_true)),rep(50L,3)),identical(d$gamma_true[S,],clean$gamma_true),
            all(d$gamma_true[U,,drop=FALSE]==0), all(d$mu==0), all(d$psi==1),all(d$q_true==2L))
  if(length(prev)) {
    smaller <- candidate_sample("B",seed,50L,n_noise=max(prev)-12L)
    stopifnot(identical(d$X[,seq_len(max(prev)),drop=FALSE],smaller$X))
  }
  for(g in 1:3) {
    stopifnot(identical(d$Lambda[[g]][S,,drop=FALSE],clean$Lambda[[g]]),
              identical(d$Sigma[[g]][S,S],clean$Sigma[[g]]),
              all(d$Lambda[[g]][U,,drop=FALSE]==0), all(d$Sigma[[g]][S,U,drop=FALSE]==0))
    if(length(U)) stopifnot(all(d$Sigma[[g]][U,U,drop=FALSE]==diag(length(U))))
  }
  whole <- score(d); sig <- score(clean)
  diff <- whole-sig
  odds <- max(abs(diff[,1]-diff[,2]),abs(diff[,1]-diff[,3]),abs(diff[,2]-diff[,3]))
  pred <- max.col(whole,ties.method="first")
  stopifnot(identical(pred,max.col(sig,ties.method="first")), odds<1e-9)
  train <- seed %in% c(3101L,3102L)
  d$hash <- hash(d$X)
  if(train) saveRDS(d,file.path(out,sprintf("B_p%d_d%d.rds",p,seed)),version=2)
  info[[as.character(seed)]] <- data.frame(p=p,n_noise=p-12L,N=nrow(d$X),data_seed=seed,
    split=if(train) "train" else "test",oracle_ARI=mclust::adjustedRandIndex(pred,d$z_true),
    oracle_accuracy=mean(pred==d$z_true),max_logodds_error=odds,
    X_sha256=d$hash,signal_X_sha256=hash(d$X[,S,drop=FALSE]),z_sha256=hash(d$z_true),
    covariance_sha256=hash(d$Sigma),support_sha256=hash(d$gamma_true))
}
result <- do.call(rbind,info)
write.csv(result,file.path(out,sprintf("oracle_p%d.csv",p)),row.names=FALSE)
print(result[,c("p","N","data_seed","split","oracle_ARI","max_logodds_error")],row.names=FALSE)
