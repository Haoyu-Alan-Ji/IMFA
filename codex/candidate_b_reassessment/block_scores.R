# Rscript --vanilla block_scores.R <repo> <work directory> <output directory>
args <- commandArgs(TRUE)
source(file.path(args[1],"codex/simfun_design/simfun_candidate.R"))
work <- args[2]; out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
native_dir <- if(length(args)>=4L) args[4] else "native"
folders <- c(native=native_dir,rs="rs")
files <- unlist(lapply(names(folders),function(m)
  list.files(file.path(work,folders[[m]]),paste0("^",m,"_p[0-9]+_d[0-9]+_s[0-9]+[.]rds$"),full.names=TRUE)))
if(length(args)>=5L) {
  dims <- as.integer(strsplit(args[5],",",fixed=TRUE)[[1]])
  candidate_p <- as.integer(sub("^[a-z]+_p([0-9]+)_.*","\\1",basename(files)))
  files <- files[candidate_p %in% dims]
}
stopifnot(length(files)>0L)
loglik <- function(X, mu, Sigma, idx) {
  X <- X[,idx,drop=FALSE]
  vapply(seq_along(Sigma),function(k) {
    root <- chol(Sigma[[k]][idx,idx,drop=FALSE])
    res <- forwardsolve(t(root),t(sweep(X,2L,mu[idx,k])))
    -sum(log(diag(root))) - colSums(res^2)/2
  },numeric(nrow(X)))
}
ari <- mclust::adjustedRandIndex
tables <- list()
for(file in files) {
  f <- readRDS(file)
  d <- readRDS(file.path(work,"data",sprintf("B_p%d_d%d.rds",f$p,f$data_seed)))
  stopifnot(identical(f$hash,d$hash),identical(d$hash,digest::digest(d$X,algo="sha256",serializeVersion=2L)),
            length(f$weights)==length(f$Sigma),abs(sum(f$weights)-1)<1e-8,
            all(f$weights>0),nrow(f$mu)==f$p,ncol(f$mu)==length(f$weights))
  G <- length(f$weights); S <- seq_len(12)
  for(seed in c(f$data_seed,93101:93105)) {
    eval <- if(seed==f$data_seed) d else candidate_sample("B",seed,50L,n_noise=f$p-12L)
    lf <- loglik(eval$X,f$mu,f$Sigma,seq_len(f$p))
    ls <- if(f$p==12L) lf else loglik(eval$X,f$mu,f$Sigma,S)
    conditional <- lf-ls
    full <- max.col(sweep(lf,2L,log(f$weights),"+"),ties.method="first")
    sig <- max.col(sweep(ls,2L,log(f$weights),"+"),ties.method="first")
    eq <- max.col(ls,ties.method="first")
    pairSD <- if(G>1L) combn(seq_len(G),2L,function(gh)
      sd(conditional[,gh[1L]]-conditional[,gh[2L]])) else NA_real_
    tables[[length(tables)+1L]] <- data.frame(method=f$method,p=f$p,data_seed=f$data_seed,
      fit_seed=f$fit_seed,eval_seed=seed,split=if(seed==f$data_seed)"train" else "test",N=nrow(eval$X),
      G=G,weights=paste(signif(f$weights,5L),collapse="/"),
      representative_ARI=ari(d$z_true,f$partition),full_ARI=ari(eval$z_true,full),
      signal_ARI=ari(eval$z_true,sig),signal_equal_ARI=ari(eval$z_true,eq),
      changed_drop_noise=mean(full!=sig),changed_equal_weights=mean(sig!=eq),
      min_conditional_odds_sd=min(pairSD),max_conditional_odds_sd=max(pairSD),
      X_sha256=f$hash)
    if(f$p==12L) stopifnot(identical(full,sig))
  }
}
a <- do.call(rbind,tables)
a <- a[order(a$p,a$data_seed,a$fit_seed,a$method,a$eval_seed),]
write.csv(a,file.path(out,"score_decomposition.csv"),row.names=FALSE)
test <- a[a$split=="test",]
group <- c("method","p","data_seed","fit_seed")
metrics <- c("full_ARI","signal_ARI","signal_equal_ARI","changed_drop_noise","changed_equal_weights")
av <- aggregate(test[metrics],by=test[group],FUN=mean)
av <- av[order(av$p,av$data_seed,av$fit_seed,av$method),]
write.csv(av,file.path(out,"score_test_means.csv"),row.names=FALSE)
