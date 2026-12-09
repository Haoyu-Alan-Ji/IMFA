# Rscript --vanilla draw_scores.R <repository> <unpacked prior experiment> <fits dir> <results dir>
args <- commandArgs(TRUE)
repo <- args[1]; base <- args[2]; fits <- args[3]; out <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(repo,"codex/simfun_design/simfun_candidate.R"))
ari <- mclust::adjustedRandIndex
gaussian <- function(X,mu,Sigma) {
  R <- chol(Sigma)
  y <- forwardsolve(t(R),t(sweep(X,2L,mu)))
  -sum(log(diag(R)))-colSums(y^2)/2
}
factor_density <- function(centered,psi,L) {
  Y <- sweep(centered,2L,sqrt(psi),"/")
  q <- ncol(L)
  distance <- rowSums(Y^2)
  ld <- sum(log(psi))
  if(q>0L) {
    B <- sweep(L,1L,sqrt(psi),"/")
    R <- chol(diag(q)+crossprod(B))
    v <- forwardsolve(t(R),t(Y %*% B))
    distance <- distance-colSums(v^2)
    ld <- ld+2*sum(log(diag(R)))
  }
  -(distance+ld)/2
}
logadd <- function(a,b) pmax(a,b)+log1p(exp(-abs(a-b)))
runs <- rbind(c(3101,700),c(3101,1700),c(3102,700))
draw_rows <- integrated_rows <- clean_rows <- list()
size_string <- function(z,G) paste(tabulate(z,nbins=G),collapse="/")
for(i in seq_len(nrow(runs))) {
  ds <- runs[i,1]; fs <- runs[i,2]
  d <- readRDS(file.path(base,"data",sprintf("B_p60_d%d.rds",ds)))
  prior <- readRDS(file.path(base,"native",sprintf("native_p60_d%d_s%d.rds",ds,fs)))
  payload <- readRDS(file.path(fits,sprintf("draws_p60_d%d_s%d.rds",ds,fs)))
  stopifnot(payload$hash==d$hash,identical(d$hash,prior$hash),payload$z_trace_identical)
  tests <- lapply(93101:93105,function(s) candidate_sample("B",s,50L,n_noise=48L))
  datasets <- c(list(d),tests)
  sizes <- vapply(datasets,function(a)nrow(a$X),integer(1))
  X <- do.call(rbind,lapply(datasets,"[[","X"))
  z <- unlist(lapply(datasets,"[[","z_true"))
  parts <- split(seq_along(z),rep(seq_along(sizes),sizes))
  E <- c(ds,93101:93105); splits <- c("train",rep("test",5))
  controls <- c("full","pruned_U_loadings","signal","signal_equal")
  G <- prior$G_mode; S <- 1:12; U <- 13:60
  integrated <- setNames(vector("list",length(controls)),controls)
  Ndraws <- length(payload$draws)
  for(b in seq_len(Ndraws)) {
    a <- payload$draws[[b]]
    full <- sig <- pruned <- matrix(NA_real_,nrow(X),G)
    for(g in seq_len(G)) {
      diff <- sweep(X,2L,a$mu[,g]); psi <- a$psi[,g]; L <- a$L[[g]]
      full[,g] <- factor_density(diff,psi,L)
      sig[,g] <- factor_density(diff[,S,drop=FALSE],psi[S],L[S,,drop=FALSE])
      pruned[,g] <- sig[,g] - (sum(log(psi[U]))+
        rowSums(sweep(diff[,U,drop=FALSE]^2,2L,psi[U],"/")))/2
      if(b==1L) {
        Lp <- L; Lp[U,] <- 0
        stopifnot(max(abs(gaussian(X[1:10,],a$mu[,g],tcrossprod(Lp)+diag(psi))-pruned[1:10,g]))<1e-8,
                  max(abs(gaussian(X[1:10,],a$mu[,g],tcrossprod(L)+diag(psi))-full[1:10,g]))<1e-8)
      }
    }
    all <- list(full=sweep(full,2L,log(a$w),"+"),pruned_U_loadings=sweep(pruned,2L,log(a$w),"+"),
                signal=sweep(sig,2L,log(a$w),"+"),signal_equal=sig-log(G))
    for(k in controls) {
      mat <- all[[k]]
      integrated[[k]] <- if(b==1L) mat else logadd(integrated[[k]],mat)
      pred <- max.col(mat,ties.method="first")
      # Per-draw scores can differ from prediction after posterior integration.
      draw_rows[[length(draw_rows)+1L]] <- data.frame(data_seed=ds,fit_seed=fs,draw=a$b,
        rule=k,eval_seed=E,split=splits,
        ARI=vapply(parts,function(ix) ari(z[ix],pred[ix]),numeric(1)),
        sizes=vapply(parts,function(ix) size_string(pred[ix],G),character(1)))
    }
  }
  for(k in controls){
    pred <- max.col(integrated[[k]],ties.method="first")
    integrated_rows[[length(integrated_rows)+1L]] <- data.frame(data_seed=ds,fit_seed=fs,
      G=G,draws=Ndraws,rule=k,eval_seed=E,split=splits,
      ARI=vapply(parts,function(ix) ari(z[ix],pred[ix]),numeric(1)),
      sizes=vapply(parts,function(ix) size_string(pred[ix],G),character(1)),
      replay_maxerr=payload$maxerr)
  }
  for(Q in c(3L,5L,6L)) {
    dir <- switch(as.character(Q),"3"=file.path(base,"native"),"5"=fits,"6"=file.path(base,"q6_clean/native"))
    f <- readRDS(file.path(dir,sprintf("native_p12_d%d_s%d.rds",ds,fs)))
    Gc <- length(f$weights)
    stopifnot(identical(digest::digest(d$X[,S],algo="sha256",serializeVersion=2L),f$hash),Q==f$settings$range.Q)
    m <- vapply(seq_len(Gc),function(g) gaussian(X[,S],f$mu[,g],f$Sigma[[g]])+log(f$weights[g]),numeric(nrow(X)))
    pred <- max.col(m,ties.method="first")
    clean_rows[[length(clean_rows)+1L]] <- data.frame(data_seed=ds,fit_seed=fs,Q=Q,
      refit_origin=if(Q==5L)"new_same_Q_as_p60" else "archived_same_X",
      G=Gc,training_partition_ARI=ari(d$z_true,f$partition),eval_seed=E,split=splits,
      plugin_ARI=vapply(parts,function(ix)ari(z[ix],pred[ix]),numeric(1)),
      sizes=vapply(parts,function(ix)size_string(pred[ix],Gc),character(1)),signal_X_sha256=f$hash)
  }
}
all_draws <- do.call(rbind,draw_rows); integrated <- do.call(rbind,integrated_rows)
outputs <- list(draw_scores=all_draws,integrated_scores=integrated,signal_refits=do.call(rbind,clean_rows))
for(n in names(outputs)) write.csv(outputs[[n]],file.path(out,paste0(n,".csv")),row.names=FALSE)
print(aggregate(ARI~fit_seed+data_seed+rule,subset(integrated,split=="test"),mean))
print(aggregate(plugin_ARI~fit_seed+data_seed+Q+training_partition_ARI,
                subset(outputs$signal_refits,split=="test"),mean))
