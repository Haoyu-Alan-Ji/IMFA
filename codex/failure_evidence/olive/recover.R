args <- commandArgs(TRUE)
out <- normalizePath(args[1], winslash="/")
repo <- normalizePath(args[2], winslash="/")
seed <- 700L
suppressPackageStartupMessages(library(IMIFA))
data("olive",package="IMIFA")
X <- scale(as.matrix(olive[, -(1:2),drop=FALSE]))
saveRDS(list(X=X,area=olive$area,region=olive$region),file.path(out,"observations.rds"))
set.seed(seed)
invisible(Rfast::matrnorm(0L,1L,seed=seed))
chain <- IMIFA::mcmc_IMIFA(X,method="MIFA",range.G=9L,range.Q=3L,n.iters=6000L,
 burnin=2000L,thinning=4L,centering=FALSE,scaling="none",z.init="hc",
 alpha=1,score.switch=FALSE,verbose=FALSE)
fit <- IMIFA::get_IMIFA_results(chain,G=9L,nonempty=TRUE,error.metrics=FALSE)
origin <- chain[[1]][[1]]
for(n in c("G.store","z.store")) cat(n,dim(origin[[n]]),length(origin[[n]]),"\n")
for(n in c("Uniquenesses","Means","Clust","Loadings")) {
 cat(n,names(fit[[n]]),"\n")
 for(k in names(fit[[n]])) cat(k, dim(fit[[n]][[k]]), length(fit[[n]][[k]]),"\n")
}
Ls <- fit$Loadings$lmats
psi <- fit$Uniquenesses$post.psi
native_cov <- lapply(seq_along(Ls),function(g) {
 L <- Ls[[g]]
 # E[LL'] computed from the aligned draws; add posterior mean diagonal uniqueness.
 M <- matrix(L,nrow=ncol(X))
 tcrossprod(M)/dim(L)[3] + diag(psi[,g],ncol(X))
})
native_support <- vapply(Ls,function(L) rowMeans(apply(abs(L),c(1L,3L),max)>.1),numeric(ncol(X)))
native_zdraw <- origin$z.store
native_g <- if(length(origin$G.store)) as.numeric(origin$G.store) else NULL
if(!is.null(native_zdraw)) {
 if(nrow(native_zdraw)==nrow(X)) native_zdraw<-t(native_zdraw)
 if(ncol(native_zdraw)==nrow(X)) native_g<-apply(native_zdraw,1L,function(z)length(unique(z)))
}
saveRDS(list(labels=as.integer(fit$Clust$MAP),G=native_g,mu=fit$Means$post.mu,
 Sigma=native_cov,psi=psi,pip=native_support,q=fit$GQ.results$Q.Mode,
 zdraw=native_zdraw,clust_names=names(fit$Clust)),file.path(out,"native.rds"))
rm(chain,fit,origin,Ls,native_zdraw);invisible(gc())
source(file.path(repo,"R/rs_imifa_mcmc.R"));source(file.path(repo,"R/rs_imifa.R"))
rs <- group_sparse_mifa(X,G=9L,K=3L,n_iter=6000L,burn=2000L,thin=4L,
 equal_weights=FALSE,mix_alpha=1,init_method="hc",init_projection=TRUE,
 spectral_init="pooled",a_psi=20,bpsi_shape=38,bpsi_rate=2,pip_cut=.5,
 seed=seed,truth=NULL,verbose=FALSE,mcmc_backend=rs_imifa_mcmc_current)
saveRDS(list(labels=as.integer(rs$z_hat),G=rs$G_store,mu=rs$mu_mean,
 Sigma=rs$Sigma,psi=rs$psi_mean,pip=rs$row_pip,q=rs$q_hat,zdraw=rs$z_store,
 psm=rs$psm,cluster=rs$reported_clusters),file.path(out,"rs.rds"))
cat("Compact fits saved\n")
