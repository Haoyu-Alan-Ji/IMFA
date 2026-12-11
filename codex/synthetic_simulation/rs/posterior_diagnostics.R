# Exact Gaussian log density with the raw saved active loading rows and uniquenesses.
# The Woodbury identity avoids repeated p-by-p Cholesky factorization.
factor_log_density <- function(X,mu,draw) {
  P <- ncol(X); psi <- draw$psi; r <- draw$rows; L <- draw$L
  C <- sweep(X,2,mu,"-"); IV <- 1/psi
  D <- sweep(C,2,IV,"*")
  d2 <- rowSums(D*C); ld <- sum(log(psi))
  if(length(r)) {
    K <- ncol(L); cholK <- chol(diag(K)+crossprod(L,sweep(L,1,IV[r],"*")))
    v <- D[,r,drop=FALSE] %*% L
    w <- backsolve(cholK,t(v),transpose=TRUE)
    d2 <- d2-colSums(w*w); ld <- ld+2*sum(log(diag(cholK)))
  }
  -.5*(P*log(2*pi)+ld+d2)
}
logsum <- function(v) { a<-max(v);a+log(sum(exp(v-a))) }
all_psm <- function(Z) {
  ans<-matrix(0,ncol(Z),ncol(Z))
  for(b in seq_len(nrow(Z))) ans<-ans+outer(Z[b,],Z[b,],"==")
  ans/nrow(Z)
}
peak_rss <- function() {
  if(.Platform$OS.type=="windows") {
    command<-paste0("(Get-Process -Id ",Sys.getpid(),").PeakWorkingSet64")
    v<-system2("powershell",c("-NoProfile","-NonInteractive","-Command",shQuote(command)),stdout=TRUE)
    return(as.numeric(tail(v,1))/2^20)
  }
  if(file.exists("/proc/self/status")){
    a<-grep("^VmHWM:",readLines("/proc/self/status"),value=TRUE)
    return(as.numeric(sub("^VmHWM:\\s*([0-9]+).*","\\1",a))/1024)
  }
  NA_real_
}
read_across_draws <- function(f,dd,X,Tst) {
  G<-length(f$reported_clusters);g<-as.integer(f$reported_clusters);B<-nrow(dd$z_store)
  cond<-f$G_store==f$data_info$posterior_mode_G
  H<-array(NA_real_,c(nrow(Tst),G,sum(cond)));wcond<-matrix(NA_real_,sum(cond),G)
  occ_mass<-numeric(sum(cond));ll<-energy<-active<-numeric(B)
  keep<-0L
  for(b in seq_len(B)) {
    rawz<-dd$z_store[b,];occ<-sort(unique(rawz))
    w<-dd$mix_store[b,occ]; stopifnot(all(w>0))
    if(cond[b]){
      keep<-keep+1L
      map<-f$label_maps[b,occ]; stopifnot(identical(sort(as.integer(map)),g))
      occ_mass[keep]<-sum(w);wcond[keep,map]<-w/sum(w)
    }
    for(j in seq_along(occ)){
      rawg<-occ[j];ind<-which(rawz==rawg)
      dr<-dd$covariance_draws[[b]][[rawg]]
      mat<-if(cond[b]) rbind(X[ind,,drop=FALSE],Tst) else X[ind,,drop=FALSE]
      dens<-factor_log_density(mat,dd$mu_store[,rawg,b],dr)
      ll[b]<-ll[b]+sum(dens[seq_along(ind)])+length(ind)*log(w[j])
      energy[b]<-energy[b]+sum(dr$L^2);active[b]<-active[b]+length(dr$rows)
      if(cond[b]) H[,map[j],keep]<-tail(dens,nrow(Tst))+log(w[j]/sum(w))
    }
  }
  score<-apply(H,1:2,logsum)-log(sum(cond))
  score<-matrix(score,nrow=nrow(Tst),ncol=G);pred<-apply(score,1,logsum)
  probs<-exp(sweep(score,1,pred,"-"))
  stopifnot(max(abs(rowSums(probs)-1))<1e-8)
  qdraw<-f$q_store[,g,drop=FALSE]
  list(test_z=g[max.col(probs,ties.method="first")],test_logpred=pred,test_prob=probs,
       weights=setNames(colMeans(wcond),g),cond=cond,occ_mass=range(occ_mass),
       traces=data.frame(draw=seq_len(B),G=as.integer(f$G_store),loglik=ll,active_rows=active,
              threshold=f$threshold_store,loading_energy=energy,alpha=f$pyp$alpha_store,
              discount=f$pyp$discount_store,mean_active_fraction=active/(ncol(X)*f$G_store)),
       active=active,qdraw=qdraw)
}
