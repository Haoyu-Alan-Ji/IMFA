a<-commandArgs(TRUE);source(file.path(a[1],"posterior_diagnostics.R"));d<-readRDS(file.path(a[2],"B12.rds"))
P<-ncol(d$X);Ix<-d$train[seq_len(9)];x<-d$X[Ix,,drop=FALSE]
for(j in 1:3){
   L<-d$L[[j]]; v<-as.numeric(d$psi[[j]]); mu<-d$mu[[j]]
   if(length(v)==1L)v<-rep(v,P)
   active<-which(rowSums(L^2)>0)
   a1<-factor_log_density(x,mu,list(psi=v,rows=active,L=L[active,,drop=FALSE]))
   R<-chol(diag(v)+tcrossprod(L)); yy<-backsolve(R,t(sweep(x,2,mu,"-")),transpose=TRUE)
   a2<--.5*(P*log(2*pi)+2*sum(log(diag(R)))+colSums(yy^2))
   stopifnot(max(abs(a1-a2))<1e-9)
}
cat("Woodbury log densities equal full Cholesky for all three real DGP loadings.\n")
