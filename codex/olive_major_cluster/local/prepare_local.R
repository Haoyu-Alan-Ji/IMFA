# Rscript --vanilla prepare_local.R BENCHMARK_DIRECTORY OUT_DIRECTORY
# This file exports no geography. X is in the original benchmark's unit-SD coordinates.
a<-commandArgs(TRUE); bench<-normalizePath(a[1]); out<-normalizePath(a[2])
f<-readRDS(file.path(bench,"rs_k6","rs_paper_compact.rds"))$fit
X<-readRDS(file.path(bench,"rs","olive_start.rds"))$X
parent<-if(length(a)>=3L) as.integer(a[3L]) else stop("Supply parent ID locked by the contingency diagnostic"); ids<-which(f$z_hat==parent); major<-which(f$z_hat %in% which(tabulate(f$z_hat)>=3L)); stopifnot(length(major)==569L)
stopifnot(identical(dim(X),c(572L,8L)),length(ids)==123L,max(abs(colMeans(X)))<1e-12,
  max(abs(apply(X,2,sd)-1))<1e-12)
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(6819L)
fold<-sample(rep(1:4,length.out=length(ids)))
bl<-list(X=X,ids=ids,fold=fold,parent=parent,major=major,seed_folds=6819L)
saveRDS(bl,file.path(out,"blind_input.rds"))
write.csv(data.frame(row=ids,fold=fold),file.path(out,"heldout_folds.csv"),row.names=FALSE)
print(table(fold))

