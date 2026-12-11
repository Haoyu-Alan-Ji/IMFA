# Rscript --vanilla verify_local.R OUTDIR
a<-commandArgs(TRUE);d<-normalizePath(a[1]);b<-readRDS(file.path(d,"blind_input.rds"))
f<-list.files(d,"^f[0-4]_g[12]_c[12][.]rds$",full.names=TRUE)
stopifnot(length(f)==20L)
for(path in f){
 z<-readRDS(path);r<-which(!seq_len(nrow(b$X)) %in% z$held & seq_len(nrow(b$X)) %in% b$major)
 stopifnot(all(z$train %in% b$ids),!any(z$held %in% z$train),length(z$train)+length(z$held)==123L,
   isTRUE(all.equal(z$scale,apply(b$X[r,,drop=FALSE],2,sd))),isTRUE(all.equal(z$center,colMeans(b$X[r,,drop=FALSE]))),
   nrow(z$Z)==200L,all(z$score==z$score_upper),max(abs(rowSums(z$responsibility)-1))<1e-10,
   all(vapply(z$Sigma,function(x) min(eigen(x,symmetric=TRUE,only.values=TRUE)$values)>0,logical(1))))
}
pts<-read.csv(file.path(d,"local_membership_and_scores.csv"))
folds<-read.csv(file.path(d,"heldout_folds_summary.csv"));overall<-read.csv(file.path(d,"heldout_overall.csv"))
pp<-folds[folds$chain=="pooled",]
stopifnot(nrow(pts)==123L,!anyDuplicated(pts$id),all(pts$id==b$ids),all(pts$fold==b$fold),
 abs(sum(pts$delta)-sum(pp$delta))<1e-9,abs(sum(pts$delta)-overall$total_delta[overall$chains=="delta"])<1e-9,
 all(pp$delta<0),sum(pts$delta>0)==32L,abs(sum(pts$delta)+72.460011)<1e-4)
if(file.exists(file.path(d,"empty_draw_replay_verification.csv"))){
check<-read.csv(file.path(d,"empty_draw_replay_verification.csv"))
stopifnot(nrow(check)==123L,max(abs(check$full_finite_score-check$original_occupied_only))==0)
}
cat("Verified 20 local fits, 123 once-held-out observations, exclusion of three microcluster rows from every scaler, predictive identities and covariance positivity.\n")

