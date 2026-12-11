# Rscript --vanilla compare_native_chains.R STUDY_DIRECTORY
a<-commandArgs(TRUE);b<-normalizePath(a[1]);out<-file.path(b,"native")
ari<-function(x,y){H<-table(x,y);pc<-function(n)sum(n*(n-1))/2;v<-pc(rowSums(H));w<-pc(colSums(H));e<-v*w/choose(sum(H),2);den<-(v+w)/2-e;if(den==0)return(1);(pc(H)-e)/den}
ans<-do.call(rbind,lapply(c("B12","B60","B240"),function(id){
 p<-file.path(out,"fits",paste0(id,c("_main.rds","_chain2.rds")));xx<-lapply(p,readRDS);x<-xx[[1]];y<-xx[[2]]
 stopifnot(x$train_hash==y$train_hash,identical(x$train_row,y$train_row),identical(x$test_row,y$test_row))
 I<-upper.tri(x$psm);data.frame(condition=id,seed_main=x$seed,seed_second=y$seed,init_ARI=ari(x$zinit,y$zinit),
 held_children_main=length(unique(x$test_z)),held_children_second=length(unique(y$test_z)),representative_ARI=ari(x$zhat,y$zhat),
 mean_abs_PSM_difference=mean(abs(x$psm[I]-y$psm[I])),PSM_rms=sqrt(mean((x$psm[I]-y$psm[I])^2)),same_modal_G=length(x$g_labels)==length(y$g_labels),
 mean_logpred_difference_main_minus_second=mean(x$test_logpred-y$test_logpred))
}));write.csv(ans,file.path(out,"native_chain_agreement.csv"),row.names=FALSE);print(ans,digits=5)

