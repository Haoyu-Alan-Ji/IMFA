# Rscript initialization_comparison.R <RS fit dir> <output CSV>
# Label-free univariate diagnostics. PSM RMS is computed on unordered training pairs.
a<-commandArgs(TRUE);dir<-normalizePath(a[1])
pairs_psm<-function(Z) {
  p<-matrix(0,ncol(Z),ncol(Z))
  for(i in seq_len(nrow(Z))) p<-p+outer(Z[i,],Z[i,],"==")
  p/nrow(Z)
}
rms<-function(P,Q) sqrt(mean((P[upper.tri(P)]-Q[upper.tri(Q)])^2))
half_rms<-function(f){
 i<-seq_len(nrow(f$Z_all)%/%2);j<-setdiff(seq_len(nrow(f$Z_all)),i)
 rms(pairs_psm(f$Z_all[i,,drop=FALSE]),pairs_psm(f$Z_all[j,,drop=FALSE]))
}
support_jaccard<-function(f,h){
 A<-as.matrix(f$pip>=.5);B<-as.matrix(h$pip>=.5)
 n<-max(ncol(A),ncol(B));ct<-matrix(0,n,n)
 ct[seq_len(ncol(A)),seq_len(ncol(B))]<-table(factor(f$zhat,levels=f$g_labels),factor(h$zhat,levels=h$g_labels))
 assignment<-as.integer(clue::solve_LSAP(ct,maximum=TRUE))
 AA<-BB<-matrix(FALSE,nrow(A),n)
 AA[,seq_len(ncol(A))]<-A
 for(g in seq_len(n))if(assignment[g]<=ncol(B))BB[,g]<-B[,assignment[g]]
 if(sum(AA|BB)==0)return(NA_real_)
 sum(AA&BB)/sum(AA|BB)
}
rows<-list()
for(id in c("B12","B60","B120","B240","composite")){
 base<-file.path(dir,paste0("rs_",id,"_main.rds"));if(!file.exists(base))next
 f<-readRDS(base)
 for(v in c("chain2","init_hc","start_kmeans","start_mclust")){
  other<-file.path(dir,paste0("rs_",id,"_",v,".rds"));if(!file.exists(other))next
  h<-readRDS(other)
  r<-c("main", v)
  rows[[paste(id,v)]]<-data.frame(condition=id,comparison=v,G_main=length(f$g_labels),G_other=length(h$g_labels),
    ARI_initial_between=mclust::adjustedRandIndex(f$zinit,h$zinit),
    ARI_main_initial_to_final=mclust::adjustedRandIndex(f$zinit,f$zhat),
    ARI_other_initial_to_final=mclust::adjustedRandIndex(h$zinit,h$zhat),
    ARI_between=mclust::adjustedRandIndex(f$zhat,h$zhat),PSM_RMS_between=rms(f$psm,h$psm),
    PSM_RMS_within_main=half_rms(f),PSM_RMS_within_other=half_rms(h),
    support_Jaccard_including_unmatched=support_jaccard(f,h),
    mean_train_log_joint_main=mean(f$traces$loglik),mean_train_log_joint_other=mean(h$traces$loglik),
    mean_test_logp_main=mean(f$test_logpred),mean_test_logp_other=mean(h$test_logpred))
 }
}
x<-do.call(rbind,rows);write.csv(x,a[2],row.names=FALSE)
print(x[,c("condition","comparison","G_main","G_other","ARI_between","PSM_RMS_between","PSM_RMS_within_main","PSM_RMS_within_other","support_Jaccard_including_unmatched")],row.names=FALSE)
