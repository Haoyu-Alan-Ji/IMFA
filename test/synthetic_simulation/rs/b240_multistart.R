# Rscript b240_multistart.R <fit-dir> <output-dir>
a<-commandArgs(TRUE);dir<-normalizePath(a[1]);out<-normalizePath(a[2])
starts<-c("main","chain2","init_hc","start_kmeans","start_mclust")
f<-setNames(lapply(starts,function(s) readRDS(file.path(dir,paste0("rs_B240_",s,".rds")))),starts)
stopifnot(length(unique(vapply(f,"[[",character(1),"train_hash")))==1L)
psm<-lapply(f,"[[","psm");ini<-lapply(f,"[[","zinit");zhat<-lapply(f,"[[","zhat")
saveRDS(list(train=f[[1]]$train,PSM=psm,initial=ini,representative=zhat),file.path(out,"b240_multistart_psm.rds"))
r<-lapply(combn(starts,2,simplify=FALSE),function(u){
 x<-f[[u[1]]];y<-f[[u[2]]];G<-max(length(x$g_labels),length(y$g_labels))
 ct<-matrix(0,G,G);ct[seq_along(x$g_labels),seq_along(y$g_labels)]<-table(factor(x$zhat,levels=x$g_labels),factor(y$zhat,levels=y$g_labels))
 perm<-as.integer(clue::solve_LSAP(ct,maximum=TRUE))
 L<-R<-matrix(FALSE,nrow(x$pip),G);L[,seq_along(x$g_labels)]<-x$pip>=.5;R[,seq_along(y$g_labels)]<-y$pip>=.5;R<-R[,perm,drop=FALSE]
 data.frame(startA=u[1],startB=u[2],seedA=x$seed,seedB=y$seed,GA=length(x$g_labels),GB=length(y$g_labels),
    initial_ARI=mclust::adjustedRandIndex(x$zinit,y$zinit),final_ARI=mclust::adjustedRandIndex(x$zhat,y$zhat),
    psm_RMS_offdiag=sqrt(mean((x$psm[upper.tri(x$psm)]-y$psm[upper.tri(y$psm)])^2)),
    jaccard_matched_pip05=sum(L&R)/sum(L|R),
    mean_heldout_logp_A=mean(x$test_logpred),mean_heldout_logp_B=mean(y$test_logpred))
})
x<-do.call(rbind,r);write.csv(x,file.path(out,"b240_multistart_pairwise.csv"),row.names=FALSE);print(x,row.names=FALSE)
