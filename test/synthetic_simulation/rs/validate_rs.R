# Rscript validate_rs.R <run_manifest.csv> <extra_manifest.csv> <fit-dir> <data-dir> <output-csv>
a<-commandArgs(TRUE);manifest<-rbind(read.csv(a[1]),read.csv(a[2]));stopifnot(!anyDuplicated(manifest))
rows<-list();for(i in seq_len(nrow(manifest))){
  id<-manifest$condition[i];v<-manifest$variant[i];fn<-file.path(a[3],paste("rs",id,paste0(v,".rds"),sep="_"))
  o<-readRDS(fn);d<-readRDS(file.path(a[4],paste0(id,".rds")));g<-o$g_labels
  idx<-which(o$traces$G==length(g)); stopifnot(identical(o$condition,id),identical(o$variant,v),
     identical(dim(o$Z_all),c(200L,120L)),identical(dim(o$psm),c(120L,120L)),all(diag(o$psm)==1),
     identical(g,sort(unique(o$zhat))),length(o$qhat)==length(g),length(o$zhat)==120L,
     ncol(o$pip)==length(g),all(o$pip>=0&o$pip<=1),length(o$common_diag)==length(g),
     length(o$test_logpred)==30L,all(o$test_z%in%g),max(abs(rowSums(o$test_prob)-1))<1e-8,
     all(is.finite(unlist(o$traces))),is.finite(o$peak_mb),o$peak_mb>0,
     all(o$timing>=0),abs(sum(o$timing[1:4])-o$timing[5])<1e-6,
     identical(o$train_hash,digest::digest(d$X[d$train,,drop=FALSE],"sha256",serializeVersion=2L)),
     !o$settings$split_merge,identical(o$train,d$train),identical(o$test,d$test),
     identical(as.integer(idx),as.integer(o$modal_draws)),all(o$traces$G==apply(o$Z_all,1,function(z)length(unique(z)))))
  checkpsm<-Reduce("+",lapply(seq_len(nrow(o$Z_all)),function(b)outer(o$Z_all[b,],o$Z_all[b,],"==")))/nrow(o$Z_all)
  stopifnot(max(abs(o$psm-checkpsm))<1e-10)
  for(j in seq_along(g)) {
     chol(o$Sigma[[j]])
     stopifnot(max(abs(diag(o$Sigma[[j]])-o$psi[,j]-o$common_diag[[j]]))<1e-8)
  }
  rows[[i]]<-data.frame(condition=id,variant=v,fit_seed=o$seed,n_train=nrow(o$psm),n_test=length(o$test_logpred),
    p=nrow(o$pip),actual_K=o$settings$K,modal_G=length(g),n_retained=nrow(o$Z_all),n_at_mode=length(idx),
    total_s=o$timing[["total"]],peak_MiB=o$peak_mb,bytes=file.info(fn)$size,sha256=digest::digest(fn,algo="sha256",file=TRUE))
}
x<-do.call(rbind,rows);write.csv(x,a[5],row.names=FALSE);cat("Verified",nrow(x),"fits; size",sum(x$bytes),"\n")
