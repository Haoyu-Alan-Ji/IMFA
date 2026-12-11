# Rscript --vanilla report/verify_archive.R .
root<-normalizePath(commandArgs(TRUE)[1L])
read_table<-function(n)read.csv(file.path(root,"tables",paste0(n,".csv")),fileEncoding="UTF-8",check.names=FALSE)
s<-read_table("fit_summary"); tie<-read_table("match_ties"); tm<-read_table("timing")
h<-read_table("heldout_scores"); byc<-read_table("matched_components"); dgn<-read_table("mcmc_two_chain")
conditions<-read.csv(file.path(root,"design","conditions.csv"))
stopifnot(nrow(conditions)==18L,nrow(s)==61L,all(table(s$model)==c(Native=21,RS=40)),
          all(table(s$condition[s$variant=="main"])==2L),nrow(h)==30*nrow(s),nrow(byc)==3*nrow(s),
          nrow(tie)==nrow(s),all(tie$checked_against_score_tables),nrow(dgn)==42L,nrow(tm)==nrow(s))
artifacts<-unlist(lapply(c("native","rs"),function(m)list.files(file.path(root,m,"fits"),"[.]rds$",full.names=TRUE)))
stopifnot(length(artifacts)==nrow(s))
result<-list()
for(i in seq_along(artifacts)){
  f<-readRDS(artifacts[i]);id<-f$condition;d<-readRDS(file.path(root,"data",paste0(id,".rds")))
  z<-if(f$model=="RS") f$Z_all else f$Z
  train<-if(f$model=="RS") f$train else f$train_row;test<-if(f$model=="RS")f$test else f$test_row
  k<-s$condition==id & s$model==f$model & s$variant==f$variant
  ix<-h$condition==id & h$model==f$model & h$variant==f$variant
  stopifnot(sum(k)==1L,sum(ix)==30L,identical(as.integer(train),as.integer(d$train)),identical(as.integer(test),as.integer(d$test)),
            length(unique(c(train,test)))==150L,all(table(d$z[train])==4*table(d$z[test])),
            identical(f$train_hash,digest::digest(d$X[train,,drop=FALSE],"sha256",serializeVersion=2L)),
            identical(dim(z),c(200L,120L)),identical(dim(f$psm),c(120L,120L)),max(abs(f$psm-t(f$psm)))<1e-12,
            all(diag(f$psm)==1),min(f$psm)>=0,max(f$psm)<=1,all(vapply(f$Sigma,function(M)!inherits(try(chol(M),silent=TRUE),"try-error"),logical(1))),
            all(h$row[ix]==as.integer(test)),all(h$truth[ix]==d$z[test]),all(h$predicted[ix]==f$test_z),
            max(abs(h$logpred[ix]-f$test_logpred))<1e-8,abs(sum(f$test_logpred)-s$test_logpred_total[k])<1e-7,
            max(abs(rowSums(as.matrix(tm[k,c("init","burn","sampling","post")]))-tm$total[k]))<.15)
  if(f$model=="RS"){
    stopifnot(all(f$pip>=0 & f$pip<=1),max(abs(rowSums(f$test_prob)-1))<1e-8,s$F1[k]>=0,s$F1[k]<=1,
      isTRUE(f$controls$learn_alpha),isTRUE(f$controls$learn_discount),!f$controls$split_merge,f$controls$pip_cut==.5)
  }else stopifnot(is.null(f$pip),is.na(s$F1[k]),is.na(s$Brier[k]))
  result[[i]]<-data.frame(condition=id,model=f$model,variant=f$variant,fit_seed=f$seed,train_sha256=f$train_hash,
       retained=nrow(z),scored_test=length(f$test_z),checks_passed=TRUE)
}
out<-do.call(rbind,result)
for(id in conditions$id)stopifnot(length(unique(out$train_sha256[out$condition==id]))==1L)
write.csv(out,file.path(root,"tables","archive_checks.csv"),row.names=FALSE)
cat("Verified all",nrow(out),"fits across",nrow(conditions),"conditions.\n")

