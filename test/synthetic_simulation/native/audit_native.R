# Rscript --vanilla audit_native.R STUDY_DIRECTORY [require_complete]
a<-commandArgs(TRUE);base<-normalizePath(a[1]);out<-file.path(base,"native")
files<-list.files(file.path(out,"fits"),"[.]rds$",full.names=TRUE)
expected<-c("B12","B20","B40","B60","B100","B120","B240","A","C","private075","private050","private025","snr2","snr4","imb75","imb100","hetero","composite")
ari<-function(x,y){m<-table(x,y);f<-function(a)sum(a*(a-1))/2;ex<-f(rowSums(m))*f(colSums(m))/choose(sum(m),2);den<-(f(rowSums(m))+f(colSums(m)))/2-ex;if(den==0)return(1);(f(m)-ex)/den}
lse<-function(x){m<-max(x);m+log(sum(exp(x-m)))}
items<-lapply(files,function(path){
 x<-readRDS(path);d<-readRDS(file.path(base,"data",paste0(x$condition,".rds")))
 X<-as.matrix(d$X[d$train,,drop=FALSE]);P<-ncol(X);N<-nrow(X);B<-nrow(x$Z)
 stopifnot(identical(x$train_row,d$train),identical(x$test_row,d$test),nrow(x$psm)==N,N==120L,
    x$train_hash==digest::digest(X,algo="sha256",serializeVersion=2L),is.null(x$pip),
    x$settings$method=="IMIFA",x$settings$range.Q==min(ceiling(log(P)),ceiling(log(N))),B==200,
    x$settings$centering==FALSE,x$settings$scaling=="none",x$model=="Native",
    length(x$zhat)==120,length(x$zinit)==120,nrow(x$traces)==B,all(x$g_labels==sort(unique(x$zhat))),
    all(x$traces$G==apply(x$Z,1,function(z)length(unique(z)))),all(x$traces$alpha > -x$traces$discount),
    all(is.na(x$traces$active_rows)),all(is.na(x$traces$threshold)),all(is.finite(x$traces$loading_energy)),
    all(is.finite(x$test_logpred)),length(x$test_z)==30,max(abs(apply(x$test_group_logpred,1,lse)-x$test_logpred))<1e-9,
    identical(as.integer(x$test_z),as.integer(max.col(x$test_group_logpred,ties.method="first"))),
    abs(sum(x$timing[1:4])-x$timing['total'])<.1,
    all(x$test_logpred_full_upper>=x$test_logpred_full-1e-9))
 PSM<-Reduce("+",lapply(seq_len(B),function(i)outer(x$Z[i,],x$Z[i,],"==")))/B
 stopifnot(max(abs(PSM-x$psm))<1e-12)
 for(g in seq_along(x$Sigma)){
   ss<-x$Sigma[[g]];stopifnot(identical(dim(ss),c(P,P)),all(is.finite(ss)),!inherits(try(chol(ss),silent=TRUE),"try-error"),
      max(abs(diag(ss)-x$psi[,g]-x$common_diag[[g]]))<1e-7,all(x$common_diag[[g]]>=0))
 }
 gm<-length(x$g_labels)
 data.frame(condition=x$condition,variant=x$variant,p=P,G_mode=gm,prob_Gmode=mean(x$traces$G==gm),
     minG=min(x$traces$G),maxG=max(x$traces$G),initARI=ari(x$zinit,d$z[d$train]),trainARI=ari(x$zhat,d$z[d$train]),
     testARI=ari(x$test_z,d$z[d$test]),mean_logpred=mean(x$test_logpred),
     occupancy= paste(tabulate(x$zhat),collapse="/"),q_modes=paste(x$qhat,collapse="/"),Q=x$settings$range.Q,
     Pr_q_at_bound=mean(x$q_draws==x$settings$range.Q),mean_alpha=mean(x$traces$alpha),mean_d=mean(x$traces$discount),
     slice_max=max(x$slice),slice_cap_fraction=mean(x$slice==x$settings$trunc.G),
     elapsed=x$timing[["total"]],peak_mb=x$peak_mb,mean_active_minus_modal_score=mean(x$test_logpred_full-x$test_logpred),
     max_tail_logscore_bound=max(x$test_logpred_full_upper-x$test_logpred_full),
     raw_warning=paste(x$warnings,collapse=" / "),check.names=FALSE)
})
res<-do.call(rbind,items)
res<-res[order(match(res$condition,expected),res$variant,decreasing=FALSE),]
write.csv(res,file.path(out,"native_checks.csv"),row.names=FALSE)
if(length(a)==2L && a[2]=="require_complete")stopifnot(setequal(res$condition[res$variant=="main"],expected),
  setequal(res$condition[res$variant=="chain2"],c("B12","B60","B240")),nrow(res)==21L)
print(res[c("condition","variant","p","G_mode","trainARI","testARI","elapsed","peak_mb")],row.names=FALSE,digits=4)

