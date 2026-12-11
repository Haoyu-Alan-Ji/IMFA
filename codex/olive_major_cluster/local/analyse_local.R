# Rscript --vanilla analyse_local.R OUTDIR BENCHMARK_DIR
# Regions enter only here, after fitting and calculating every predictive score.
a<-commandArgs(TRUE);out<-normalizePath(a[1]);bench<-normalizePath(a[2])
b<-readRDS(file.path(out,"blind_input.rds"));ids<-b$ids; N<-length(ids)
reg_all<-read.csv(file.path(bench,"evidence","author_map.csv"),stringsAsFactors=FALSE)
stopifnot(identical(reg_all$id,seq_len(nrow(b$X))))
reg<-reg_all$region[ids];isAB<-reg %in% c("North Apulia","Sicily")
emit<-function(x,n)write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE,na="")
getfit<-function(f,g,c)readRDS(file.path(out,sprintf("f%d_g%d_c%d.rds",f,g,c)))
normF<-function(x)sqrt(sum(x*x))
ari<-function(x,y){
 m<-table(x,y); pairs<-function(z)sum(z*(z-1))/2;A<-pairs(rowSums(m));B<-pairs(colSums(m));E<-A*B/choose(sum(m),2)
 if((A+B)/2==E)return(1)
 (pairs(m)-E)/((A+B)/2-E)
}
logavg<-function(x,y){m<-pmax(x,y);m+log((exp(x-m)+exp(y-m))/2)}
ord<-function(f)order(as.numeric(f$mu["oleic",])) # across chains/folds: low then high estimated oleic mean
child<-function(f)match(as.integer(f$partition),ord(f))
soft<-function(f)f$responsibility[,ord(f),drop=FALSE]
rows<-list();add<-function(key,d)rows[[key]]<<-c(rows[[key]],list(d))
points<-data.frame(id=ids,fold=b$fold,region=reg)
for(ch in 1:2){points[[paste0("delta",ch)]]<-NA_real_;points[[paste0("child",ch)]]<-NA_integer_}
points$logp1<-points$logp2<-points$low_oleic_probability<-NA_real_;points$cv_child<-NA_integer_
ref0<-getfit(0,2,1)
predcheck<-function(z,r,title,training){
  m<-table(factor(r,levels=sort(unique(reg))),factor(z,levels=1:2))
  for(i in seq_len(nrow(m)))add("membership_region",data.frame(partition=title,region=rownames(m)[i],n=sum(m[i,]),lower_oleic=m[i,1],higher_oleic=m[i,2]))
  keep<-r %in% c("North Apulia","Sicily")
  M<-table(factor(r[keep],levels=c("North Apulia","Sicily")),factor(z[keep],levels=1:2))
  recallA<-M[1,]/sum(M[1,]); recallB<-M[2,]/sum(M[2,])
  ba<-max((recallA[1]+recallB[2])/2,(recallA[2]+recallB[1])/2)
  add("membership_metrics",data.frame(partition=title,training_summary=training,n=length(z),ARI_all=ari(z,r),
   n_AB=sum(keep),ARI_AB=ari(z[keep],r[keep]),best_AB_balanced_accuracy_posthoc=ba))
}
for(fold in 0:4){
 fo<-lapply(1:2,function(g)lapply(1:2,function(ch)getfit(fold,g,ch)))
 for(g in 1:2)for(ch in 1:2){
   fit<-fo[[g]][[ch]]
   stopifnot(length(fit$train)+length(fit$held)==N,all(fit$occupied>=1L & fit$occupied<=g),nrow(fit$Z)==200L,
             fit$control$K==6L,length(fit$empty_weight)==200L,all(fit$empty_weight>=0 & fit$empty_weight<=1),
             max(abs(fit$score-fit$score_upper))<3e-8,all(!fit$held %in% fit$train))
   X<-sweep(sweep(b$X[fit$train,,drop=FALSE],2,fit$center),2,fit$scale,"/")
   channels<-ord(fit);D<-fit$partition
   weights<-fit$weights[channels];mus<-fit$mu[,channels,drop=FALSE]
   mu_mix<-drop(mus%*%weights)
   Smix<-matrix(0,ncol(X),ncol(X));rel<-0
   for(k in seq_along(channels)){
     gid<-channels[k];sam<-X[D==gid,,drop=FALSE];emp<-cov(sam);S<-fit$Sigma[[gid]]
     mn<-fit$mu[,gid];del<-mn-mu_mix;Smix<-Smix+weights[k]*(S+tcrossprod(del))
     relg<-normF(S-emp)/normF(emp);rel<-rel+nrow(sam)/nrow(X)*relg
     add("child_summary",data.frame(fold=fold,G=g,chain=ch,child=k,n_Dahl=nrow(sam),weight=weights[k],q_mode=fit$q[gid],
       covariance_relative_F=relg,mean_oleic=mn["oleic"],trace_fitted=sum(diag(S)),trace_empirical=sum(diag(emp)),
       support=paste(rownames(fit$pip)[fit$pip[,gid]>=.5],collapse="/")))
     PIP<-fit$pip[,gid]
     add("support",data.frame(fold=fold,G=g,chain=ch,child=k,acid=rownames(fit$pip),PIP=as.numeric(PIP),
       selected=as.numeric(PIP)>=.5,mean_standardised=as.numeric(mn),uniqueness=as.numeric(fit$psi[,gid])))
     ij<-which(upper.tri(S,diag=TRUE),arr.ind=TRUE)
     add("covariances",data.frame(fold=fold,G=g,chain=ch,child=k,acid1=colnames(X)[ij[,1]],acid2=colnames(X)[ij[,2]],
                                  fitted=S[ij],empirical_Dahl=emp[ij]))
     qpr<-table(factor(fit$qs[,gid],levels=0:6))
     add("q_distribution",data.frame(fold=fold,G=g,chain=ch,child=k,q=0:6,probability=as.numeric(prop.table(qpr))))
   }
   add("run_summary",data.frame(fold=fold,G=g,chain=ch,seed=fit$seed,ntrain=nrow(X),nheld=length(fit$held),
      seconds=fit$seconds,retained=nrow(fit$Z),G_occupied_min=min(fit$occupied),G_occupied_max=max(fit$occupied),
      P_all_components_occupied=mean(fit$occupied==g),max_empty_weight=max(fit$empty_weight),max_score_interval=max(fit$score_upper-fit$score),conditional_covariance_error=rel,
      pooled_moment_error=normF(Smix-cov(X))/normF(cov(X)),initial_sizes=paste(tabulate(fit$init),collapse="/"),
      final_sizes=paste(tabulate(child(fit)),collapse="/")))
   if(fold==0 && g==2){
     predcheck(child(fit),reg,paste0("full_c",ch),TRUE)
     points[[paste0("full_c",ch)]]<-child(fit)
   }
 }
 f1<-fo[[2]][[1]];f2<-fo[[2]][[2]];ix<-if(fold==0)seq_len(N) else which(b$fold==fold)
 upper<-upper.tri(f1$psm)
 za<-child(f1);zb<-child(f2);indTrain<-match(f1$train,ids)
 add("chain_agreement",data.frame(fold=fold,n_train=length(za),start_ARI=ari(f1$init,f2$init),
    Dahl_ARI=ari(za,zb),Dahl_exact_canonical_fraction=mean(za==zb),mean_abs_PSM_diff=mean(abs(f1$psm[upper]-f2$psm[upper])),
    heldout_or_full_prediction_ARI=ari(max.col(soft(f1)[ix,,drop=FALSE]),max.col(soft(f2)[ix,,drop=FALSE])),
    fit1_vs_full_train_ARI=ari(za,child(ref0)[indTrain]),fit2_vs_full_train_ARI=ari(zb,child(ref0)[indTrain])))
 if(fold==0) next
 for(ch in 1:2){
     x<-fo[[1]][[ch]];y<-fo[[2]][[ch]]
     diff<-(y$score-x$score)[ix];points[[paste0("delta",ch)]][ix]<-diff
     points[[paste0("child",ch)]][ix]<-max.col(soft(y)[ix,,drop=FALSE],ties.method="first")
     add("heldout_folds_summary",data.frame(fold=fold,chain=as.character(ch),n=length(ix),
          lp1=sum(x$score[ix]),lp2=sum(y$score[ix]),delta=sum(diff),delta_mean=mean(diff),improved=sum(diff>0)))
 }
 p1<-logavg(fo[[1]][[1]]$score[ix],fo[[1]][[2]]$score[ix])
 p2<-logavg(f1$score[ix],f2$score[ix])
 # Pool actual joint predictive densities from chains before normalising child probabilities.
 low<-(exp(f1$score[ix]-p2)*soft(f1)[ix,1]+exp(f2$score[ix]-p2)*soft(f2)[ix,1])/2
 stopifnot(all(low>=0 & low<=1+1e-15))
 points$logp1[ix]<-p1;points$logp2[ix]<-p2;points$low_oleic_probability[ix]<-low
 points$cv_child[ix]<-ifelse(low>=.5,1L,2L)
 add("heldout_folds_summary",data.frame(fold=fold,chain="pooled",n=length(ix),lp1=sum(p1),lp2=sum(p2),
     delta=sum(p2-p1),delta_mean=mean(p2-p1),improved=sum(p2>p1)))
}
points$delta<-points$logp2-points$logp1
predcheck(points$cv_child,reg,"pooled_heldout",FALSE)
for(ch in 1:2)predcheck(points[[paste0("child",ch)]],reg,paste0("heldout_c",ch),FALSE)
stopifnot(all(is.finite(points$delta)),identical(sort(points$id),sort(ids)))
for(what in c("delta","delta1","delta2")){
  d<-points[[what]];fm<-tapply(d,points$fold,mean)
  # These describe uncertainty across cases/folds; all folds share portions of training data.
  se<-sd(d)/sqrt(N);sem<-sd(fm)/sqrt(4)
  add("heldout_overall",data.frame(chains=what,total_delta=sum(d),mean_delta=mean(d),positive_points=sum(d>0),
   paired_case_se=se,paired_normal_low=mean(d)-1.96*se,paired_normal_high=mean(d)+1.96*se,
   unweighted_fold_mean=mean(fm),fold_t_low=mean(fm)-qt(.975,3)*sem,fold_t_high=mean(fm)+qt(.975,3)*sem))
}
for(r in sort(unique(reg))){
 ix<-which(reg==r);d<-points$delta[ix]
 add("heldout_by_region",data.frame(region=r,n=length(ix),delta_total=sum(d),delta_mean=mean(d),n_positive=sum(d>0)))
}
for(n in names(rows))emit(do.call(rbind,rows[[n]]),n)
emit(points,"local_membership_and_scores")
print(do.call(rbind,rows$heldout_overall),digits=5);print(do.call(rbind,rows$membership_metrics),digits=4)

