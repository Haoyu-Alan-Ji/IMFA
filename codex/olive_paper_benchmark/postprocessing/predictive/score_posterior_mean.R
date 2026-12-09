# Rscript score_posterior_mean.R <numeric-only input RDS> <output dir>
a<-commandArgs(TRUE)
source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]))),"predictive_functions.R"))
d<-readRDS(a[1]);o<-normalizePath(a[2])
X<-d$X;z<-d$z; G<-length(d$Sigma); parents<-1:7; micro<-8:9
mu<-apply(d$mu,1:2,mean);w<-colMeans(d$weights)
L<-sapply(seq_len(G),function(g)logN(X,mu[,g],d$Sigma[[g]]))
weighted<-sweep(L,2,log(w),"+")
original<-logsumrow(weighted)
scores<-lapply(micro,function(g){
  I<-which(z==g)
  conditional<-colMeans(L[I,,drop=FALSE])
  fitalloc<-vapply(seq_len(G),function(h)mean(d$Z[,I,drop=FALSE]==h),numeric(1))
  data.frame(micro=g,alternative=seq_len(G),own=seq_len(G)==g,
     mean_log_density=conditional,relative_to_own=conditional-conditional[g],
     mean_log_weighted=colMeans(weighted[I,,drop=FALSE]),mean_weight=w,
     model_posterior_allocation=fitalloc)
})
emit<-function(x,n)write.csv(x,file.path(o,n),row.names=FALSE,na="")
scores<-do.call(rbind,scores);emit(scores,"posterior_mean_parent_scores.csv")
rows<-points<-list()
for (g in micro) for(h in parents){
    I<-which(z%in%c(g,h));Ismall<-which(z==g);Iparent<-which(z==h)
    mass<-w[g]+w[h]; u<-w[g]/mass
    m<-mergepars(mu[,g],mu[,h],d$Sigma[[g]],d$Sigma[[h]],u)
    sepl<-logadd(log(u)+L[,g],log1p(-u)+L[,h])
    merged<-logN(X,m$mu,m$S)
    delta<-merged-sepl
    rest<-logsumrow(weighted[,setdiff(seq_len(G),c(g,h)),drop=FALSE])
    full_delta<-logadd(rest,log(mass)+merged)-original
    lab<-paste(g,h)
    rows[[lab]]<-data.frame(micro=g,parent=h,n_micro=length(Ismall),n_parent=length(Iparent),
       local_micro_weight=u,ell_separate=sum(sepl[I]),ell_merged=sum(merged[I]),
       gain=sum(delta[I]),gain_micro=sum(delta[Ismall]),gain_parent=sum(delta[Iparent]),
       mean_gain_per_micro=mean(delta[Ismall]),mean_gain_per_parent=mean(delta[Iparent]),
       full_mixture_gain_all=sum(full_delta),full_mixture_gain_other=sum(full_delta[-I]),
       raw_parent_logscore=mean(L[Ismall,h]),own_logscore=mean(L[Ismall,g]))
    points[[lab]]<-data.frame(micro=g,parent=h,row=I,role=ifelse(z[I]==g,"micro","parent"),
        log_separate=sepl[I],log_merged=merged[I],gain=delta[I],full_mixture_gain=full_delta[I])
}
gain<-do.call(rbind,rows);emit(gain,"posterior_mean_merge_gains.csv")
emit(do.call(rbind,points),"posterior_mean_pointwise.csv")
emit(data.frame(row=rep(seq_len(nrow(X)),each=G),component=rep(seq_len(G),nrow(X)),
               log_density=as.numeric(t(L))),"posterior_mean_components.csv")
for(g in micro){ vv<-gain[gain$micro==g,];print(vv[,c("micro","parent","gain","gain_micro","gain_parent","full_mixture_gain_all","raw_parent_logscore","own_logscore")],row.names=FALSE) }
