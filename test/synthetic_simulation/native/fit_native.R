# Rscript --vanilla fit_native.R STUDY_DIRECTORY CONDITION main|chain2
# Original CRAN IMIFA Gibbs sampler. The observer copies retained parameters only.
a<-commandArgs(TRUE);stopifnot(length(a)==3L);base<-normalizePath(a[1]);id<-a[2];variant<-match.arg(a[3],c("main","chain2"))
seed<-if(variant=="main")700L else 1700L;dest<-file.path(base,"native","fits",paste0(id,"_",variant,".rds"))
if(file.exists(dest))quit("no",0L)
clock<-function()unname(proc.time()[["elapsed"]])
t0<-clock()
d<-readRDS(file.path(base,"data",paste0(id,".rds")))
X<-as.matrix(d$X[d$train,,drop=FALSE]);N<-nrow(X);P<-ncol(X)
stopifnot(N==120L,P>=6L,all(is.finite(X)),isTRUE(packageVersion("IMIFA")=="2.2.0"))
Q<-min(ceiling(log(P)),ceiling(log(N)))
ctl<-list(method="IMIFA",range.G=5L,range.Q=as.integer(Q),alpha=.5,discount=.1,learn.alpha=TRUE,learn.d=TRUE,
 kappa=0,alpha.hyper=c(2,4),d.hyper=c(1,1),n.iters=1200L,burnin=400L,thinning=4L,centering=FALSE,scaling="none",
 z.init="hc",load.switch=TRUE,psi.switch=TRUE,mu.switch=TRUE,score.switch=FALSE,pi.switch=TRUE,truncated=TRUE,trunc.G=80L,verbose=FALSE)
ns<-asNamespace("IMIFA");body0<-body(get(".gibbs_IMIFA",ns))
check<-function(path){x<-body0;for(j in path)x<-x[[j]];x}
stopifnot(identical(check(86L)[[1L]],as.name("for")),identical(check(c(86L,4L,55L))[[2L]],as.name("storage")))
obs<-new.env();obs$started<-FALSE;obs$save<-vector("list",200L)
observe_state<-function(index,gs,weights,mus,psiinv,loads,qs){
 w<-as.numeric(weights);stopifnot(length(gs)==length(w),all(w>=0),sum(w)<=1+1e-7)
 L<-lapply(gs,function(h){
    q<-qs[h];if(q==0L)return(matrix(0,P,0L));u<-as.matrix(loads[[h]]);u[,seq_len(q),drop=FALSE]
 })
 obs$save[[index]]<-list(w=w,m=mus[,gs,drop=FALSE],psi=1/psiinv[,gs,drop=FALSE],L=L)
}
trace(".gibbs_IMIFA",where=ns,at=list(c(86L,4L,2L),c(86L,4L,55L)),print=FALSE,tracer=quote({
 if(!identical(.GlobalEnv$obs$last_iter,iter)){
   .GlobalEnv$obs$last_iter<-iter
   if(iter==1L){.GlobalEnv$obs$at_init<-proc.time()[["elapsed"]];.GlobalEnv$obs$prior_mu_var<-rep_len(sigma.mu,P)}
 }else{
   if(iter==burnin).GlobalEnv$obs$at_burn<-proc.time()[["elapsed"]]
   if(isTRUE(storage)){
     .GlobalEnv$observe_state(match(iter,iters),Gs,pi.prop,mu,psi.inv,lmat,Qs)
   }
   if(iter==total).GlobalEnv$obs$at_end<-proc.time()[["elapsed"]]
 }
}))
warn<-msg<-character()
observe<-function(x)withCallingHandlers(x,warning=function(w){warn<<-unique(c(warn,conditionMessage(w)))},
 message=function(m){msg<<-unique(c(msg,conditionMessage(m)))})
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(seed);invisible(Rfast::matrnorm(0L,1L,seed=seed))
raw<-observe(do.call(IMIFA::mcmc_IMIFA,c(list(X),ctl)));t_raw<-clock()
res<-observe(IMIFA::get_IMIFA_results(raw,error.metrics=FALSE,z.avgsim=FALSE))
ch<-raw[[1L]][[1L]]; Z<-as.matrix(ch$z.store);gs<-as.integer(ch$G.store);G<-as.integer(res$GQ.results$G)
z<-if(G==1L)rep.int(1L,N) else as.integer(res$Clust$MAP)
stopifnot(identical(dim(Z),c(200L,N)),length(z)==N,identical(sort(unique(z)),seq_len(G)),
  isTRUE(as.logical(attr(raw,"Adapt"))),all(attr(raw,"Uni.Meth")=="unconstrained"),
  attr(raw,"Factors")==Q,all(vapply(obs$save,length,integer(1))==4L))
modal<-which(gs==G);B<-nrow(Z);gids<-seq_len(G)
maplab<-function(i){
  labs<-sort(unique(Z[i,]));cont<-table(factor(Z[i,],levels=labs),factor(z,levels=gids))
  if(length(labs)==1)labs else labs[order(as.integer(clue::solve_LSAP(cont,maximum=TRUE)))]
}
# The Model has already returned. Only now access held-out measurements, with zero use of truth or test labels.
xt<-as.matrix(d$X[d$test,,drop=FALSE]);nt<-nrow(xt)
ladd<-function(x,y){m<-pmax(x,y);ifelse(is.finite(m),m+log(exp(x-m)+exp(y-m)),-Inf)}
lowrank_logdensity<-function(x,mu,L,v){
 stopifnot(all(v>0));E<-sweep(x,2,mu);inv<-1/v
 quad<-as.vector((E*E)%*%inv);logdet<-sum(log(v))
 if(ncol(L)>0){
   W<-L*inv;R<-chol(diag(ncol(L))+crossprod(L,W))
   pr<-forwardsolve(t(R),t(E%*%W));quad<-quad-colSums(pr^2);logdet<-logdet+2*sum(log(diag(R)))
 }
 -.5*(ncol(x)*log(2*pi)+logdet+pmax(quad,0))
}
ll_label<-matrix(-Inf,nt,G);full<-fullupper<-rep(-Inf,nt);tail<-energy<-numeric(B)
mom_mu<-mom_psi<-matrix(0,P,G);mom_s<-lapply(gids,function(j)matrix(0,P,P));mom_common<-lapply(gids,function(j)numeric(P))
madq<-matrix(NA_integer_,length(modal),G);weight<-numeric(G);psm<-matrix(0,N,N)
log_mu_max<- -.5*sum(log(2*pi*obs$prior_mu_var))
for(i in seq_len(B)){
 s<-obs$save[[i]];labs<-sort(unique(Z[i,]));r<-match(i,modal)
 psm<-psm+outer(Z[i,],Z[i,],"==")
 stopifnot(all(labs <=length(s$w)),all(s$w[labs]>0))
 e<-vapply(s$L,function(L)sum(L*L),numeric(1))
 energy[i]<-sum(e[labs])
 dlog<-sapply(seq_along(s$w),function(j)lowrank_logdensity(xt,s$m[,j],s$L[[j]],s$psi[,j]))
 dim(dlog)<-c(nt,length(s$w))
 f0<-rep(-Inf,nt);for(j in which(s$w>0))f0<-ladd(f0,log(s$w[j])+dlog[,j])
 tail[i]<-max(0,1-sum(s$w));full<-ladd(full,f0)
 fullupper<-ladd(fullupper,ladd(f0,if(tail[i]>0)log(tail[i])+log_mu_max else -Inf))
 if(!is.na(r)){
  ref<-maplab(i);ww<-s$w[ref]/sum(s$w[ref])
  for(h in gids){
   j<-ref[h];L<-s$L[[j]];diagE<-rowSums(L*L);mat<-tcrossprod(L)
   stopifnot(ncol(L)==ch$Q.store[j,i])
   diag(mat)<-diag(mat)+s$psi[,j];madq[r,h]<-ncol(L)
   mom_s[[h]]<-mom_s[[h]]+mat;mom_common[[h]]<-mom_common[[h]]+diagE
   mom_mu[,h]<-mom_mu[,h]+s$m[,j];mom_psi[,h]<-mom_psi[,h]+s$psi[,j]
   ll_label[,h]<-ladd(ll_label[,h],log(ww[h])+dlog[,j]);weight[h]<-weight[h]+ww[h]
  }
 }
}
bs<-length(modal);ll_label<-ll_label-log(bs);pred<-apply(ll_label,1L,function(x)Reduce(ladd,x))
test_z<-max.col(ll_label,ties.method="first");psm<-psm/B
diagps<-diag(psm);stopifnot(all(diagps==1),all(is.finite(pred)),all(lengths(mom_common)==P))
tr<-data.frame(G=gs,loglik=as.numeric(ch$ll.store),active_rows=NA_real_,threshold=NA_real_,loading_energy=energy,
               alpha=as.numeric(ch$alpha),discount=as.numeric(as.matrix(ch$discount)))
stopifnot(nrow(tr)==200L,all(is.finite(tr$loglik)),all(is.finite(tr$alpha)),all(is.finite(tr$discount)))
pk<-suppressWarnings(as.numeric(system2("powershell.exe",c("-NoProfile","-NonInteractive","-Command",
  shQuote(sprintf("(Get-Process -Id %d).PeakWorkingSet64",Sys.getpid()))),stdout=TRUE)))/1024^2
stopifnot(length(pk)==1L,is.finite(pk),pk>0)
take_mode<-function(x) as.integer(names(which.max(table(x))))
tm<-c(init=obs$at_init-t0,burn=obs$at_burn-obs$at_init,sampling=t_raw-obs$at_burn,post=clock()-t_raw,total=clock()-t0)
out<-list(condition=id,model="Native",variant=variant,seed=seed,zhat=z,zinit=as.integer(attr(raw[[1L]],"Z.init")),
 psm=psm,test_z=test_z,test_logpred=pred,Sigma=lapply(mom_s,"/",bs),common_diag=lapply(mom_common,"/",bs),
 qhat=apply(madq,2,take_mode),g_labels=gids,pip=NULL,traces=tr,timing=tm,peak_mb=pk,
 Z=Z,train_row=d$train,test_row=d$test,train_hash=digest::digest(X,algo="sha256",serializeVersion=2L),
 mu=mom_mu/bs,psi=mom_psi/bs,weights=weight/bs,q_draws=madq,modal_draws=modal,
 test_group_logpred=ll_label,test_logpred_full=full-log(B),test_logpred_full_upper=fullupper-log(B),tail_mass=tail,
 slice=as.integer(ch$act.store),q_package=as.integer(res$GQ.results$Q),settings=ctl,package=as.character(packageVersion("IMIFA")),
 R=R.version.string,Rfast=as.character(packageVersion("Rfast")),warnings=warn,messages=msg,
 sampler_time_before_packaging=obs$at_end-obs$at_burn,posterior_save_observer=TRUE)
saveRDS(out,paste0(dest,".part"));stopifnot(file.rename(paste0(dest,".part"),dest))
cat("DONE",id,variant,"G",G,"q",out$qhat,"timing",round(tm,2),"peak MiB",round(pk),"full upper gap",max(out$test_logpred_full_upper-out$test_logpred_full),"\n")

