# Rscript --vanilla fit_local.R REPO OUTDIR fold(0=full) G chain
a<-commandArgs(TRUE);repo<-normalizePath(a[1]);out<-normalizePath(a[2]); fold<-as.integer(a[3]);G<-as.integer(a[4]);ch<-as.integer(a[5])
stopifnot(fold %in% 0:4,G %in% 1:2,ch %in% 1:2)
fn<-file.path(out,sprintf("f%d_g%d_c%d.rds",fold,G,ch))
replay<-length(a)==6L && a[6]=="replay_empty"
if(file.exists(fn) && !replay)quit("no",0)
if(replay){previous<-readRDS(fn);fn<-sub(".rds$","_exact.rds",fn)}
source(file.path(repo,"R","rs_imifa_mcmc.R"),encoding="UTF-8")
source(file.path(repo,"R","rs_imifa.R"),encoding="UTF-8")
b<-readRDS(file.path(out,"blind_input.rds"));ids<-b$ids
held<-if(fold==0L)integer() else ids[b$fold==fold]
train<-setdiff(ids,held);sc_ref<-setdiff(b$major,held)
ctr<-colMeans(b$X[sc_ref,,drop=FALSE]);sc<-apply(b$X[sc_ref,,drop=FALSE],2,sd)
trans<-function(x)sweep(sweep(x,2,ctr),2,sc,"/")
X<-trans(b$X[train,,drop=FALSE]);Xall<-trans(b$X[ids,,drop=FALSE]);seed<-c(700L,1700L)[ch]+fold*29L
# Non-random, read-only observer at the backend's existing retained-draw write.
# The native return records continuous parameters only for occupied slots.
bucket<-new.env();bucket$draw<-vector("list",200L)
if(G==2L){
 path<-c(95L,4L,36L,3L,3L);expr<-body(rs_imifa_mcmc_current)
 for(i in path)expr<-expr[[i]]
 stopifnot(identical(expr,quote(z_store[save, ] <- z)))
 trace("rs_imifa_mcmc_current",at=list(path),where=.GlobalEnv,print=FALSE,tracer=quote({
   missing_slots<-which(tabulate(z,G_max)==0L)
   if(length(missing_slots)){
     read_only<-lapply(missing_slots,function(slot)list(g=slot,mu=mu[,slot],
       S=tcrossprod(Lambda[[slot]])+diag(psi[,slot],P),weight=mix[slot]))
     bucket$draw[[save]]<-read_only
   }
 }))
}

raw<-new.env()
observe<-function(X,state,control,ess_sampler){
 obj<-rs_imifa_mcmc_current(X,state,control,ess_sampler)
 raw$d<-obj$draws[c("z_store","row_store","q_store","mu_store","psi_store","mix_store","covariance_draws")]
 obj
}
covmat<-function(co){
 S<-diag(co$psi,length(co$psi));j<-co$rows
 if(length(j))S[j,j]<-S[j,j,drop=FALSE]+tcrossprod(co$L)
 S
}
control<-list(mixture="finite",G=G,mix_alpha=1,equal_weights=FALSE,K=6L,n_iter=1200L,burn=400L,thin=4L,
 init_method=c("hc","kmeans")[ch],init_projection=TRUE,spectral_init="pooled",mu_sd=10,nu1=3,nu2=2,
 alpha1=2.1,beta1=1,alpha2=3.1,beta2=1,rho1=3,rho2=2,omega1=3,omega2=2,a_psi=20,bpsi_shape=38,bpsi_rate=2,
 threshold_mean=1.28,threshold_sd=.5,rank_abs=1.5,rank_prop=.99,pip_cut=.5,
 split_merge=FALSE,label_moves=FALSE,empty_label_moves=FALSE,seed=seed,verbose=FALSE)
if(G==1L)control$z_init<-rep.int(1L,nrow(X))
RNGkind("Mersenne-Twister","Inversion","Rejection")
warn<-character();fit_error<-NULL;t0<-proc.time()[3L]
fit<-tryCatch(withCallingHandlers(do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=observe),control)),
 warning=function(w){warn<<-unique(c(warn,conditionMessage(w)));invokeRestart("muffleWarning")}),
 error=function(e){fit_error<<-conditionMessage(e);NULL})
if(is.null(fit)){
 # For G=1 the maintained reporting wrapper drops a dimension. The native Gibbs
 # kernel already returned every draw. All labels are exactly one by construction.
 if(G!=1L || !exists("d",raw,inherits=FALSE) || !identical(fit_error,"missing value where TRUE/FALSE needed")) stop(fit_error)
 d<-raw$d;B<-nrow(d$z_store);P<-ncol(X)
 stopifnot(all(d$z_store==1L),all(d$mix_store==1),all(is.finite(d$q_store)))
 S<-Reduce("+",lapply(d$covariance_draws,function(v) covmat(v[[1]])))/B
 summat<-function(v)matrix(rowMeans(matrix(v,nrow=P)),nrow=P,dimnames=list(colnames(X),"cluster_1"))
 fit<-list(data_info=list(K=6L,initial_partition=rep.int(1L,nrow(X))),
   z_hat=rep.int(1L,nrow(X)),z_store=d$z_store,G_store=rep.int(1L,B),psm=matrix(1,nrow(X),nrow(X)),
   row_pip=summat(d$row_store),q_hat=as.integer(names(which.max(table(d$q_store)))),
   q_store=d$q_store,psi_mean=summat(d$psi_store),mu_mean=summat(d$mu_store),Sigma=list(S),mix_store=d$mix_store)
}
stopifnot(is.null(fit$truth_info),fit$data_info$K==6L,length(fit$z_hat)==length(train))
d<-raw$d;B<-nrow(d$z_store);p<-ncol(X);dens<-array(0,dim=c(length(ids),G,B));empty_w<-numeric(B)
for(it in seq_len(B)){
 z0<-d$z_store[it,];za<-fit$z_store[it,]
 remap<-vapply(seq_len(G),function(g){zz<-unique(za[z0==g]);if(length(zz)==1L)as.integer(zz) else NA_integer_},integer(1))
 if(anyNA(remap))remap[is.na(remap)]<-setdiff(seq_len(G),remap[!is.na(remap)])
 for(g in seq_len(G)){
   w<-d$mix_store[it,g];co<-d$covariance_draws[[it]][[g]]
   if(is.null(co)){
      empty_w[it]<-empty_w[it]+w; entry<-bucket$draw[[it]]
      pos<-which(vapply(entry,function(x) x$g,integer(1))==g)
      stopifnot(length(pos)==1L,identical(entry[[pos]]$weight,w))
      S<-entry[[pos]]$S;mu_g<-entry[[pos]]$mu
   } else {
      S<-covmat(co);mu_g<-d$mu_store[,g,it]
   }
   R<-chol(S);r<-t(sweep(Xall,2,mu_g,"-"))
   lpdf<--.5*(p*log(2*pi)+2*sum(log(diag(R)))+colSums(forwardsolve(t(R),r)^2))
   dens[,remap[g],it]<-exp(lpdf)*w
 }
}
cd<-matrix(apply(dens,c(1,2),mean),length(ids),G);lower<-rowSums(cd)
# Every finite component is now included in the log mixture, including explicitly observed empty slots.
upper<-lower
stopifnot(all(lower>0),all(upper>=lower),max(abs(rowSums(d$mix_store)-1))<1e-10)
lp<-log(lower)-sum(log(sc));lpup<-log(upper)-sum(log(sc))
sl<-list(fold=fold,G=G,chain=ch,seed=seed,ids=ids,train=train,held=held,center=ctr,scale=sc,
 control=control[setdiff(names(control),"z_init")],init=fit$data_info$initial_partition,
 score=lp,score_upper=lpup,empty_weight=empty_w,responsibility=cd/lower,partition=fit$z_hat,Z=fit$z_store,
 occupied=fit$G_store,psm=fit$psm,pip=fit$row_pip,q=fit$q_hat,qs=fit$q_store,psi=fit$psi_mean,
 mu=fit$mu_mean,Sigma=fit$Sigma,weights=colMeans(fit$mix_store),warnings=warn,wrapper_summary_error=fit_error,
 seconds=as.numeric(proc.time()[3L]-t0),versions=sessionInfo(),source_md5=tools::md5sum(file.path(repo,"R",c("rs_imifa.R","rs_imifa_mcmc.R"))))
if(replay)stopifnot(identical(sl$Z,previous$Z),identical(sl$occupied,previous$occupied),
 identical(sl$pip,previous$pip),identical(sl$Sigma,previous$Sigma),all(sl$score>=previous$score-1e-12))
saveRDS(sl,paste0(fn,".part"));stopifnot(file.rename(paste0(fn,".part"),fn))
cat(basename(fn),"sec",sl$seconds,"draws",B,"sizes",tabulate(fit$z_hat),"max delta",max(lpup-lp),"\n")

