# Olive four-model baseline, four fixed-PYP cells, and two controlled G=3 models.
# Rscript --vanilla fit_olive.R <repo> <output directory> <tag>
args<-commandArgs(TRUE); repo<-normalizePath(args[1]); out<-normalizePath(args[2]); tag<-args[3]
tags<-c("native_IMIFA","native_MIFA9","RS_IMIFA","RS_MIFA9","fixed_025_0","fixed_05_0","fixed_025_01","fixed_05_01","native_MIFA3","RS_MIFA3")
stopifnot(tag %in% tags)
dest<-file.path(out,paste0(tag,".rds"));stopifnot(!file.exists(dest))
suppressPackageStartupMessages(library(IMIFA))
data("olive",package="IMIFA")
X<-scale(as.matrix(olive[,-(1:2),drop=FALSE]),center=TRUE,scale=TRUE)
stopifnot(nrow(X)==572L,ncol(X)==8L,!anyNA(X))
N<-nrow(X);P<-ncol(X);fs<-700L; notes<-character()
observe<-function(expr)withCallingHandlers(expr,warning=function(w){notes<<-c(notes,conditionMessage(w));invokeRestart("muffleWarning")})
native<-startsWith(tag,"native"); finite<-grepl("MIFA[39]$",tag); controlled<-endsWith(tag,"MIFA3"); fixed<-startsWith(tag,"fixed")
Gcap<-if(controlled)3L else 9L
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(fs)
s0<-proc.time()[["elapsed"]]
if(native){
    invisible(Rfast::matrnorm(0L,1L,seed=fs))
    ctl<-list(method=if(finite)"MIFA" else "IMIFA",range.G=if(finite)Gcap else 7L,range.Q=3L,
      n.iters=6000L,burnin=2000L,thinning=4L,centering=FALSE,scaling="none",z.init="hc",
      alpha=if(finite)1 else .5,score.switch=FALSE,verbose=FALSE)
    if(!finite)ctl<-c(ctl,list(discount=.1,learn.alpha=TRUE,learn.d=TRUE,kappa=0,trunc.G=80L))
    # Preserve this stage before extracting user-facing summaries if an extraction check fails.
    rawpath<-file.path(out,paste0("_raw_",tag,".rds"))
    if(file.exists(rawpath)){ tmp<-readRDS(rawpath);raw<-tmp$raw; sec<-tmp$sec; notes<-tmp$warnings;rm(tmp) }
    else {
      raw<-observe(do.call(IMIFA::mcmc_IMIFA,c(list(X),ctl)));sec<-proc.time()[["elapsed"]]-s0
      saveRDS(list(raw=raw,sec=sec,warnings=notes),rawpath)
    }
    h<-if(finite) observe(IMIFA::get_IMIFA_results(raw,G=Gcap,nonempty=TRUE,error.metrics=FALSE)) else observe(IMIFA::get_IMIFA_results(raw,error.metrics=FALSE))
    o<-raw[[1]][[1]]; G<-as.integer(h$GQ.results$G); z<-as.integer(h$Clust$MAP)
    Z<-o$z.store; gd<-apply(Z,1,function(v)length(unique(v))); keep<-which(gd==G)
    relz<-h$Clust$z;stopifnot(nrow(relz)==length(keep))
    Ls<-as.array(o$load); Sigma<-lapply(seq_len(G),function(j)matrix(0,P,P))
    for(i in seq_along(keep)){
       b<-keep[i];tab<-table(factor(relz[i,],levels=seq_len(G)),Z[b,])
       stopifnot(all(rowSums(tab>0)==1),all(colSums(tab>0)==1))
       k<-as.integer(colnames(tab)[apply(tab,1,which.max)])
       if(!is.null(h$Clust$pi.prop)) {
          w<-o$pi.prop[k,b];stopifnot(max(abs(w/sum(w)-h$Clust$pi.prop[,i]))<1e-8)
       }
       for(j in seq_len(G)){
          qj<-o$Q.store[k[j],b];L<-matrix(Ls[,seq_len(qj),k[j],b,drop=FALSE],P,qj)
          S<-tcrossprod(L)+diag(o$psi[,k[j],b],P)
          stopifnot(max(abs(o$mu[,k[j],b]-h$Means$mus[[j]][,i]))<1e-8,all(is.finite(S)))
          Sigma[[j]]<-Sigma[[j]]+S/length(keep)
       }
    }
    psi<-h$Uniquenesses$post.psi; mu<-h$Means$post.mu;q<-as.integer(h$GQ.results$Q.Mode);w<-h$Clust$post.pi
    pip<-lo<-hi<-NULL;ctrl<-ctl;cap<-if(!is.null(o$act.store)) max(o$act.store) else NA_integer_
    postPYP<-NULL
}else{
    source(file.path(repo,"R/rs_imifa_mcmc.R"),encoding="UTF-8");source(file.path(repo,"R/rs_imifa.R"),encoding="UTF-8")
    ctl<-list(mixture=if(finite)"finite" else "PYP",K=3L,n_iter=6000L,burn=2000L,thin=4L,
       init_method="hc",init_projection=TRUE,spectral_init="pooled",a_psi=20,bpsi_shape=38,bpsi_rate=2,
       seed=fs,verbose=FALSE)
    if(finite)ctl<-c(ctl,list(G=Gcap,equal_weights=FALSE,mix_alpha=1))
    else {
        a<-if(startsWith(tag,"fixed_025")) .25 else .5;d<-if(fixed && endsWith(tag,"_0"))0 else .1
        ctl<-c(ctl,list(G_init=7L,G_max=80L,pyp_concentration=a,pyp_discount=d,learn_alpha=!fixed,learn_discount=!fixed))
    }
    # Baseline QMD uses the entry-point defaults for the pre-existing split and label moves.
    f<-observe(do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=rs_imifa_mcmc_current),ctl)))
    sec<-proc.time()[["elapsed"]]-s0
    g<-as.integer(f$reported_clusters);G<-length(g);z<-as.integer(f$z_hat);Z<-f$z_store;gd<-f$G_store
    ix<-which(gd==G);wraw<-f$mix_store[ix,g,drop=FALSE];w<-colMeans(wraw/rowSums(wraw))
    mu<-f$mu_mean;psi<-f$psi_mean;Sigma<-f$Sigma;pip<-f$row_pip;q<-as.integer(f$q_hat);ctrl<-f$settings
    stopifnot(identical(g,seq_len(G)),is.null(f$truth_info),identical(f$settings$split_merge,!finite))
    half<-function(inds)sapply(g,function(j)rowMeans(matrix(f$row_store[,j,inds,drop=FALSE],P,length(inds))))
    first<-intersect(ix,seq_len(nrow(Z)/2));second<-setdiff(ix,first)
    lo<-if(length(first))half(first)else matrix(NA,P,G);hi<-if(length(second))half(second)else matrix(NA,P,G)
    cap<-max(f$slice_store);postPYP<-if(finite)NULL else list(alpha=f$pyp$alpha_summary,discount=f$pyp$discount_summary,move=f$pyp$move_acceptance)
}
stopifnot(length(z)==N,length(Sigma)==G,nrow(Z)==1000L,ncol(Z)==N,all(is.finite(w)),abs(sum(w)-1)<1e-8)
for(S in Sigma)chol(S)
ans<-list(tag=tag,X_sha256=digest::digest(X,algo="sha256",serializeVersion=2L),z=z,Z=Z,G=G,gd=gd,
  mu=mu,Sigma=Sigma,psi=psi,w=w,pip=pip,pip_first=lo,pip_second=hi,q=q,elapsed=sec,
  cap=cap,settings=ctrl,pyp=postPYP,warnings=notes,versions=sapply(c("IMIFA","Rfast","clue","mclust"),function(x)as.character(packageVersion(x))),
  R=R.version.string,source_md5=tools::md5sum(file.path(repo,c("R/rs_imifa_mcmc.R","R/rs_imifa.R","test/olive_four_models.qmd"))))
saveRDS(ans,paste0(dest,".partial"));stopifnot(file.rename(paste0(dest,".partial"),dest))
cat(tag,"G",G,"sizes",tabulate(z,nbins=G),"sec",sec,"\n")

