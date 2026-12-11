# Rscript --vanilla run_rs.R <repo> <data dir> <fit dir> <condition> <variant>
a<-commandArgs(TRUE);stopifnot(length(a)==5L)
repo<-normalizePath(a[1]);dpath<-normalizePath(a[2]);out<-normalizePath(a[3]);id<-a[4];variant<-a[5]
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"posterior_diagnostics.R"),encoding="UTF-8")
source(file.path(repo,"R/rs_imifa_mcmc.R"),encoding="UTF-8");source(file.path(repo,"R/rs_imifa.R"),encoding="UTF-8")
stopifnot(variant %in% c("main","chain2","K2","K4","K6","gate_sparse","gate_dense",
   "mgp_weak","mgp_strong","psi_diffuse","psi_concentrated","init_hc","start_kmeans","start_mclust"))
d<-readRDS(file.path(dpath,paste0(id,".rds")))
X<-d$X[d$train,,drop=FALSE]; Tst<-d$X[d$test,,drop=FALSE]
stopifnot(nrow(X)==120,nrow(Tst)==30,all(is.finite(X)),!length(intersect(d$train,d$test)))
p<-ncol(X);fs<-switch(variant,chain2=1700L,start_kmeans=2700L,start_mclust=3700L,700L)
dest<-file.path(out,paste("rs",id,variant,sep="_"));final<-paste0(dest,".rds")
if(file.exists(final)){cat("Completed",id,variant,"\n");quit(status=0L)}
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctrl<-list(K=8L,G_init=5L,G_max=80L,mixture="PYP",n_iter=1200L,burn=400L,thin=4L,
 init_method="hc",init_projection=TRUE,spectral_init="pooled",pyp_concentration=.5,pyp_discount=.1,
 slice_rho=.75,learn_alpha=TRUE,alpha_hyper=c(2,4),learn_discount=TRUE,d_hyper=c(1,1),kappa=0,
 split_merge=FALSE,label_moves=TRUE,empty_label_moves=TRUE,a_psi=20,bpsi_shape=38,bpsi_rate=2,
 threshold_mean=1.28,threshold_sd=.5,alpha2=3.1,beta2=1,pip_cut=.5,seed=fs,verbose=FALSE)
if(variant %in% c("K2","K4","K6"))ctrl$K<-as.integer(sub("K","",variant))
if(variant=="gate_sparse")ctrl$threshold_mean<-1.8
if(variant=="gate_dense")ctrl$threshold_mean<-.8
if(variant=="mgp_weak")ctrl$alpha2<-2.1
if(variant=="mgp_strong")ctrl$alpha2<-4.1
if(variant=="psi_diffuse"){ctrl$a_psi<-8;ctrl$bpsi_shape<-14}
if(variant=="psi_concentrated"){ctrl$a_psi<-40;ctrl$bpsi_shape<-78}
if(variant=="init_hc")ctrl$init_projection<-FALSE
if(variant=="start_kmeans")ctrl$init_method<-"kmeans"
if(variant=="start_mclust")ctrl$init_method<-"mclust"
# Insert only a proc.time read at the burn boundary in a process-local copy.
# Sampling statements, random draws and returned state remain untouched.
lap<-new.env(parent=emptyenv());lap$burn<-ctrl$burn
backend<-rs_imifa_mcmc_current; bl<-as.list(body(backend))
loop<-which(vapply(bl,function(x)is.call(x)&&identical(x[[1L]],as.name("for"))&&identical(x[[2L]],as.name("iter")),logical(1)))
stopifnot(length(loop)==1L)
bl[[loop]][[4L]]<-as.call(c(as.list(bl[[loop]][[4L]]),list(quote(if(iter==lap$burn) lap$burn_end<-unname(proc.time()[["elapsed"]])))))
body(backend)<-as.call(bl)
observe_backend<-function(X,state,control,ess_sampler){
   lap$start_kernel<-unname(proc.time()[["elapsed"]]);ans<-backend(X,state,control,ess_sampler)
   lap$end_kernel<-unname(proc.time()[["elapsed"]])
   lap$raw<-ans$draws[c("z_store","mix_store","mu_store","covariance_draws")]
   ans
}
warnings<-character()
withCallingHandlers({
 t0<-unname(proc.time()[["elapsed"]])
 f<-do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=observe_backend),ctrl))
 h<-read_across_draws(f,lap$raw,X,Tst)
 g<-as.integer(f$reported_clusters); G<-length(g);z<-as.integer(f$z_hat)
 common_diag<-lapply(seq_along(g),function(j) diag(f$Sigma[[j]])-f$psi_mean[,j])
 psm<-all_psm(f$z_store)
 stopifnot(all(h$traces$G==f$G_store),length(z)==nrow(X),all(is.finite(h$test_logpred)),is.null(f$truth_info),!f$settings$split_merge,
    all(vapply(common_diag,min,numeric(1)) > -1e-8))
 t1<-unname(proc.time()[["elapsed"]])
 timing<-c(init=lap$start_kernel-t0,burn=lap$burn_end-lap$start_kernel,sampling=lap$end_kernel-lap$burn_end,post=t1-lap$end_kernel,total=t1-t0)
 case<-list(condition=id,model="RS",variant=variant,seed=fs,zhat=z,zinit=f$data_info$initial_partition,
    psm=psm,test_z=as.integer(h$test_z),test_logpred=h$test_logpred,test_prob=h$test_prob,
    Sigma=f$Sigma,common_diag=common_diag,qhat=as.integer(f$q_hat),pip=f$row_pip,mu=f$mu_mean,psi=f$psi_mean,
    g_labels=g,weights=h$weights,traces=h$traces,timing=timing,peak_mb=peak_rss(),
    Z_all=f$z_store,q_draws=h$qdraw,modal_draws=which(h$cond),occupied_weight_mass_range=h$occ_mass,
    initial_sizes=table(f$data_info$initial_partition),slice=f$pyp$slice_summary,
    controls=ctrl,settings=f$settings,warnings=warnings,train=d$train,test=d$test,
    train_hash=digest::digest(X,"sha256",serializeVersion=2L),data_id=id,R=R.version.string,
    source_md5=unname(tools::md5sum(file.path(repo,"R",c("rs_imifa.R","rs_imifa_mcmc.R")))))
 saveRDS(case,paste0(final,".part"),compress="gzip")
 stopifnot(file.rename(paste0(final,".part"),final))
 cat(sprintf("%s %s trained G=%d, mean test log score %.5f, %.1fs, peak %.1fMB\n",id,variant,G,mean(h$test_logpred),timing[["total"]],case$peak_mb))
},warning=function(w){warnings<<-unique(c(warnings,conditionMessage(w)));invokeRestart("muffleWarning")})
