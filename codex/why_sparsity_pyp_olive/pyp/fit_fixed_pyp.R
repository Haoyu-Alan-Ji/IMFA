# Rscript fit_fixed_pyp.R REPO DATA_DIR OUTPUT_DIR P DATA_SEED ALPHA DISCOUNT
args <- commandArgs(TRUE)
stopifnot(length(args)==7L)
repo <- normalizePath(args[1]); datadir <- normalizePath(args[2]); out <- normalizePath(args[3])
p <- as.integer(args[4]); ds <- as.integer(args[5]); a <- as.numeric(args[6]); discount <- as.numeric(args[7])
stopifnot(p%in%c(60L,240L),ds%in%c(3101L,3102L),a%in%c(.25,.5),discount%in%c(0,.1))
key <- sprintf("a%03d_d%03d",round(100*a),round(100*discount))
path <- file.path(out,sprintf("%s_p%d_d%d_s700.rds",key,p,ds))
if(file.exists(path)) stop("Existing result: ",path)
d<-readRDS(file.path(datadir,sprintf("B_p%d_d%d.rds",p,ds)))
X<-d$X
stopifnot(identical(dim(X),c(150L,p)), all(table(d$z_true)==50L))
source(file.path(repo,"R","rs_imifa_mcmc.R"),encoding="UTF-8")
source(file.path(repo,"R","rs_imifa.R"),encoding="UTF-8")
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctrl <- list(K=8L,G_init=5L,G_max=80L,mixture="PYP",n_iter=1200L,burn=400L,thin=4L,
    init_method="hc",init_projection=TRUE,spectral_init="pooled",
    pyp_concentration=a,pyp_discount=discount,slice_rho=.75,learn_alpha=FALSE,alpha_hyper=c(2,4),
    learn_discount=FALSE,d_hyper=c(1,1),kappa=0,split_merge=FALSE,label_moves=TRUE,
    empty_label_moves=TRUE,a_psi=20,bpsi_shape=38,bpsi_rate=2,pip_cut=.5,seed=700L,verbose=FALSE)
started<-proc.time()[["elapsed"]];warn<-character()
fit<-tryCatch(withCallingHandlers(
  do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=rs_imifa_mcmc_current),ctrl)),
  warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e){writeLines(c(conditionMessage(e),warn),sub("[.]rds$","_error.txt",path));stop(e)})
id<-as.integer(fit$reported_clusters);Z<-as.matrix(fit$z_store)
stopifnot(fit$settings$mixture=="PYP",all(fit$pyp$alpha_store==a),all(fit$pyp$discount_store==discount),
  !fit$settings$split_merge,!fit$settings$learn_alpha,!fit$settings$learn_discount,
  identical(dim(Z),c(200L,150L)),all(fit$G_store==apply(Z,1L,function(x) length(unique(x)))),
  all(sort(unique(fit$z_hat))==id),all(colnames(fit$row_pip)==paste0("cluster_",id)))
ans<-list(method="rs",p=p,data_seed=ds,fit_seed=700L,setting=key,controls=ctrl,
  hash=digest::digest(X,algo="sha256",serializeVersion=2L),partition=as.integer(fit$z_hat),Z=Z,
  G_trace=as.integer(fit$G_store),reported=id,pip=fit$row_pip,
  initial_partition=fit$data_info$initial_partition,slice=fit$pyp$slice_summary,slice_trace=fit$slice_store,
  alpha_trace=fit$pyp$alpha_store,discount_trace=fit$pyp$discount_store,
  elapsed_sec=proc.time()[["elapsed"]]-started,warnings=warn,
  source_md5=tools::md5sum(file.path(repo,"R",c("rs_imifa.R","rs_imifa_mcmc.R"))),
  R=R.version.string)
tmp<-paste0(path,".partial");saveRDS(ans,tmp);stopifnot(file.rename(tmp,path))
cat(key,p,ds,"G",length(id),"sizes",table(ans$partition),
    "ARI",mclust::adjustedRandIndex(d$z_true,ans$partition),"elapsed",ans$elapsed_sec,"\n")
