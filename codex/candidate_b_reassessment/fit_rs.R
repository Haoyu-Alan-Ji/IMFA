# Rscript --vanilla fit_rs.R <repo> <data-directory> <outdir> <p> <data_seed> <fit_seed>
args <- commandArgs(TRUE)
stopifnot(length(args)==6L)
repo <- normalizePath(args[1]); datadir <- normalizePath(args[2]); output <- normalizePath(args[3])
p <- as.integer(args[4]); ds <- as.integer(args[5]); fs <- as.integer(args[6])
stopifnot(p %in% c(12L,20L,60L,150L,240L),any(ds==c(3101L,3102L)),fs %in% c(700L,1700L))
dest <- file.path(output,sprintf("rs_p%d_d%d_s%d.rds",p,ds,fs))
if(file.exists(dest))stop("Completed fit already exists; no refit performed.")
d <- readRDS(file.path(datadir,sprintf("B_p%d_d%d.rds",p,ds)))
X <- as.matrix(d$X)
stopifnot(identical(dim(X),c(150L,p)),all(table(d$z_true)==50L),as.integer(d$data_seed)==ds)
source(file.path(repo,"R/rs_imifa_mcmc.R"),encoding="UTF-8")
source(file.path(repo,"R/rs_imifa.R"),encoding="UTF-8")
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctrl <- list(K=8L,G_init=5L,G_max=80L,mixture="PYP",n_iter=1200L,burn=400L,thin=4L,
    init_method="hc",init_projection=TRUE,spectral_init="pooled",
    pyp_concentration=.5,pyp_discount=.1,slice_rho=.75,learn_alpha=TRUE,alpha_hyper=c(2,4),
    learn_discount=TRUE,d_hyper=c(1,1),kappa=0,split_merge=FALSE,label_moves=TRUE,
    empty_label_moves=TRUE,a_psi=20,bpsi_shape=38,bpsi_rate=2,pip_cut=.5,seed=fs,verbose=FALSE)
started <- proc.time()[["elapsed"]]
warnings <- character()
fit <- tryCatch(withCallingHandlers(
    do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=rs_imifa_mcmc_current),ctrl)),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e){writeLines(c(conditionMessage(e),warnings),sub("[.]rds$","_error.txt",dest));stop(e)})
elapsed <- proc.time()[["elapsed"]]-started
g <- as.integer(fit$reported_clusters)
G <- length(g); z <- as.integer(fit$z_hat); Z <- fit$z_store
idx <- which(fit$G_store==G)
nm <- paste0("cluster_",g)
stopifnot(identical(fit$settings$mixture,"PYP"),is.null(fit$finite_mixture),is.null(fit$truth_info),
    !fit$settings$split_merge,fit$data_info$K==8L,fit$data_info$G_max==80L,length(idx)>0,
    nrow(Z)==200L,ncol(Z)==150L,all(sort(unique(z))==g),
    all(vapply(idx,function(i)identical(sort(unique(as.integer(Z[i,]))),g),logical(1))),
    all(colnames(fit$row_pip)==nm),length(fit$Sigma)==G,ncol(fit$mu_mean)==G)
# The front end applies the same relabelling to every saved state including its
# mixing vector. Every modal-G draw comprises exactly the reported IDs.
W <- fit$mix_store[idx,g,drop=FALSE]
mass <- rowSums(W); stopifnot(all(mass>0),all(mass<=1+1e-8),all(W>0))
W <- W/mass
weights <- colMeans(W);names(weights)<-nm
stopifnot(max(abs(rowSums(W)-1))<1e-10,abs(sum(weights)-1)<1e-10)
answer <- list(method="rs",p=p,data_seed=ds,fit_seed=fs,hash=digest::digest(X,algo="sha256",serializeVersion=2L),
   partition=z,G_trace=as.integer(fit$G_store),Z=Z,mu=fit$mu_mean,Sigma=fit$Sigma,weights=weights,
   reported=g,labels=g,q=as.integer(fit$q_hat),pip=fit$row_pip,psi=fit$psi_mean,selected=fit$selected,
   initial_partition=fit$data_info$initial_partition,initial_sizes=fit$data_info$initial_cluster_sizes,
   warnings=warnings,slice=fit$pyp$slice_summary,slice_trace=fit$slice_store,
   elapsed_sec=elapsed,conditional_draws=length(idx),occupied_weight_mass_summary=summary(mass),
   stored_occupied_weights=W,controls=ctrl,settings=fit$settings,source_md5=tools::md5sum(file.path(repo,"R",c("rs_imifa.R","rs_imifa_mcmc.R"))),
   R=R.version.string,clue_version=as.character(packageVersion("clue")))
# Save to a sibling path then rename so readers see complete files.
tmp <- paste0(dest,".partial")
saveRDS(answer,tmp)
stopifnot(file.rename(tmp,dest))
cat(sprintf("p=%d data=%d fit=%d G=%d P(G)=%.3f sizes=%s ARI=%.4f seconds=%.1f\n",p,ds,fs,G,length(idx)/nrow(Z),paste(table(z),collapse="/"),
     mclust::adjustedRandIndex(z,d$z_true),elapsed))

