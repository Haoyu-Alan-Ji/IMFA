# Rscript initialization_check.R <work_root> <out_dir> [native_subdir]
# Reconstruct only the two published HC initialisers and native prior scales; no fitting.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)%in%c(2L,3L)); main <- if(length(a)==3L) a[3] else "native"
stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("mclust",quietly=TRUE))
suppressPackageStartupMessages(library(mclust))
files <- list.files(file.path(a[1],"data"),"^B_p[0-9]+_d[0-9]+[.]rds$",full.names=TRUE)
out <- list()
same <- function(x,y) identical(outer(x,x,"=="), outer(y,y,"=="))
for(path in files) {
  d <- readRDS(path)
  X <- d$X; p <- ncol(X); n <- nrow(X); NlP <- n<=p
  model <- if(NlP) "EII" else "VVV"
  native <- as.integer(mclust::hclass(mclust::hc(data=X,modelName=model,minclus=5L,use="VARS"),G=5L))
  cen <- scale(X,center=TRUE,scale=FALSE)
  E <- eigen(crossprod(cen)/(n-1),symmetric=TRUE)
  directions <- which(E$values>(1+sqrt(p/(n-1)))^2)
  if(!length(directions)) directions <- seq_len(8L)
  reduced <- cen %*% E$vectors[,directions,drop=FALSE]
  rmeth <- if(ncol(reduced)>=n) "EII" else "VVV"
  rs <- as.integer(mclust::hclass(if(rmeth=="EII") mclust::hcEII(reduced) else mclust::hcVVV(reduced),G=5L))
  psi_a <- 2.5
  beta <- IMIFA::psi_hyper(shape=psi_a,dat=X,type="unconstrained",covar=stats::cov(X))
  beta_regime <- if(NlP) "regularized_precision_beta0_3" else "sample_precision"
  if(!NlP) stopifnot(isTRUE(all.equal(as.numeric(beta),as.numeric((psi_a-1)/diag(solve(cov(X)))),tolerance=1e-6)))
  for(m in c("native","rs")) {
    loc <- if(m=="native") main else "rs"
    saved <- list.files(file.path(a[1],loc),sprintf("^%s_p%d_d%d_s[0-9]+[.]rds$",m,p,d$data_seed),full.names=TRUE)
    if(!length(saved)) next
    for(f in saved) {
      cpt <- readRDS(f)
      expected <- if(m=="native") native else rs
      actual <- if(m=="native") cpt$init else cpt$initial_partition
      stopifnot(same(actual,expected),identical(cpt$hash,d$hash))
      if(m=="native") stopifnot(all(cpt$package_uni=="unconstrained"),
        cpt$settings$range.Q==min(ceiling(log(p)),ceiling(log(n))))
      if(m=="rs") stopifnot(cpt$controls$a_psi==20,cpt$controls$bpsi_shape==38,
        cpt$controls$bpsi_rate==2,cpt$controls$init_projection)
      est <- if(m=="native") beta/(psi_a-1) else rep(1,p)
      out[[length(out)+1L]]<-data.frame(method=m,p=p,data_seed=d$data_seed,fit_seed=cpt$fit_seed,
        inputs_to_HC=if(m=="native")p else ncol(reduced),HC_method=if(m=="native")model else rmeth,
        HC_preprocessing=if(m=="native")"mclust::hc(use=VARS)" else "MP_projection_direct_hc",
        HC_saved_equal_up_to_permutation=TRUE,
        initial_ARI=mclust::adjustedRandIndex(actual,d$z_true),initial_sizes=paste(sort(table(actual),decreasing=TRUE),collapse="/"),
        q_start=if(m=="native")cpt$settings$range.Q else cpt$controls$K,
        uniqueness_structure="variable_and_cluster_specific",
        uniqueness_prior_scale=if(m=="native")beta_regime else "hierarchical_IG_gamma_rate",
        base_mean_signal_min=min(est[1:12]),base_mean_signal_median=median(est[1:12]),
        base_mean_signal_max=max(est[1:12]),base_mean_noise_min=if(p>12) min(est[13:p]) else NA_real_,
        base_mean_noise_median=if(p>12)median(est[13:p]) else NA_real_,
        base_mean_noise_max=if(p>12)max(est[13:p]) else NA_real_)
    }
  }
}
tab <- do.call(rbind,out)
write.csv(tab[order(tab$p,tab$data_seed,tab$fit_seed,tab$method),],file.path(a[2],"initialization_check.csv"),row.names=FALSE)
