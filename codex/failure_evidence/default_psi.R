# Single p240 contrast: current finite frontend uniqueness defaults vs historical settings.
# Arguments: repo, directory prepared by paired.R, CSV destination.
args <- commandArgs(TRUE)
source(file.path(args[1],"R","rs_imifa_mcmc.R"))
source(file.path(args[1],"R","rs_imifa.R"))
d <- readRDS(file.path(args[2],"data_p240.rds"))
ref <- readRDS(file.path(args[2],"rs_p240.rds"))
stopifnot(identical(ref$data_hash, d$sha256))
fit <- group_sparse_mifa(d$X, G=3L, K=d$K, n_iter=300L,burn=100L,thin=4L,
         z_init=d$z0, init_projection=TRUE,spectral_init="pooled",
         equal_weights=FALSE,mix_alpha=1,seed=700L,truth=NULL,verbose=FALSE)
stopifnot(fit$settings$a_psi==3,fit$settings$bpsi_shape==4,
          fit$settings$bpsi_rate==2,identical(as.integer(d$z0),fit$data_info$initial_partition))
summ <- data.frame(p=240, a_psi=3,bpsi_shape=4,bpsi_rate=2,
    RS_historical_prior_ARI=mclust::adjustedRandIndex(ref$method_partition,d$truth),
    default_ARI=mclust::adjustedRandIndex(fit$z_hat,d$truth),
    sizes=paste(table(fit$z_hat),collapse="/"),
    cross_ARI=mclust::adjustedRandIndex(ref$method_partition,fit$z_hat))
write.csv(summ,args[3],row.names=FALSE)
print(summ)
