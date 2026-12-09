args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(args[1],mustWork=TRUE)
files <- list.files(out,pattern="_native[.]rds$",full.names=TRUE)
stopifnot(length(files)>0)
fits <- lapply(files,readRDS)
m <- do.call(rbind,lapply(fits,function(x) x$metrics))
m$passes_initial <- m$MAP_ARI>=.60 & m$G_mode==3L & m$largest_prop<=.50
m <- m[order(m$family,m$data_seed,m$fit_seed),]
write.csv(m,file.path(out,"native_summary.csv"),row.names=FALSE)
c <- do.call(rbind,lapply(fits,function(x) x$matched_groups))
write.csv(c,file.path(out,"native_covariance.csv"),row.names=FALSE)
pairs <- list()
for (i in seq_along(fits)) for (j in seq_along(fits)) {
  a <- fits[[i]]
  b <- fits[[j]]
  if(j<=i || a$x_sha256!=b$x_sha256) next
  D <- a$full_PSM-b$full_PSM
  pairs[[length(pairs)+1L]] <- data.frame(family=a$metrics$family,data_seed=a$metrics$data_seed,
    seed_a=a$metrics$fit_seed,seed_b=b$metrics$fit_seed,
    MAP_ARI_between=mclust::adjustedRandIndex(a$z_hat,b$z_hat),
    Dahl_ARI_between=mclust::adjustedRandIndex(a$z_dahl,b$z_dahl),
    PSM_offdiag_RMS=sqrt(mean(D[lower.tri(D)]^2)),
    PSM_offdiag_MAE=mean(abs(D[lower.tri(D)])),x_sha256=a$x_sha256)
}
if(length(pairs)) write.csv(do.call(rbind,pairs),file.path(out,"native_cross_chain.csv"),row.names=FALSE)
print(m[,c("family","data_seed","fit_seed","MAP_ARI","G_mode","sizes","q_package_MAP","Sigma_mean_relative_F","Sigma_alloc_weighted_relative_F","passes_initial")],row.names=FALSE)
if(length(pairs)) print(do.call(rbind,pairs),row.names=FALSE)
