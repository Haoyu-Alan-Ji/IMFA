# Rscript prepare_predictive.R <olive_start.rds> <full RS K6 checkpoint> <out RDS>
# Only the numeric X field is selected from the input bundle. No geography or reference partition is requested.
a <- commandArgs(TRUE)
X <- readRDS(a[1])$X
f <- readRDS(a[2])$fit
g <- as.integer(f$reported_clusters)
z <- as.integer(f$z_hat)
m <- which(f$G_store==f$data_info$posterior_mode_G)
stopifnot(identical(g,1:9),identical(dim(X),c(572L,8L)),identical(as.integer(table(z))[8:9],c(2L,1L)),
    !any(c("covariance_draws","Lambda_store","Sigma_store") %in% names(f)))
mu <- f$mu_store[,g,m,drop=FALSE]
v <- f$psi_store[,g,m,drop=FALSE]+f$norm_store[,g,m,drop=FALSE]^2
w <- f$mix_store[m,g,drop=FALSE]; w <- w/rowSums(w)
stopifnot(max(abs(apply(mu,1:2,mean)-f$mu_mean))<1e-9,
          max(abs(apply(v,1:2,mean)-sapply(f$Sigma,diag)))<1e-9,
          all(v>0),all(w>0),max(abs(rowSums(w)-1))<1e-10)
o <- list(X=X,z=z,Z=f$z_store[m,,drop=FALSE],keep=m,all_retained=length(f$G_store),
          mu=mu,variance=v,weights=w,Sigma=f$Sigma,
          q=f$q_hat,pip=f$row_pip,
          source_md5=unname(tools::md5sum(a[1:2])))
saveRDS(o,a[3],compress="gzip")
cat("Draws=",length(m)," sizes=",tabulate(z)," output=",file.info(a[3])$size,"\n")
