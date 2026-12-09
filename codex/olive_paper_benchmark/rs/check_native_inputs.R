# Read already-completed, version-matched native output. This script runs no sampler.
a <- commandArgs(TRUE)
d <- readRDS(a[1])
r <- readRDS(a[2])$raw
X_native <- attr(r,"Dataset")
z_native <- as.integer(attr(r[[1]],"Z.init"))
stopifnot(isTRUE(all.equal(unname(d$X),unname(X_native),tolerance=0,check.attributes=FALSE)),
    identical(d$z_start,z_native), length(z_native)==572L)
ref <- read.csv(a[3])
stopifnot(all(ref$aligned_to_author==ref$archived_MAP),nrow(ref)==572L)
chk <- data.frame(N=length(z_native),P=ncol(X_native),G_init=length(unique(z_native)),
    max_abs_X_difference=max(abs(d$X-X_native)),same_initial_labels=sum(d$z_start==z_native),
    init_label_sha256=digest::digest(z_native,algo="sha256",serializeVersion=2L),
    aligned_native_MAP_matches=sum(ref$aligned_to_author==ref$archived_MAP),
    area_ARI=mclust::adjustedRandIndex(ref$area,ref$MAP),region_ARI=mclust::adjustedRandIndex(ref$region,ref$MAP))
write.csv(chk,a[4],row.names=FALSE)
print(chk)
