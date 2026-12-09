# Rscript compare_working_K.R <K3 compact> <K6 compact> <author/local refit partition CSV> <out folder>
a <- commandArgs(TRUE)
s3 <- readRDS(a[1L])
s6 <- readRDS(a[2L])
r <- read.csv(a[3L])
out <- normalizePath(a[4L])
f3 <- s3$fit
f6 <- s6$fit
different <- names(f3$settings)[!vapply(names(f3$settings),function(k) identical(f3$settings[[k]],f6$settings[[k]]),logical(1))]
stopifnot(identical(different,"K"),identical(f3$data_info$initial_partition,f6$data_info$initial_partition),
    identical(s3$source_md5,s6$source_md5),identical(s3$prep,s6$prep),all(r$aligned_to_author==r$archived_MAP))
emit <- function(df, name) write.csv(df,file.path(out,name),row.names=FALSE)
A <- table(K3=f3$z_hat,K6=f6$z_hat)
overlap <- as.data.frame(A)
overlap$fraction_of_K3 <- as.vector(prop.table(A,1))
overlap$fraction_of_K6 <- as.vector(prop.table(A,2))
emit(overlap,"K3_vs_K6_overlap.csv")
summary <- do.call(rbind,lapply(list(s3,s6),function(s) {
   f <- s$fit
   mod <- f$data_info$posterior_mode_G
   b <- nrow(f$z_store)
   first <- seq_len(b%/%2); second <- setdiff(seq_len(b),first)
   data.frame(K=f$settings$K,G_mode=mod,mode_frequency=mean(f$G_store==mod),
      modal_half1=sum(f$G_store[first]==mod), modal_half2=sum(f$G_store[second]==mod),
      area_ARI=mclust::adjustedRandIndex(r$area,f$z_hat),
      region_ARI=mclust::adjustedRandIndex(r$region,f$z_hat),
      author_ARI=mclust::adjustedRandIndex(r$archived_MAP,f$z_hat),
      versus_K3_ARI=mclust::adjustedRandIndex(f3$z_hat,f$z_hat),
      selected_rows_per_cluster=paste(colSums(f$row_pip>=.5),collapse="/"),
      q_modes=paste(f$q_hat,collapse="/"),q_above3_clusters=sum(f$q_hat>3),
      q_above3_observations=sum(f$q_hat[f$z_hat]>3),slice_boundary=f$pyp$slice_summary$cap_hit_probability,
      mean_alpha=mean(f$pyp$alpha_store),mean_d=mean(f$pyp$discount_store),seconds=s$runtime_seconds)
}))
emit(summary,"K3_vs_K6_metrics.csv")
qlimit <- do.call(rbind,lapply(list(f3,f6),function(f) {
    ids <- as.integer(f$reported_clusters); m <- f$G_store==f$data_info$posterior_mode_G
    do.call(rbind,lapply(ids,function(i){
        q <- f$q_store[m,i]; h <- table(r$archived_MAP[f$z_hat==i])
        data.frame(K=f$settings$K,cluster=i,n=sum(f$z_hat==i),top_author_cluster=as.integer(names(h)[which.max(h)]),
              top_author_fraction=max(h)/sum(h), q_mode=unname(f$q_hat[match(i,ids)]),
              Pr_greater3=mean(q>3), Pr_working_cap=mean(q==f$settings$K))
    }))
}))
stopifnot(!anyNA(qlimit$q_mode))
emit(qlimit,"K3_vs_K6_q.csv")
print(summary); print(table(r$archived_MAP,f6$z_hat)); print(qlimit[qlimit$K==6,])

