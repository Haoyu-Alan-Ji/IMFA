args <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(args[1], mustWork = TRUE)
ari <- mclust::adjustedRandIndex
fp <- function(prefix,p) file.path(out, sprintf("%s_p%d.rds", prefix,p))
fmt <- function(x) paste(x, collapse = "/")
capacity <- as.integer(args[2])
p_list <- as.integer(args[-(1:2)])
cases <- summaries <- labels <- list()
for (p in p_list) {
  base <- readRDS(fp("data",p))
  truth <- base$truth
  z0 <- base$z0
  fits <- lapply(c(native="native",rs="rs"),function(method) {
    f <- fp(method,p)
    if (file.exists(f)) readRDS(f) else NULL
  })
  fns <- names(fits)[!vapply(fits,is.null,logical(1))]
  cols <- data.frame(p=p,i=seq_along(truth),truth=truth, oracle=base$oracle, init=z0,
                     native=NA_integer_,rs=NA_integer_,native_MAP=NA_integer_,
                     rs_reported=NA_integer_)
  both <- all(c("native","rs") %in% fns)
  gcount <- function(g) paste(paste0(names(table(g)),"=",as.integer(table(g))),collapse=";")
  sizes <- function(z) fmt(as.integer(table(z)))
  pair_ari <- if (both) ari(fits$native$z,fits$rs$z) else NA_real_
  cross_psm <- if (both) {
    D <- fits$native$PSM-fits$rs$PSM
    sqrt(mean(D[lower.tri(D)]^2))
  } else NA_real_
  for (method in fns) {
    fit <- fits[[method]]
    cols[[method]] <- fit$z
    if (length(fit$method_partition)==length(truth)) {
      cols[[if(method=="rs") "rs_reported" else "native_MAP"]] <- fit$method_partition
    }
    summaries[[length(summaries)+1L]] <- data.frame(p=p,method=method,
      G_candidate=capacity,initial_K=base$K,G_mode=fit$G,sizes=sizes(fit$z),ARI=fit$ARI,
      native_rs_ARI=pair_ari,native_rs_PSM_RMS=cross_psm,
      initial_ARI=ari(truth,z0),initial_sizes=sizes(z0), x_sha256=base$sha256,
      oracle_ARI=ari(truth,base$oracle),oracle_sizes=sizes(base$oracle),
      n_draws=nrow(fit$Z), occupied_G_counts=gcount(fit$G_trace),
      ARI_draw_min=fit$ARI_draw_range[1],ARI_draw_max=fit$ARI_draw_range[2],
      half_PSM_RMS=fit$PSM_half_RMS,elapsed_sec=fit$time,
      package_partition_ARI=if(length(fit$method_partition)==length(truth)) ari(truth,fit$method_partition) else NA_real_,
      time_to_cluster_loss_draw=if(any(fit$G_trace<capacity)) which(fit$G_trace<capacity)[1] else NA_integer_,
      stringsAsFactors=FALSE)
    pair_truth <- outer(truth,truth,"==")
    pair_z <- outer(fit$z,fit$z,"==")
    mask <- lower.tri(pair_truth)
    summaries[[length(summaries)]]$truth_pairs_split_fraction <- mean(!pair_z[mask & pair_truth])
    summaries[[length(summaries)]]$across_truth_pairs_merged_fraction <- mean(pair_z[mask & !pair_truth])
  }
  labels[[length(labels)+1L]] <- cols
}
s <- do.call(rbind,summaries)
write.csv(s,file.path(out,"finite_same_X.csv"),row.names=FALSE)
write.csv(do.call(rbind,labels),file.path(out,"finite_partitions.csv"),row.names=FALSE)
print(s[,c("p","method","G_mode","sizes","ARI","package_partition_ARI","native_rs_ARI","half_PSM_RMS")],row.names=FALSE)
