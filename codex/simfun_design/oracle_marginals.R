# Rscript --vanilla oracle_marginals.R <generator directory> <output directory>
args <- commandArgs(TRUE)
source(file.path(args[1], "simfun_candidate.R"))
result <- list()
for (family in c("A","B","C")) {
  d <- candidate_sample(family, 83101L, n_per_group=2000L)
  marginal_var <- 1 + d$row_norm^2 * d$gamma_true
  diag_scores <- vapply(seq_len(d$G), function(g) {
    -sum(log(marginal_var[,g]))/2 -
      rowSums(sweep(d$X^2, 2L, marginal_var[,g], "/"))/2
  }, numeric(nrow(d$X)))
  # Equal diagonal covariances in A give a three-way tie for every observation.
  pred <- max.col(diag_scores,ties.method="first")
  result[[family]] <- data.frame(family=family, data_seed=d$data_seed, N=nrow(d$X),
    diagonal_only_ARI=mclust::adjustedRandIndex(d$z_true,pred),
    diagonal_only_accuracy=mean(d$z_true==pred), trace_only_ARI=0,
    true_active_rows_per_cluster=6L, union_active_rows=d$p0, all_union_TPR=1,
    all_union_FPR=if(d$p0==6) NA_real_ else 1,
    all_union_F1=12/(6+d$p0))
}
write.csv(do.call(rbind,result),file.path(args[2],"oracle_marginals.csv"),row.names=FALSE)
print(do.call(rbind,result), row.names=FALSE)
