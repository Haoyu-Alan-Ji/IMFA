# Rscript --vanilla verify_partition_evaluation.R OUTPUT_DIRECTORY
out<-normalizePath(commandArgs(TRUE)[1]); rd<-function(name) read.csv(file.path(out,paste0(name,".csv")),stringsAsFactors=FALSE)
s<-rd("partition_scores"); p<-rd("partitions"); idx<-rd("scenario_index"); gc<-rd("geographic_contingency"); oc<-rd("one_to_one_assignment")
k<-readRDS(file.path(out,"candidate_partitions.rds")); rn<-idx$scenario
stopifnot(length(rn)==16L,nrow(p)==572L,nrow(s)==48L,nrow(k$original_Z)==4000L,
  all(tapply(gc$n,list(gc$scenario,gc$reference),sum)==572L),
  all(s$one_to_one_matched==mapply(function(x,y) sum(oc$n_matched[oc$scenario==x & oc$reference==y]),s$scenario,s$reference)))
stopifnot(all(vapply(rn,function(x) identical(as.integer(p[[x]]),k$maps[[x]][k$model_reference]),logical(1))))
con<-rd("chemical_moments");stopifnot(max(abs(con$variance_standardised-con$within_child_factor_variance-con$between_child_mean_variance-con$mean_uniqueness))<1e-10)
q<-rd("coarse_rank_distribution")
# Only populated combinations are used in aggregate.
qp<-aggregate(probability~scenario+cluster+period,q,sum)
stopifnot(all(abs(qp$probability-1)<1e-12))
x<-s[s$scenario=="raw" & s$reference=="Region",]
stopifnot(x$one_to_one_matched==495L,sum(oc$n_matched[oc$scenario=="raw" & oc$reference=="Region"]>0)==7L,
  abs(x$ARI-.843293132266551)<1e-12,all(k$representatives$both==p$both))
cat("Validated",length(rn),"candidate partitions,",nrow(p),"observations,",nrow(k$original_Z),
    "posterior draws, all contingency totals, one-to-one matches, covariance sums and rank probabilities.\n")

