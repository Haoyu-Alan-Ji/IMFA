# Summarise completed paired calibration cases. Usage: Rscript rs_pairs.R <rs_dir> <native_dir>
args <- commandArgs(TRUE)
rdir <- normalizePath(args[1]); ndir <- normalizePath(args[2])
rsfiles <- list.files(rdir,"^rs_.*_fit[.]rds$",full.names=TRUE)
if(!length(rsfiles))quit("no",status=0L)
rows <- list(); runs <- list(); metrics <- list(); support <- list()
for(file in rsfiles) {
    tag <- sub("^rs_|_fit[.]rds$","",basename(file))
    tag <- sub("_fit[.]rds$","",tag)
    nativef <- file.path(ndir,paste0(tag,"_native.rds"))
    if(!file.exists(nativef)) next
    r <- readRDS(file); n <- readRDS(nativef)
    stopifnot(identical(r$info$data_sha256,n$x_sha256))
    sp <- function(x)sub("_fit[.]rds$",paste0("_",x,".csv"),file)
    t <- read.csv(sp("summary")); c <- read.csv(sp("components")); f <- read.csv(sp("rows"))
    aligned <- c[c$match_state=="matched",,drop=FALSE]
    ar <- as.numeric(n$metrics$MAP_ARI)
    if(length(ar)!=1L) stop("Unexpected native ARI field")
    delta <- t$ARI-ar
    eligible <- t$G==3 && delta>=-.10
    all_support_targets <- NA
    for(j in seq_len(nrow(aligned))){
        this <- f[f$component==aligned$component[j] & !is.na(f$component),,drop=FALSE]
        private <- this$row_type=="private"
        support[[length(support)+1L]] <- data.frame(t[,c("family","data_seed","fit_seed")],
            inferred=aligned$component[j],truth=aligned$matched_truth[j],
            shared_recovered=sum(this$selected[this$row_type=="shared_all"]),shared_total=sum(this$row_type=="shared_all"),
            private_recovered=sum(this$selected[private]),private_total=sum(private),
            false_other_active=sum(this$selected[this$row_type=="active_other_group"]),
            other_active_total=sum(this$row_type=="active_other_group"), F1=aligned$F1[j],FPR=aligned$FPR[j])
    }
    if(t$family=="B") {
        b <- do.call(rbind,tail(support,nrow(aligned)))
        all_support_targets <- nrow(aligned)==3 && all(b$private_recovered>=2 & b$F1>=.75 & b$FPR<=.20)
    }
    metrics[[length(metrics)+1L]]<-data.frame(t[,c("family","data_seed","fit_seed","G","ARI","paired_F1","paired_FPR","paired_TPR","mean_matched_cov_rel")],
        native_MAP_ARI=ar, RS_minus_native=delta, paired_partition_ARI=mclust::adjustedRandIndex(r$z,n$z_hat),
        partition_target=eligible, B_all_cluster_support_targets=all_support_targets)
    runs[[tag]]<-list(t=t,z=r$z)
}
if(length(metrics))write.csv(do.call(rbind,metrics),file.path(rdir,"rs_paired_results.csv"),row.names=FALSE)
if(length(support))write.csv(do.call(rbind,support),file.path(rdir,"rs_support_by_cluster.csv"),row.names=FALSE)
if(length(runs)>1)for(pair in combn(names(runs),2,simplify=FALSE)){
    a<-runs[[pair[1]]];b<-runs[[pair[2]]]
    if(a$t$family!=b$t$family || a$t$data_seed!=b$t$data_seed)next
    rows[[length(rows)+1L]]<-data.frame(family=a$t$family,data_seed=a$t$data_seed,fit_seed_a=a$t$fit_seed,
        fit_seed_b=b$t$fit_seed,between_seed_ARI=mclust::adjustedRandIndex(a$z,b$z))
}
if(length(rows))write.csv(do.call(rbind,rows),file.path(rdir,"rs_between_seeds.csv"),row.names=FALSE)


