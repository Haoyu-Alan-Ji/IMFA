# Rscript --vanilla historical_results.R LIBRARY IMIFA_2.1.0_SOURCE OUTPUT archive|refit
args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages(library(IMIFA))
stopifnot(as.character(packageVersion("IMIFA")) == "2.1.0")
source_dir <- normalizePath(args[2]); out <- normalizePath(args[3]); kind <- match.arg(args[4],c("archive","refit"))
data(olive,package="IMIFA")
archive <- new.env()
load(file.path(source_dir,"vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda"),envir=archive)
ref <- archive$resIMIFA
elapsed <- extract_sec <- NA_real_
if (kind == "archive") {
  h <- ref
} else {
  # In Rfast 2.1.5.2, the legacy name used solely by post_conf_mat() is defunct.
  # Restore the documented replacement in this report-only closure, leaving all MCMC code intact.
  if (as.character(packageVersion("Rfast")) == "2.1.5.2") {
    legacy_pcm <- getFromNamespace("post_conf_mat","IMIFA")
    sort_env <- new.env(parent=environment(legacy_pcm))
    sort_env$sort_mat <- function(x, by.row, descending) {
      stopifnot(isTRUE(by.row),isTRUE(descending))
      Rfast::rowSort(x,descending=TRUE)
    }
    test <- matrix(c(0,.3,.7,0,.3,.7,.2,.8,0),nrow=3)
    stopifnot(all(sort_env$sort_mat(test,TRUE,TRUE)==t(apply(test,1,sort,decreasing=TRUE))))
    environment(legacy_pcm) <- sort_env
    utils::assignInNamespace("post_conf_mat",legacy_pcm,"IMIFA")
  }
  f <- readRDS(file.path(out,"native_210_raw.rds"))
  elapsed <- f$seconds; tic <- proc.time()[["elapsed"]]
  h <- IMIFA::get_IMIFA_results(f$raw, error.metrics=FALSE, z.avgsim=FALSE)
  extract_sec <- proc.time()[["elapsed"]]-tic
}
gq <- h$GQ.results; G <- as.integer(gq$G)
z <- as.integer(h$Clust$MAP); reference <- as.integer(ref$Clust$MAP)
Z_overlap <- table(factor(z,levels=seq_len(G)),factor(reference,levels=1:4))
side <- max(dim(Z_overlap))
assignment <- matrix(0,side,side); assignment[seq_len(G),1:4] <- Z_overlap
match_ref <- as.integer(clue::solve_LSAP(assignment,maximum=TRUE))[seq_len(G)]
match_ref[match_ref>4L] <- NA_integer_
qcounts <- do.call(rbind,lapply(seq_len(G),function(j) {
  v <- gq$Q.Counts[[j]]
  data.frame(cluster=j,paper_cluster=match_ref[j],q=as.integer(names(v)),draws=as.integer(v),
             conditional_probability=as.numeric(v)/sum(v))
}))
gcounts <- data.frame(G=as.integer(names(gq$G.Counts)),draws=as.integer(gq$G.Counts),
                      probability=as.numeric(gq$G.Counts)/sum(gq$G.Counts))
Z <- table(olive$area, factor(z,levels=seq_len(G)))
qmode <- as.integer(gq$Q); a <- as.numeric(h$Clust$Alpha$alpha)
delta <- as.numeric(as.matrix(h$Clust$Discount$discount))
tr <- as.integer(gq$Stored.G[1,]); n <- length(tr)
stopifnot(n==20000L, length(a)==n, length(delta)==n,nrow(olive)==length(z),all(sum(gcounts$draws)==n),
  all(tapply(qcounts$draws,qcounts$cluster,sum)==sum(tr==G)), length(qmode)==G)
ari <- mclust::adjustedRandIndex
metrics <- data.frame(origin=kind,G=G,Pr_modal_G=mean(tr==G),G_CI=paste(gq$G.CI,collapse="/"),
  q_label_order=paste(qmode,collapse="/"),q_paper_order=paste(qmode[match(seq_len(4),match_ref)],collapse="/"),
  area_ARI=ari(z,olive$area),region_ARI=ari(z,olive$region),vs_author_partition_ARI=ari(z,reference),
  size_label_order=paste(tabulate(z,nbins=G),collapse="/"),alpha_mean=mean(a),discount_mean=mean(delta),
  Pr_DP=mean(delta==0),runtime_fit_seconds=elapsed,runtime_summary_seconds=extract_sec,
  data_sha256=digest::digest(scale(as.matrix(olive[,-(1:2)])),algo="sha256",serializeVersion=2L))
parts <- data.frame(row=seq_along(z),area=as.character(olive$area),region=as.character(olive$region),
                    MAP=z,aligned_to_author=match_ref[z],archived_MAP=reference)
xtab <- function(labels) {
  x <- as.data.frame(table(labels=labels,cluster=factor(z,levels=seq_len(G))),stringsAsFactors=FALSE)
  names(x)[3] <- "n";x
}
tables <- list(metrics=metrics,G_distribution=gcounts,Q_distribution=qcounts,partition=parts,
              area_confusion=xtab(olive$area),region_confusion=xtab(olive$region))
for (name in names(tables)) write.csv(tables[[name]],file.path(out,paste0(kind,"_",name,".csv")),row.names=FALSE)
saved <- list(metrics=metrics,G=tr,alpha=a,discount=delta,q_counts=qcounts,z=z,
              versions=sessionInfo(),input_hash=metrics$data_sha256,
              mcmc_call=if(kind=="refit")attr(f$raw,"Call") else NULL)
if (kind=="refit") {
  raw_chain <- f$raw[[1]][[1]]
  saved$Z <- raw_chain$z.store; saved$Q <- raw_chain$Q.store
  saved$raw_attributes <- attributes(f$raw)[setdiff(names(attributes(f$raw)),c("names","data","Data","ObsNames","Obsnames"))]
}
saveRDS(saved,file.path(out,paste0(kind,"_compact.rds")),compress="gzip")
print(metrics); print(Z);print(gcounts)
