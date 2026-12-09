# Rscript --vanilla summarise_current_native.R NATIVE_DIRECTORY AUTHOR_MAP_CSV
# Optional third argument "selftest" validates grouping/alignment on the published archive.
args <- commandArgs(TRUE)
stopifnot(length(args)>=2L)
out <- args[1]
author <- read.csv(args[2],stringsAsFactors=FALSE)
stopifnot(nrow(author)==572L,identical(author$id,seq_len(572L)))
# Dummy rows/columns allow an unequal number of clusters.
# The assignment maximises matched observations, with neither splitting nor pooling.
optimal <- function(ref,fit) {
  tab <- table(ref,fit)
  n <- max(dim(tab)); square <- matrix(0L,n,n)
  square[seq_len(nrow(tab)),seq_len(ncol(tab))] <- tab
  assign <- as.integer(clue::solve_LSAP(square,maximum=TRUE))
  valid <- seq_len(nrow(tab))
  data.frame(ref=rownames(tab),fit=ifelse(assign[valid]<=ncol(tab),
             colnames(tab)[assign[valid]],NA_character_),count=square[cbind(valid,assign[valid])])
}
score <- function(ref,z) {
  c(ARI=mclust::adjustedRandIndex(ref,z),
    unmatched=length(z)-sum(optimal(ref,z)$count))
}
archz <- author$archive_MAP
stopifnot(all.equal(unname(score(author$area,archz)),c(.9370795059,48),tolerance=1e-8),
          all.equal(unname(score(author$four_geographies,archz)),c(.9942649629,3),tolerance=1e-8))
if(length(args)>=3L && args[3]=="selftest") quit("no",0L)
write_table <- function(x,stem) write.csv(x,file.path(out,paste0("current_",stem,".csv")),row.names=FALSE)
draw <- readRDS(file.path(out,"native_220_draws.rds"))
res <- readRDS(file.path(out,"native_220_summary.rds"))
stopifnot(identical(as.character(draw$area),author$area),
   identical(as.character(draw$region),author$region),length(draw$G)==20000,
   length(draw$alpha)==20000,length(draw$discount)==20000,
   all(draw$alpha > -draw$discount),all(draw$discount>=0 & draw$discount<1))
z <- res$MAP
g <- as.integer(res$G)
stopifnot(identical(sort(unique(z)),seq_len(g)))
cl <- table(factor(z,levels=seq_len(g)))
alignment <- optimal(archz,z)
write_table(alignment,"archive_alignment")
archord <- match(as.character(seq_len(g)),alignment$fit)
qmode <- as.integer(res$Q)
stopifnot(length(qmode)==g)
write_table(data.frame(package_label=seq_len(g),size=as.integer(cl),Q=qmode,
   archive_match=alignment$ref[archord],overlap=alignment$count[archord]),"clusters")
groups <- list(area=author$area,region=author$region,geo4=author$four_geographies,archive=archz)
metrics <- do.call(rbind,lapply(names(groups),function(nm){
 x<-groups[[nm]]; sc<-score(x,z); n<-length(z); tab<-table(x,z)
 write_table(data.frame(group=rownames(tab),as.data.frame.matrix(tab),check.names=FALSE),paste0("confusion_",nm))
 data.frame(reference=nm,ARI=unname(sc[1]),unmatched_one_to_one=unname(sc[2]),
   unmatched_fraction=unname(sc[2])/n)
}))
write_table(metrics,"scores")
write_table(data.frame(author,current_MAP=z),"partition")
gcounts<-table(draw$G)
stopifnot(as.integer(names(gcounts)[which.max(gcounts)])==g,sum(gcounts)==20000)
write_table(data.frame(G=as.integer(names(gcounts)),count=as.integer(gcounts),
           probability=as.numeric(prop.table(gcounts))),"G")
qcounts<-res$GQ$Q.Counts
stopifnot(length(qcounts)==g)
qtable <- do.call(rbind,lapply(seq_len(g),function(i){
   f<-qcounts[[i]]
   stopifnot(sum(f)==sum(draw$G==g))
   data.frame(package_label=i,archive_match=alignment$ref[archord[i]],
      Q=as.integer(names(f)),count=as.integer(f),probability_given_modal_G=as.numeric(prop.table(f)))
}))
write_table(qtable,"Q")
selection <- list(all=seq_along(draw$G),G_mode=which(draw$G==g))
if(g!=4 && any(draw$G==4)) selection$G4<-which(draw$G==4)
hyper <- do.call(rbind,lapply(names(selection),function(s) {
 which<-selection[[s]]; a<-draw$alpha[which]; d<-draw$discount[which]
 data.frame(draws=s,n=length(which),alpha_mean=mean(a),alpha_q025=quantile(a,.025,names=FALSE),
   alpha_q975=quantile(a,.975,names=FALSE),alpha_negative=mean(a<0),alpha_min=min(a),
   discount_mean=mean(d),discount_q025=quantile(d,.025,names=FALSE),
   discount_q975=quantile(d,.975,names=FALSE),discount_zero=mean(d==0))
}))
write_table(hyper,"hyperparameters")
blocks<-split(seq_along(draw$G),rep(seq_len(4),each=length(draw$G)/4))
block_stats<-do.call(rbind,lapply(seq_along(blocks),function(i){
 ix<-blocks[[i]];f<-table(draw$G[ix]);data.frame(block=i,begin_sweep=10000+2*min(ix),end_sweep=10000+2*max(ix),
   G_mode=as.integer(names(f)[which.max(f)]),pG4=mean(draw$G[ix]==4),alpha_mean=mean(draw$alpha[ix]),discount_mean=mean(draw$discount[ix]),p_discount0=mean(draw$discount[ix]==0))
}))
write_table(block_stats,"quarters")
overview <- data.frame(IMIFA=draw$versions[["IMIFA"]],fit_seed=draw$seed,draws=length(draw$G),
    G_mode=g,pG4=mean(draw$G==4),pG_mode=mean(draw$G==g),G_CI_low=unname(res$GQ$G.CI[1]),
    G_CI_high=unname(res$GQ$G.CI[2]),G_max=max(draw$G),
    max_active_slice=if(length(draw$slice)) max(draw$slice) else NA_integer_,
    modal_Q_package=paste(qmode,collapse="/"),cluster_sizes_package=paste(as.integer(cl),collapse="/"),
    area_ARI=metrics$ARI[metrics$reference=="area"],geo4_ARI=metrics$ARI[metrics$reference=="geo4"],
    region_ARI=metrics$ARI[metrics$reference=="region"],archive_ARI=metrics$ARI[metrics$reference=="archive"],
    alpha_mean=mean(draw$alpha),discount_mean=mean(draw$discount),p_discount0=mean(draw$discount==0),
    MCMC_seconds=draw$runtime,postprocess_seconds=res$runtime,raw_x_sha256=draw$prep$raw_x_sha256,
    scaled_x_sha256=draw$prep$scaled_x_sha256)
write_table(overview,"overview")
cat("Posterior results\n");print(overview,digits=7);print(metrics,digits=7);print(hyper,digits=7)

