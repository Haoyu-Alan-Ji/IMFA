# Rscript compact_rs_olive.R <full checkpoint> <compact checkpoint>
# Keep posterior allocation/gate/rank draws for every label that can occur after the
# original alignment. Empty cap slots and continuous loading trajectories are omitted.
a <- commandArgs(TRUE)
s <- readRDS(a[1L])
f <- s$fit
script_path <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
source(file.path(dirname(normalizePath(script_path)), "spectra_rs_olive.R"),encoding="UTF-8")
k <- seq_len(max(f$z_store))
keep <- c("model","settings","data_info","G_store","z_hat","z_store","psm","reported_clusters",
          "row_pip","row_norm","q_hat","psi_mean","mu_mean","Sigma","slice_store","tail_mass_store",
          "omega_store","threshold_store")
cf <- f[keep]
cf$pyp <- f$pyp[c("alpha_store","discount_store","alpha_summary","discount_summary","slice_summary",
                   "move_acceptance","alpha_acceptance","discount_acceptance")]
cf$row_store <- f$row_store[,k,,drop=FALSE]
cf$mu_store <- f$mu_store[,k,,drop=FALSE]
cf$size_store <- f$size_store[,k,drop=FALSE]
cf$q_store <- f$q_store[,k,drop=FALSE]
cf$spectrum <- rs_spectrum(f)
s$fit <- cf
s$compact <- list(aligned_labels=k,all_retained_allocations=TRUE,
        gate_and_q="all occupied or potentially occupied aligned slots",covariance="modal-G posterior mean per component")
test <- colSums(cf$size_store)>0
stopifnot(all(test),all(rowSums(cf$size_store)==ncol(f$z_store)),
          identical(dim(f$z_store),dim(cf$z_store)),identical(f$G_store,cf$G_store),
          identical(f$G_store,as.numeric(rowSums(cf$size_store>0))) || all(f$G_store==rowSums(cf$size_store>0)))
saveRDS(s,paste0(a[2L],".part"),compress="gzip")
stopifnot(file.rename(paste0(a[2L],".part"),a[2L]))
cat("Full",file.info(a[1L])$size,"bytes, compact",file.info(a[2L])$size,"bytes, labels",length(k),"\n")


