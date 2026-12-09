# Extract occupied-component posterior means from fitted native calibration chains.
# Usage: Rscript native_parameters.R NATIVE_OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(args[1],mustWork=TRUE)
stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("clue",quietly=TRUE))
files <- list.files(out,pattern="_native[.]rds$",full.names=TRUE)
param <- audit <- list()
for (path in files) {
  fit <- readRDS(path)
  ch <- fit$raw[[1]][[1]]
  L <- as.array(ch$load)
  P <- dim(L)[1L]
  K <- dim(L)[2L]
  G <- fit$metrics$G_mode
  ix <- which(fit$G_trace==G)
  zref <- fit$covariance_reference
  mu <- matrix(0,P,G)
  weights <- numeric(G)
  cov <- replicate(G,matrix(0,P,P),simplify=FALSE)
  q_range <- numeric(0)
  zero_tail_count <- nonzero_tail <- max_abs_tail <- 0
  for (b in ix) {
    labels <- sort(unique(fit$Z[b,]))
    tab <- table(factor(fit$Z[b,],levels=labels),factor(zref,levels=seq_len(G)))
    assignment <- as.integer(clue::solve_LSAP(tab,maximum=TRUE))
    w <- ch$pi.prop[labels,b]
    stopifnot(all(w>=0),sum(w)>0)
    w <- w/sum(w)
    for (j in seq_along(labels)) {
      k <- labels[j]
      g <- assignment[j]
      q <- ch$Q.store[k,b]
      q_range <- c(q_range,q)
      A <- matrix(L[,,k,b],P,K)
      if(q<K) {
        tail <- A[, seq.int(q+1L,K),drop=FALSE]
        nonzero_tail <- nonzero_tail+sum(tail!=0)
        zero_tail_count <- zero_tail_count+length(tail)
        max_abs_tail <- max(max_abs_tail,abs(tail))
      }
      Aq <- A[,seq_len(q),drop=FALSE]
      cov[[g]] <- cov[[g]]+tcrossprod(Aq)+diag(ch$psi[,k,b],P,P)
      mu[,g] <- mu[,g]+ch$mu[,k,b]
      weights[g] <- weights[g]+w[j]
    }
  }
  cov <- lapply(cov,"/",length(ix))
  mu <- mu/length(ix)
  weights <- weights/length(ix)
  discrepancy <- max(vapply(seq_len(G),function(g) max(abs(cov[[g]]-fit$Sigma[[g]])),numeric(1)))
  stopifnot(discrepancy<1e-8, all(abs(sum(weights)-1)<1e-10),all(is.finite(mu)),min(weights)>0)
  tag <- sub("_native[.]rds$","",basename(path))
  param[[tag]] <- list(family=fit$metrics$family,data_seed=fit$metrics$data_seed,fit_seed=fit$metrics$fit_seed,
      Sigma=cov,mu=mu,weights=weights,reference=zref,x_sha256=fit$x_sha256,
      modal_G=G,conditional_draws=ix)
  audit[[tag]] <- data.frame(run=tag,modal_draws=length(ix),stored_factor_columns=K,
      occupied_saved_q_min=min(q_range),occupied_saved_q_median=median(q_range),occupied_saved_q_max=max(q_range),
      occupied_saved_q_counts=paste(paste0(names(table(q_range)),"=",as.integer(table(q_range))),collapse=";"),
      padded_loading_entries=zero_tail_count,padded_nonzeros=nonzero_tail,max_abs_padded_loading=max_abs_tail,
      largest_covariance_discrepancy=discrepancy,weight_sum=sum(weights))
}
saveRDS(param,file.path(out,"native_parameters.rds"))
write.csv(do.call(rbind,audit),file.path(out,"native_q_covariance_check.csv"),row.names=FALSE)
print(do.call(rbind,audit))
