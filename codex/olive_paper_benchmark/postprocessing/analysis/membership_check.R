# Rscript membership_check.R <K6 compact RDS> <output directory>
# Uses only sample allocations. Pairwise co-allocation needs no label alignment.
args <- commandArgs(TRUE)
fit <- readRDS(args[1])$fit
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
z <- fit$z_hat
Z <- fit$z_store
G <- fit$G_store
ids <- sort(unique(z))
B <- nrow(Z)
stopifnot(length(z)==ncol(Z), B==length(G), length(ids)==9L)
periods <- list(all=seq_len(B), first=seq_len(B%/%2), second=seq.int(B%/%2+1,B),
                modal=which(G==length(ids)))
pair_table <- list()
for (a in seq_along(ids)) {
  members <- which(z==ids[a])
  for (b in a:length(ids)) {
    others <- which(z==ids[b])
    npairs <- if (a==b) choose(length(members),2) else length(members)*length(others)
    if (!npairs) next
    # Cross-products of per-draw label counts equal the number of co-assigned pairs.
    counts <- function(rows) {
      vapply(sort(unique(as.vector(Z))), function(k)
        rowSums(Z[,rows,drop=FALSE]==k), numeric(B))
    }
    A <- counts(members)
    shared <- if (a==b) rowSums(A*(A-1)/2) else rowSums(A*counts(others))
    probabilities <- vapply(periods,function(ix) mean(shared[ix]/npairs),numeric(1))
    idx <- if (a==b) fit$psm[members,members,drop=FALSE][upper.tri(fit$psm[members,members,drop=FALSE])] else fit$psm[members,others,drop=FALSE]
    stopifnot(abs(mean(idx)-probabilities["modal"])<1e-8 || abs(mean(idx)-probabilities["all"])<1e-8)
    pair_table[[length(pair_table)+1L]] <- data.frame(cluster_a=ids[a], cluster_b=ids[b],
      n_a=length(members), n_b=length(others), sample_pairs=npairs,
      all=unname(probabilities["all"]), first_half=unname(probabilities["first"]),
      second_half=unname(probabilities["second"]), modal=unname(probabilities["modal"]))
  }
}
write.csv(do.call(rbind,pair_table),file.path(out,"posterior_coassignment.csv"),row.names=FALSE)
