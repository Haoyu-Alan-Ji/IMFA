# Rscript predictive_matrix.R <olive_paper_benchmark directory> <output directory>
# In-sample component-conditional Gaussian score on the same standardized X.
# No geographic data or mixture weights enter this matrix.
args <- commandArgs(TRUE)
bench <- args[1]
out <- args[2]
X <- readRDS(file.path(bench,"rs","olive_start.rds"))$X
stopifnot(nrow(X)==572L,ncol(X)==8L)
ell <- function(x,mu,S) {
    U <- chol(S)
    delta <- t(sweep(x,2L,mu))
    y <- forwardsolve(t(U),delta)
    -0.5*(ncol(x)*log(2*pi)+2*sum(log(diag(U)))+colSums(y*y))
}
tables <- list()
for (k in c(3L,6L)) {
    model <- if(k==3L) "rs" else "rs_k6"
    f <- readRDS(file.path(bench,model,"rs_paper_compact.rds"))$fit
    groups <- as.integer(f$reported_clusters)
    logdens <- vapply(seq_along(groups),function(h) ell(X,f$mu_mean[,h],f$Sigma[[h]]),numeric(nrow(X)))
    for (g in seq_along(groups)) {
        members <- which(f$z_hat==groups[g])
        n <- length(members)
        scores <- colMeans(logdens[members,,drop=FALSE])
        diff <- scores - scores[g]
        tables[[length(tables)+1L]] <- data.frame(K=k,source=groups[g],size=n,parent=groups,
            mean_log_density=as.numeric(scores), mean_log_density_change=as.numeric(diff),
            sum_fixed_density_change=n*as.numeric(diff),rank_by_density=rank(-scores,ties.method="min"))
    }
}
write.csv(do.call(rbind,tables),file.path(out,"all_component_predictive_scores.csv"),row.names=FALSE)
