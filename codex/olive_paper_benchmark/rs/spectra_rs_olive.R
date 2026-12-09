# Draw-wise whitened loading eigenvalues and the spectrum of a posterior plug-in matrix.
rs_spectrum <- function(f) {
    if(!is.null(f$spectrum)) return(f$spectrum)
    stopifnot(!is.null(f$eigen_store))
    ids <- as.integer(f$reported_clusters)
    P <- nrow(f$psi_mean); K <- f$settings$K
    eigen_index <- seq_len(K)
    rows <- lapply(seq_along(ids),function(i){
        g <- ids[i]
        idx <- which(f$G_store==f$data_info$posterior_mode_G & f$size_store[,g]>0)
        values <- matrix(f$eigen_store[,g,idx,drop=FALSE],nrow=K)
        n <- length(idx)
        psi <- f$psi_mean[,i]
        D <- diag(1/sqrt(psi),P)
        plug <- eigen(D %*% (f$Sigma[[i]] - diag(psi,P)) %*% D,symmetric=TRUE,only.values=TRUE)$values
        q <- f$q_store[idx,g]
        check <- apply(values,2,function(v) {
            a <- v[v>f$settings$rank_abs]
            if(!length(a)) return(0L)
            which(cumsum(a)/sum(a)>=f$settings$rank_prop)[1L]
        })
        stopifnot(all(q==check))
        data.frame(cluster=g, eigen_index=eigen_index, modal_draws=n,
                  draw_mean=rowMeans(values), draw_q025=apply(values,1,quantile,.025,names=FALSE),
                  draw_median=apply(values,1,median),draw_q975=apply(values,1,quantile,.975,names=FALSE),
                  Pr_draw_eigen_above_rank_abs=rowMeans(values>f$settings$rank_abs),
                  Pr_effective_rank_at_least_index=vapply(eigen_index,function(j) mean(q>=j),numeric(1)),
                  eigen_of_whitened_mean_signal=plug[eigen_index])
    })
    do.call(rbind,rows)
}
