# Complete Gaussian mixtures of factor analyzers for the SimFun calibration.
# The truth is deterministic. The random seed controls observations only.
candidate_truth <- function(family = "B", n_noise = 0L, row_norm = 4) {
  family <- match.arg(family, c("A", "B", "C"))
  stopifnot(length(n_noise) == 1L, is.finite(n_noise), n_noise >= 0,
            n_noise == as.integer(n_noise), length(row_norm) == 1L,
            is.finite(row_norm), row_norm > 0)
  support <- switch(family,
    A = rep(list(1:6), 3L),
    B = list(1:6, c(1:3, 7:9), c(1:3, 10:12)),
    C = list(1:6, 7:12, 13:18))
  p0 <- max(unlist(support))
  p <- p0 + as.integer(n_noise)
  j <- 0:5
  # Three equally energetic, mutually orthogonal planes on the shared six-row template.
  local <- list(cbind(rep(1, 6L), (-1)^j) / sqrt(2),
                cbind(cos(2*pi*j/6), sin(2*pi*j/6)),
                cbind(cos(4*pi*j/6), sin(4*pi*j/6)))
  local <- lapply(local, function(a) { a[abs(a) < 1e-14] <- 0; row_norm * a })
  Lambda <- lapply(seq_along(support), function(g) {
    L <- matrix(0, p, 2L)
    L[support[[g]], ] <- local[[g]]
    L
  })
  gamma <- vapply(Lambda, function(L) as.integer(rowSums(L^2) > 0), integer(p))
  list(family=family, p0=p0, p=p, G=3L, q_true=rep(2L, 3L), support=support,
       Lambda=Lambda, Sigma=lapply(Lambda, function(L) tcrossprod(L) + diag(p)),
       mu=matrix(0, p, 3L), psi=matrix(1, p, 3L), gamma_true=gamma,
       weights=rep(1/3, 3L), row_norm=row_norm)
}

candidate_sample <- function(family, data_seed, n_per_group=100L, n_noise=0L,
                             row_norm=4) {
  d <- candidate_truth(family, n_noise, row_norm)
  stopifnot(length(n_per_group) == 1L, n_per_group > 1L,
            n_per_group == as.integer(n_per_group))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(data_seed)
  z <- rep(seq_len(d$G), each=n_per_group)
  n <- length(z)
  perm <- sample.int(n)
  eta <- matrix(rnorm(n * 2L), nrow=n)
  # Additional columns draw after the whole clean sample, preserving its exact prefix.
  X <- matrix(rnorm(n * d$p), nrow=n)
  for (g in seq_len(d$G)) {
    rows <- which(z == g)
    X[rows, ] <- X[rows, , drop=FALSE] + eta[rows, , drop=FALSE] %*% t(d$Lambda[[g]])
  }
  colnames(X) <- paste0("V", seq_len(d$p))
  d$X <- X[perm, , drop=FALSE]
  d$z_true <- z[perm]
  d$data_seed <- as.integer(data_seed)
  d$n_per_group <- as.integer(n_per_group)
  d
}
