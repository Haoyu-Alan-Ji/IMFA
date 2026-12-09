# Simulate mixtures of factor analyzers with cluster-specific loading-row supports.

simfun_study <- function(n = 50, p = 60, q = c(2, 3, 4), active = 5,
                         loadings = c(2, 4, 6), psi = 1,
                         equal_energy = FALSE, seed = 200) {
  set.seed(seed)
  G <- length(q)
  if (length(n) == 1L) n <- rep(n, G)
  if (!is.list(active)) active <- rep(list(seq_len(active)), G)
  stopifnot(length(n) == G, length(active) == G, length(loadings) == G,
            all(n > 1), all(q >= 1), all(q <= p), psi > 0,
            all(vapply(active, function(a) length(a) > 0 &&
              length(unique(a)) == length(a) && all(a >= 1 & a <= p), logical(1))))

  Xg <- eta <- eps <- Lambda <- Sigma <- allocation <- vector("list", G)
  gamma_true <- matrix(0L, p, G)
  for (g in seq_len(G)) {
    s <- length(active[[g]])
    scale <- if (equal_energy) sqrt(5 / s) else 1
    L <- matrix(0, p, q[g])
    A <- matrix(0, s, q[g])
    for (j in seq_len(s)) {
      main <- 1L + (j - 1L) %% q[g]
      rest <- setdiff(seq_len(q[g]), main)
      if (length(rest)) rest <- rest[sample.int(length(rest))]
      order <- c(main, rest)
      left <- (loadings[g] * scale)^2
      share <- numeric(q[g])
      if (q[g] == 1L) {
        share[main] <- left
      } else {
        for (k in seq_len(q[g] - 1L)) {
          part <- sample(60:70, 1) / 100
          share[order[k]] <- left * part
          left <- left - share[order[k]]
        }
        share[order[q[g]]] <- left
      }
      A[j, ] <- sqrt(share)
      if (length(rest)) {
        A[j, rest] <- A[j, rest] * sample(c(-1, 1), length(rest), replace = TRUE)
      }
    }
    L[active[[g]], ] <- A
    gamma_true[active[[g]], g] <- 1L
    eta[[g]] <- matrix(rnorm(n[g] * q[g]), n[g], q[g])
    eps[[g]] <- matrix(rnorm(n[g] * p, sd = sqrt(psi)), n[g], p)
    Xg[[g]] <- eta[[g]] %*% t(L) + eps[[g]]
    Lambda[[g]] <- L
    Sigma[[g]] <- tcrossprod(L) + diag(psi, p)
    allocation[[g]] <- A^2 / rowSums(A^2)
  }

  permutation <- sample.int(sum(n))
  X <- do.call(rbind, Xg)[permutation, , drop = FALSE]
  z <- rep(seq_len(G), times = n)[permutation]
  colnames(X) <- paste0("V", seq_len(p))
  covariance_distance <- outer(seq_len(G), seq_len(G), Vectorize(function(g, h) {
    sqrt(sum((Sigma[[g]] - Sigma[[h]])^2))
  }))
  list(X = X, z_true = z, X_cluster = Xg, eta = eta, noise = eps,
       Lambda = Lambda, Sigma = Sigma, allocation = allocation,
       gamma_true = gamma_true, q = q, n = n, p = p, G = G,
       active = active, loadings = loadings, psi = psi,
       covariance_distance = covariance_distance, seed = seed)
}

# Historical simfun() arguments/defaults, delegated to the single simfun_study() DGP.
# simfun() retains an integer vector $active; simfun_study() uses cluster-specific lists.
simfun <- function(n = 50, p = 60, q = c(2, 2, 3), active = 5,
                   loadings = c(2, 3, 4), psi = 1, seed = 200) {
  out <- simfun_study(n = n, p = p, q = q, active = active,
                      loadings = loadings, psi = psi, seed = seed)
  if (length(active) == 1L && !is.list(active)) out$active <- seq_len(active)
  out$n <- n
  out
}
