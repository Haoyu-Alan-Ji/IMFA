# Original V6 global-bridge source is NOT bundled. This is a new conditional,
# reversible augmented-target prototype (C*), not a reproduction of original V6 C.
# The random-scan transition is reversible at each beta; its powers are reversible.
# A palindromic temperature path therefore admits an exact path-space MH ratio.

phase1_indexed_logprior <- function(z, concentration, discount) {
  n <- tabulate(z, max(z))
  j <- seq_along(n)
  sum(lbeta(1 - discount + n,
            concentration + j * discount + length(z) - cumsum(n)) -
        lbeta(1 - discount, concentration + j * discount))
}

phase1_loglik_augmented <- function(X, state) {
  out <- 0
  for (g in sort(unique(state$z))) {
    ind <- which(state$z == g)
    H <- state$eta[[g]][ind, , drop = FALSE]
    fitted <- H %*% t(state$Lambda[[g]])
    residual <- sweep(X[ind, , drop = FALSE], 2, state$mu[, g], "-") - fitted
    psi <- state$psi[, g]
    out <- out - (length(ind) * (ncol(X) * log(2 * pi) + sum(log(psi))) +
                    sum(sweep(residual^2, 2, psi, "/"))) / 2
  }
  out
}

phase1_second_size <- function(z) {
  sizes <- sort(as.integer(table(z)), decreasing = TRUE)
  if (length(sizes) < 2L) 0L else sizes[2L]
}

phase1_bridge_random_scan <- function(X, state, beta, control, steps = 20L,
                                      move_probs = c(z = .4, eta = .15, mu = .15,
                                                     psi = .15, slab = .15)) {
  stopifnot(beta > 0, beta <= 1, steps >= 0L, all(move_probs >= 0),
            isTRUE(all.equal(sum(move_probs), 1, tolerance = 1e-10)))
  n <- nrow(X)
  p <- ncol(X)
  K <- control$K
  G <- control$G_max
  prefix <- if (is.null(control$bridge_prefix)) G else
    min(G, as.integer(control$bridge_prefix))
  stopifnot(prefix >= 2L)
  move_counts <- setNames(integer(length(move_probs)), names(move_probs))
  z_accepted <- 0L
  # The entries outside each eta[[g]]'s occupied rows are not part of the target.
  for (iteration in seq_len(steps)) {
    move <- sample(names(move_probs), 1L, prob = move_probs)
    move_counts[move] <- move_counts[move] + 1L
    if (move == "z") {
      i <- sample.int(n, 1L)
      g0 <- state$z[i]
      # Fixed index set, independent of the current allocation: symmetric MH.
      if (g0 > prefix) next
      g1 <- sample.int(prefix - 1L, 1L)
      if (g1 >= g0) g1 <- g1 + 1L
      e <- state$eta[[g0]][i, ]
      log_density <- function(g) {
        mu <- state$mu[, g] + drop(state$Lambda[[g]] %*% e)
        sum(dnorm(X[i, ], mean = mu, sd = sqrt(state$psi[, g]), log = TRUE))
      }
      z1 <- state$z
      z1[i] <- g1
      lr <- phase1_indexed_logprior(z1, state$pyp_concentration,
                                     state$pyp_discount) -
        phase1_indexed_logprior(state$z, state$pyp_concentration,
                               state$pyp_discount) +
        beta * (log_density(g1) - log_density(g0))
      if (is.finite(lr) && log(runif(1)) < lr) {
        state$z <- z1
        state$eta[[g1]][i, ] <- e
        z_accepted <- z_accepted + 1L
      }
    } else if (move == "eta") {
      for (g in sort(unique(state$z))) {
        ind <- which(state$z == g)
        L <- state$Lambda[[g]]
        invpsi <- 1 / state$psi[, g]
        V <- chol2inv(chol(diag(K) + beta * crossprod(L * invpsi, L)))
        Y <- sweep(X[ind, , drop = FALSE], 2, state$mu[, g], "-")
        M <- beta * Y %*% (L * invpsi) %*% V
        state$eta[[g]][ind, ] <- M +
          matrix(rnorm(length(ind) * K), length(ind), K) %*% chol(V)
      }
    } else if (move == "mu") {
      # Fixed index prefix is one conjugate Gibbs block; other indices stay fixed.
      for (g in seq_len(prefix)) {
        ind <- which(state$z == g)
        ng <- length(ind)
        precision <- 1 / control$mu_sd^2 + beta * ng / state$psi[, g]
        if (ng) {
          fitted <- state$eta[[g]][ind, , drop = FALSE] %*%
            t(state$Lambda[[g]])
          residual <- X[ind, , drop = FALSE] - fitted
          mean <- beta * colSums(residual) / state$psi[, g] / precision
        } else mean <- rep(0, p)
        state$mu[, g] <- rnorm(p, mean, sqrt(1 / precision))
      }
    } else if (move == "psi") {
      # Fixed index prefix is one inverse-Gamma Gibbs block.
      for (g in seq_len(prefix)) {
        ind <- which(state$z == g)
        ng <- length(ind)
        rate <- state$psi_rate
        if (ng) {
          fitted <- state$eta[[g]][ind, , drop = FALSE] %*%
            t(state$Lambda[[g]])
          residual <- sweep(X[ind, , drop = FALSE], 2, state$mu[, g], "-") -
            fitted
          rate <- rate + beta * colSums(residual^2) / 2
        }
        state$psi[, g] <- 1 / rgamma(p, control$a_psi + beta * ng / 2, rate)
      }
    } else if (move == "slab") {
      # One uniformly chosen (g,j) row, including empty/inactive components.
      g <- sample.int(prefix, 1L)
      j <- sample.int(p, 1L)
      ind <- which(state$z == g)
      H <- state$eta[[g]][ind, , drop = FALSE]
      act <- pmax(state$alpha[j, g] - state$threshold, 0)
      prior <- state$omega * state$sigma[g] *
        state$phi[[g]][j, ] * state$tau[[g]]
      precision <- diag(prior, K)
      if (length(ind) && act > 0) {
        y <- X[ind, j] - state$mu[j, g]
        precision <- precision + beta * act^2 * crossprod(H) / state$psi[j, g]
        location <- beta * act * drop(crossprod(H, y)) / state$psi[j, g]
      } else location <- rep(0, K)
      cholp <- chol(precision)
      cov <- chol2inv(cholp)
      b <- drop(cov %*% location) + drop(backsolve(cholp, rnorm(K)))
      state$slab[[g]][j, ] <- b
      state$Lambda[[g]][j, ] <- act * b
    } else stop("Unknown bridge move")
  }
  list(state = state, move_counts = move_counts, z_accepted = z_accepted)
}

phase1_bridge_move <- function(X, state, control, beta_min = 0.25,
                               levels = 6L, steps_per_level = 50L,
                               move_probs = c(z = .4, eta = .15, mu = .15,
                                              psi = .15, slab = .15)) {
  stopifnot(beta_min > 0, beta_min <= 1, levels >= 1L,
            steps_per_level >= 1L)
  down <- seq(1, beta_min, length.out = levels + 1L)[-1L]
  # Palindrome is essential: reverse path uses the same stochastic proposal law.
  beta_path <- c(down, rev(down))
  stopifnot(identical(beta_path, rev(beta_path)))
  current_ll <- phase1_loglik_augmented(X, state)
  candidate <- state
  logll <- c(current_ll, rep(NA_real_, length(beta_path)))
  z_acc <- 0L
  for (t in seq_along(beta_path)) {
    run <- phase1_bridge_random_scan(X, candidate, beta_path[t], control,
                                      steps = steps_per_level,
                                      move_probs = move_probs)
    candidate <- run$state
    z_acc <- z_acc + run$z_accepted
    logll[t + 1L] <- phase1_loglik_augmented(X, candidate)
  }
  # Reversible K_beta at every level. Prior and normalizers cancel in this
  # exact *path-space* MH correction; no approximation to the cold posterior.
  lr <- -logll[1L] + logll[length(logll)] +
    sum(beta_path * (logll[-length(logll)] - logll[-1L]))
  accepted <- is.finite(lr) && log(runif(1)) < lr
  list(state = if (accepted) candidate else state,
       diagnostics = list(accepted = accepted, log_ratio = lr,
                          start_G = length(unique(state$z)),
                          proposed_G = length(unique(candidate$z)),
                          end_G = if (accepted) length(unique(candidate$z))
                                  else length(unique(state$z)),
                          start_second = phase1_second_size(state$z),
                          proposed_second = phase1_second_size(candidate$z),
                          end_second = if (accepted) phase1_second_size(candidate$z)
                                       else phase1_second_size(state$z),
                          z_updates_accepted_on_path = z_acc,
                          min_beta = min(beta_path),
                          max_loglik = max(logll), min_loglik = min(logll)))
}

# Materialize currently unoccupied atoms from their exact conditional base prior.
# In the original slice sampler, atoms beyond its finite current prefix are not
# kept at the current shared-hyperparameter prior. Re-materialization is needed
# before PT swaps or a bridge move is allowed to visit previously empty labels.
# It is a Gibbs draw on the expanded (otherwise unused) empty-atom state.
phase1_refresh_empty_atoms <- function(state, control, prefix = control$G_max) {
  G <- min(as.integer(prefix), control$G_max)
  P <- nrow(state$mu)
  K <- control$K
  counts <- tabulate(state$z, control$G_max)
  rate_psi <- state$psi_rate
  tail_delta <- control$log_tail_delta
  for (g in which(counts[seq_len(G)] == 0L)) {
    state$mu[, g] <- rnorm(P, 0, control$mu_sd)
    state$psi[, g] <- 1 / rgamma(P, control$a_psi, rate_psi)
    state$alpha[, g] <- rnorm(P)
    state$sigma[g] <- rgamma(1L, control$rho1, control$rho2)
    state$delta[[g]] <- c(
      rgamma(1L, control$alpha1, control$beta1),
      qgamma(log(runif(K - 1L)) + tail_delta,
             control$alpha2, rate = control$beta2,
             lower.tail = FALSE, log.p = TRUE))
    state$tau[[g]] <- cumprod(state$delta[[g]])
    state$phi[[g]] <- matrix(rgamma(P * K, control$nu1, control$nu2), P, K)
    precision <- state$phi[[g]] * matrix(
      rep(state$omega * state$sigma[g] * state$tau[[g]], each = P), P, K)
    state$slab[[g]] <- matrix(rnorm(P * K), P, K) / sqrt(precision)
    state$Lambda[[g]] <- state$slab[[g]] *
      pmax(state$alpha[, g] - state$threshold, 0)
  }
  state
}
