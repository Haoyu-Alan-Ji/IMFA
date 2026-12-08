# RS-IMIFA: two alternative, non-tempered MCMC kernels.
# Load AFTER original/rs_imifa_mcmc.R, BEFORE calling group_sparse_imifa().
# The bulk of the backend below is retained from the user's original sampler.
# No checkpoint, RDS, global parameter pooling, or modified priors.
# (1) loading_ess: integrals over eta for one cluster-wide slab ESS step.
# (2) collapsed_alloc: exact mu+slab integration in each allocation MH ratio,
#     followed by conditional restoration of mu, slab and eta.
# Caution: mathematical identity tests are supplied, but run R smoke tests
# before long production chains. The two modes are alternatives, not a combined kernel.

# Alternative posterior kernels for the user's original RS-IMIFA implementation.
# These helpers are called from an otherwise unchanged copy of rs_imifa_mcmc.R.
# Require only base R and the original ESS.Gibbs() definition.

rs2_refresh_eta <- function(Xg, mu, psi, Lambda) {
  K <- ncol(Lambda)
  n <- nrow(Xg)
  if (n == 0L) return(matrix(numeric(), 0L, K))
  V <- chol2inv(chol(diag(K) + crossprod(Lambda / psi, Lambda)))
  M <- sweep(Xg, 2L, mu, '-') %*% (Lambda / psi) %*% V
  M + matrix(rnorm(n * K), n, K) %*% chol(V)
}

# Log p(X_g | slab, alpha, mu, psi), exactly integrating factor scores H_g.
# Only active rows matter for this ESS step: inactive likelihood is constant in slab.
rs2_loading_loglik <- function(Y, L, psi) {
  if (ncol(Y) == 0L) return(0)
  K <- ncol(L)
  DY <- sweep(Y, 2L, psi, '/')
  C <- diag(K) + crossprod(L, sweep(L, 1L, psi, '/'))
  R <- chol(C)
  U <- DY %*% L
  quad <- sum(Y * DY) - sum((U %*% chol2inv(R)) * U)
  -0.5 * (nrow(Y) * (sum(log(psi)) + 2 * sum(log(diag(R)))) + quad)
}

# Whole-cluster, Gaussian-prior block ESS on the ACTIVE slab entries.
# The original Group-ReLU activations and MGP precisions are unchanged.
rs2_loading_block_ess <- function(Xg, mu, psi, alpha, threshold,
                                  slab, phi, tau, sigma, omega, ess_sampler) {
  rows <- which(alpha > threshold)
  if (!length(rows)) return(list(slab = slab, changed = FALSE))
  K <- ncol(slab)
  a <- alpha[rows] - threshold
  prec <- omega * sigma * sweep(phi[rows, , drop = FALSE], 2L, tau, '*')
  prior_sd <- 1 / sqrt(prec)
  Y <- sweep(Xg[, rows, drop = FALSE], 2L, mu[rows], '-')
  psi_a <- psi[rows]
  old_u <- slab[rows, , drop = FALSE] / prior_sd
  loglik <- function(u) {
    b <- matrix(u, nrow = length(rows), ncol = K) * prior_sd
    L <- sweep(b, 1L, a, '*')
    rs2_loading_loglik(Y, L, psi_a)
  }
  new_u <- ess_sampler(as.numeric(old_u), loglik, sd = 1, max_steps = 300L)
  slab[rows, ] <- matrix(new_u, nrow = length(rows), ncol = K) * prior_sd
  list(slab = slab, changed = any(abs(new_u - as.numeric(old_u)) > 1e-10))
}

# Sufficient statistics for one component conditional on a shared global H_i.
rs2_stats <- function(Xg, Hg) {
  p <- ncol(Xg)
  K <- ncol(Hg)
  list(
    n = nrow(Xg),
    h = if (nrow(Hg)) colSums(Hg) else numeric(K),
    hh = if (nrow(Hg)) crossprod(Hg) else matrix(0, K, K),
    x = if (nrow(Xg)) colSums(Xg) else numeric(p),
    hx = if (nrow(Xg)) crossprod(Hg, Xg) else matrix(0, K, p)
  )
}

rs2_stats_update <- function(st, x, h, sign) {
  st$n <- st$n + sign
  st$h <- st$h + sign * h
  st$hh <- st$hh + sign * tcrossprod(h)
  st$x <- st$x + sign * x
  st$hx <- st$hx + sign * outer(h, x)
  st
}

# One-observation predictive density after integrating BOTH mu_jg and b_jg.
# Fixed: H_i, psi_g, gate_g, MGP precisions. No approximation or shared sparsity.
rs2_collapsed_predictive <- function(x, h, st, psi, alpha, threshold,
                                     phi, tau, sigma, omega, mu_sd) {
  K <- length(h)
  active <- which(alpha > threshold)
  inactive <- which(alpha <= threshold)
  out <- 0
  if (length(inactive)) {
    vmu <- 1 / (mu_sd^(-2) + st$n / psi[inactive])
    pred_mean <- vmu * st$x[inactive] / psi[inactive]
    pred_var <- psi[inactive] + vmu
    out <- sum(dnorm(x[inactive], pred_mean, sqrt(pred_var), log = TRUE))
  }
  if (length(active)) {
    q <- rbind(c(st$n, st$h), cbind(st$h, st$hh))
    sx <- rbind(st$x, st$hx)
    for (j in active) {
      a <- alpha[j] - threshold
      scale <- c(1, rep(a, K))
      dprec <- c(mu_sd^(-2), omega * sigma * phi[j, ] * tau)
      A <- diag(dprec, K + 1L) + q * outer(scale, scale) / psi[j]
      rhs <- scale * sx[, j] / psi[j]
      R <- chol(A)
      mean_coef <- backsolve(R, forwardsolve(t(R), rhs))
      tnew <- scale * c(1, h)
      pred_mean <- sum(tnew * mean_coef)
      pred_var <- psi[j] + sum(forwardsolve(t(R), tnew)^2)
      out <- out + dnorm(x[j], pred_mean, sqrt(pred_var), log = TRUE)
    }
  }
  out
}

# Draw mu and full slab from their joint Gaussian conditional given H and z.
# Necessary immediately after the partially-collapsed allocation sweep.
rs2_restore_coefficients <- function(X, H, z, G_active, mu, slab, Lambda,
                                     eta, alpha, threshold, phi, tau,
                                     psi, sigma, omega, mu_sd) {
  P <- ncol(X)
  K <- ncol(H)
  for (g in seq_len(G_active)) {
    ii <- which(z == g)
    if (!length(ii)) {
      # Empty atoms: the full conditional is precisely their own base prior.
      mu[, g] <- rnorm(P, 0, mu_sd)
      prec <- omega * sigma[g] * sweep(phi[[g]], 2L, tau[[g]], '*')
      slab[[g]] <- matrix(rnorm(P * K), P, K) / sqrt(prec)
      Lambda[[g]] <- sweep(slab[[g]], 1L,
                           pmax(alpha[, g] - threshold, 0), '*')
      next
    }
    st <- rs2_stats(X[ii, , drop = FALSE], H[ii, , drop = FALSE])
    active <- which(alpha[, g] > threshold)
    inactive <- which(alpha[, g] <= threshold)
    if (length(inactive)) {
      vmu <- 1 / (mu_sd^(-2) + st$n / psi[inactive, g])
      mmu <- vmu * st$x[inactive] / psi[inactive, g]
      mu[inactive, g] <- rnorm(length(inactive), mmu, sqrt(vmu))
      prec <- omega * sigma[g] * sweep(
        phi[[g]][inactive, , drop = FALSE], 2L, tau[[g]], '*')
      slab[[g]][inactive, ] <- matrix(
        rnorm(length(inactive) * K), length(inactive), K) / sqrt(prec)
    }
    if (length(active)) {
      q <- rbind(c(st$n, st$h), cbind(st$h, st$hh))
      sx <- rbind(st$x, st$hx)
      for (j in active) {
        a <- alpha[j, g] - threshold
        prec_b <- omega * sigma[g] * phi[[g]][j, ] * tau[[g]]
        scale <- c(1, rep(a, K))
        dprec <- c(mu_sd^(-2), prec_b)
        A <- diag(dprec, K + 1L) + q * outer(scale, scale) / psi[j, g]
        rhs <- scale * sx[, j] / psi[j, g]
        R <- chol(A)
        m <- backsolve(R, forwardsolve(t(R), rhs))
        val <- m + backsolve(R, rnorm(K + 1L))
        mu[j, g] <- val[1L]
        slab[[g]][j, ] <- val[-1L]
      }
    }
    Lambda[[g]] <- sweep(slab[[g]], 1L, pmax(alpha[, g] - threshold, 0), '*')
    eta[[g]][ii, ] <- rs2_refresh_eta(
      X[ii, , drop = FALSE], mu[, g], psi[, g], Lambda[[g]])
  }
  list(mu = mu, slab = slab, Lambda = Lambda, eta = eta)
}

# Exact MH-on-collapsed-z given a fixed global score matrix H.
# q(g) depends only on z_-i (after removing observation i), hence forward
# and reverse proposal probabilities are both computed from the same q.
# After all passes, mu/b are restored, then H is refreshed conditional on them.
rs2_collapsed_allocation <- function(X, z, eta, u_slice, xi, log_mix,
                                     G_active, mu, slab, Lambda, alpha,
                                     threshold, phi, tau, psi, sigma,
                                     omega, mu_sd, passes = 1L) {
  N <- nrow(X)
  K <- ncol(Lambda[[1L]])
  H <- matrix(0, N, K)
  for (g in sort(unique(z))) {
    ii <- which(z == g)
    H[ii, ] <- eta[[g]][ii, , drop = FALSE]
  }
  stats <- lapply(seq_len(G_active), function(g) {
    ii <- which(z == g)
    rs2_stats(X[ii, , drop = FALSE], H[ii, , drop = FALSE])
  })
  proposed <- accepted <- 0L
  for (pass in seq_len(passes)) for (i in sample.int(N)) {
    old <- z[i]
    x <- X[i, ]
    h <- H[i, ]
    stats[[old]] <- rs2_stats_update(stats[[old]], x, h, -1L)
    eligible <- which(u_slice[i] < xi[seq_len(G_active)])
    chosen <- old
    if (length(eligible) > 1L) {
      sz <- vapply(stats[eligible], function(s) s$n, numeric(1))
      weights <- sqrt(sz + 1)
      q <- 0.2 / length(eligible) + 0.8 * weights / sum(weights)
      candidate <- sample(eligible, 1L, prob = q)
      if (candidate != old) {
        proposed <- proposed + 1L
        lp_old <- rs2_collapsed_predictive(
          x, h, stats[[old]], psi[, old], alpha[, old], threshold,
          phi[[old]], tau[[old]], sigma[old], omega, mu_sd)
        lp_new <- rs2_collapsed_predictive(
          x, h, stats[[candidate]], psi[, candidate], alpha[, candidate],
          threshold, phi[[candidate]], tau[[candidate]], sigma[candidate],
          omega, mu_sd)
        old_ix <- match(old, eligible)
        new_ix <- match(candidate, eligible)
        log_ratio <- lp_new - lp_old +
          log_mix[candidate] - log(xi[candidate]) -
          log_mix[old] + log(xi[old]) +
          log(q[old_ix]) - log(q[new_ix])
        if (is.finite(log_ratio) && log(runif(1)) < log_ratio) {
          chosen <- candidate
          accepted <- accepted + 1L
        }
      }
    }
    z[i] <- chosen
    stats[[chosen]] <- rs2_stats_update(stats[[chosen]], x, h, 1L)
  }
  restored <- rs2_restore_coefficients(
    X, H, z, G_active, mu, slab, Lambda, eta, alpha, threshold,
    phi, tau, psi, sigma, omega, mu_sd)
  c(list(z = z, proposed = proposed, accepted = accepted), restored)
}

# Deterministic identity: low-rank factor marginal = dense MVN likelihood.
rs2_check_loading_identity <- function(tol = 1e-8) {
  set.seed(72)
  n <- 5L; p <- 4L; K <- 2L
  Y <- matrix(rnorm(n * p), n, p)
  L <- matrix(rnorm(p * K), p, K)
  psi <- runif(p, 0.4, 2.0)
  low <- rs2_loading_loglik(Y, L, psi)
  R <- chol(tcrossprod(L) + diag(psi, p))
  W <- forwardsolve(t(R), t(Y))
  dense <- -0.5 * (n * 2 * sum(log(diag(R))) + sum(W^2))
  stopifnot(isTRUE(all.equal(low, dense, tolerance = tol)))
  invisible(c(low_rank = low, dense = dense))
}

# Deterministic numeric identity: predictive = integrated joint ratio.
# Runs with base R only. It does NOT replace an end-to-end MCMC smoke test.
rs2_check_gaussian_identity <- function(tol = 1e-8) {
  set.seed(71)
  n <- 4L; K <- 2L; p <- 3L
  H <- matrix(rnorm(n * K), n, K)
  X <- matrix(rnorm(n * p), n, p)
  h <- rnorm(K); x <- rnorm(p)
  st <- rs2_stats(X, H)
  psi <- c(0.8, 1.1, 0.6)
  alpha <- c(1.8, -0.2, 1.5); threshold <- 1.0
  phi <- matrix(runif(p * K, 0.7, 2.0), p, K)
  tau <- c(1.3, 2.7); sigma <- 1.4; omega <- 1.1; mu_sd <- 0.9
  pred <- rs2_collapsed_predictive(x, h, st, psi, alpha, threshold,
                                   phi, tau, sigma, omega, mu_sd)
  joint <- function(X, H) {
    out <- 0
    for (j in seq_len(p)) {
      a <- max(alpha[j] - threshold, 0)
      T <- cbind(1, a * H)
      v <- c(mu_sd^2, 1 / (omega * sigma * phi[j, ] * tau))
      C <- psi[j] * diag(nrow(X)) + sweep(T, 2L, sqrt(v), '*') %*%
        t(sweep(T, 2L, sqrt(v), '*'))
      R <- chol(C)
      y <- X[, j]
      wy <- forwardsolve(t(R), y)
      out <- out - 0.5 * (length(y) * log(2 * pi) +
                            2 * sum(log(diag(R))) + sum(wy^2))
    }
    out
  }
  delta <- joint(rbind(X, x), rbind(H, h)) - joint(X, H)
  stopifnot(isTRUE(all.equal(pred, delta, tolerance = tol)))
  invisible(c(predictive = pred, joint_ratio = delta))
}


# Original sampler with two isolated substitution points.
# RS-IMIFA sampling backend. Source before group_sparse_imifa.R.
# Contract:
#   backend(X, state, control, ess_sampler) -> list(state, draws, diagnostics)
# A replacement backend must preserve the same named output fields.
# The sampler here is the unchanged second-round PYP/Group-ReLU/MGP sweep.
# Only calls to ESS.Gibbs are routed through the ess_sampler argument.

ESS.Gibbs <- function(b, loglik, sd = 1, max_steps = 300L) {
  slice <- loglik(b) + log(runif(1))
  angle <- runif(1, 0, 2 * pi)
  lower <- angle - 2 * pi
  upper <- angle
  direction <- rnorm(length(b), sd = sd)

  for (step in seq_len(max_steps)) {
    proposal <- b * cos(angle) + direction * sin(angle)
    if (loglik(proposal) > slice) return(proposal)
    if (angle < 0) lower <- angle else upper <- angle
    angle <- runif(1, lower, upper)
  }

  b
}


rs_imifa_mcmc_two_methods <- function(X, state, control,
                                      ess_sampler = ESS.Gibbs,
                                      method = "loading_ess",
                                      collapsed_passes = 1L) {
  stopifnot(method %in% c("loading_ess", "collapsed_alloc"),
            collapsed_passes >= 1L)

  stopifnot(is.function(ess_sampler))
  N <- nrow(X)
  P <- ncol(X)
  K <- control$K
  G_max <- control$G_max
  n_iter <- control$n_iter
  keep <- control$keep
  B <- control$B
  learn_alpha <- control$learn_alpha
  alpha_hyper <- control$alpha_hyper
  learn_discount <- control$learn_discount
  d_hyper <- control$d_hyper
  kappa <- control$kappa
  slice_rho <- control$slice_rho
  diagnostic <- control$diagnostic
  nu1 <- control$nu1
  nu2 <- control$nu2
  alpha1 <- control$alpha1
  beta1 <- control$beta1
  alpha2 <- control$alpha2
  beta2 <- control$beta2
  rho1 <- control$rho1
  rho2 <- control$rho2
  omega1 <- control$omega1
  omega2 <- control$omega2
  a_psi <- control$a_psi
  bpsi_shape <- control$bpsi_shape
  bpsi_rate <- control$bpsi_rate
  mu_sd <- control$mu_sd
  threshold_mean <- control$threshold_mean
  threshold_sd <- control$threshold_sd
  rank_prop <- control$rank_prop
  rank_abs <- control$rank_abs
  split_merge <- control$split_merge
  split_attempts <- control$split_attempts
  split_scale <- control$split_scale
  split_gate_floor <- control$split_gate_floor
  split_direction_probability <- control$split_direction_probability
  split_loading_proposal <- control$split_loading_proposal
  split_refine <- control$split_refine
  label_moves <- control$label_moves
  empty_label_moves <- control$empty_label_moves
  verbose <- control$verbose
  xi <- control$xi
  log_tail_delta <- control$log_tail_delta
  birth_features <- control$birth_features
  z <- state$z
  mu <- state$mu
  psi <- state$psi
  psi_rate <- state$psi_rate
  threshold_z <- state$threshold_z
  threshold <- state$threshold
  alpha <- state$alpha
  omega <- state$omega
  sigma <- state$sigma
  slab <- state$slab
  phi <- state$phi
  delta <- state$delta
  tau <- state$tau
  Lambda <- state$Lambda
  eta <- state$eta
  pyp_concentration <- state$pyp_concentration
  pyp_discount <- state$pyp_discount

  z_store <- matrix(0L, B, N)
  row_store <- array(NA, c(P, G_max, B))
  norm_store <- array(NA_real_, c(P, G_max, B))
  q_store <- matrix(NA_integer_, B, G_max)
  eig_store <- array(NA_real_, c(K, G_max, B))
  psi_store <- array(NA_real_, c(P, G_max, B))
  mu_store <- array(NA_real_, c(P, G_max, B))
  tau_store <- array(NA_real_, c(K, G_max, B))
  sigma_store <- matrix(NA_real_, B, G_max)
  mix_store <- stick_store <- matrix(0, B, G_max)
  slice_store <- integer(B)
  slice_min_store <- tail_mass_store <- numeric(B)
  omega_store <- threshold_store <- numeric(B)
  alpha_pyp_store <- discount_store <- numeric(B)
  move_accept <- alpha_accept <- discount_accept <- integer(n_iter)
  cap_hits <- logical(n_iter)
  covariance_draws <- vector("list", B)
  save <- 0L
  if (learn_discount && kappa == 1) pyp_discount <- 0
  if (learn_discount && kappa == 0 && pyp_discount == 0) pyp_discount <- 0.1

  component_id <- integer(G_max)
  initial_labels <- sort(unique(z))
  component_id[initial_labels] <- seq_along(initial_labels)
  birth_events <- data.frame(id = seq_along(initial_labels), source = "initial",
    born = 0L, death = NA_integer_, initial_size = as.integer(table(z)),
    max_size = as.integer(table(z)))
  iteration_diagnostics <- data.frame(iteration = seq_len(n_iter),
    G_before = 0L, G_after_slice = 0L, G_after = 0L, slice_prefix = 0L,
    empty_candidates = 0L, empty_favoured_fraction = 0, empty_loglik_gap = NA_real_,
    slice_births = 0L, split_attempts = 0L, split_accepted = 0L,
    merge_attempts = 0L, merge_accepted = 0L, split_log_ratio = NA_real_,
    merge_log_ratio = NA_real_, loading_ess_changes = 0L,
    collapsed_proposed = 0L, collapsed_accepted = 0L)
  state_prefix_store <- integer(B)
  split_diagnostics <- list()
  best_split_proposal <- NULL

  for (iter in seq_len(n_iter)) {
    # The independent slice first determines the finite prefix needed now.
    # Draw only those PYP sticks; G_max bounds an infinite tail, not a
    # full set of components sampled at every sweep.
    nn <- tabulate(z, G_max)
    # Integrate the sticks at their CURRENT indices, including empty gaps.
    # The EPPF alone is not the conditional density of indexed allocations.
    occupied_prefix <- seq_len(max(z))
    n_prefix <- nn[occupied_prefix]
    n_after <- N - cumsum(nn)[occupied_prefix]
    a <- pyp_concentration
    d <- pyp_discount
    current_partition <- sum(
      lbeta(1 - d + n_prefix, a + occupied_prefix * d + n_after) -
        lbeta(1 - d, a + occupied_prefix * d)
    )
    if (learn_alpha) {
      candidate_alpha <- a * exp(rnorm(1, 0, 0.35))
      proposed_partition <- sum(
        lbeta(1 - d + n_prefix, candidate_alpha + occupied_prefix * d + n_after) -
          lbeta(1 - d, candidate_alpha + occupied_prefix * d)
      )
      log_ratio <- proposed_partition - current_partition +
        dgamma(candidate_alpha, alpha_hyper[1], alpha_hyper[2], log = TRUE) -
        dgamma(a, alpha_hyper[1], alpha_hyper[2], log = TRUE) +
        log(candidate_alpha / a)
      if (log(runif(1)) < log_ratio) {
        pyp_concentration <- a <- candidate_alpha
        current_partition <- proposed_partition
        alpha_accept[iter] <- 1L
      }
    }
    if (learn_discount && kappa < 1) {
      candidate_d <- if (runif(1) < kappa) 0 else
        rbeta(1, d_hyper[1], d_hyper[2])
      proposed_partition <- sum(
        lbeta(1 - candidate_d + n_prefix,
              a + occupied_prefix * candidate_d + n_after) -
          lbeta(1 - candidate_d, a + occupied_prefix * candidate_d)
      )
      # The proposal is the discount prior, so its density cancels the prior.
      if (log(runif(1)) < proposed_partition - current_partition) {
        pyp_discount <- candidate_d
        discount_accept[iter] <- 1L
      }
    }
    u_slice <- runif(N, 0, xi[z])
    G_active <- min(G_max, sum(min(u_slice) < xi))
    cap_hits[iter] <- log(min(u_slice)) < log1p(-slice_rho) + G_max * log(slice_rho)
    # Beta via augmented Gamma draws: retain both logs even when exp(log_v)=1.
    va <- 1 - pyp_discount + nn[seq_len(G_active)]
    vb <- pyp_concentration + seq_len(G_active) * pyp_discount +
      N - cumsum(nn)[seq_len(G_active)]
    lg1 <- log(rgamma(G_active, va + (va < 1))) -
      rexp(G_active) / va * (va < 1)
    lg2 <- log(rgamma(G_active, vb + (vb < 1))) -
      rexp(G_active) / vb * (vb < 1)
    normalizer <- pmax(lg1, lg2) + log1p(exp(-abs(lg1 - lg2)))
    log_v <- rep(-Inf, G_max)
    log_1mv <- numeric(G_max)
    log_v[seq_len(G_active)] <- lg1 - normalizer
    log_1mv[seq_len(G_active)] <- lg2 - normalizer
    log_mix <- log_v + c(0, cumsum(log_1mv[-G_max]))
    stick <- exp(log_v)
    mix <- exp(log_mix)
    iteration_diagnostics$G_before[iter] <- sum(nn > 0)
    iteration_diagnostics$slice_prefix[iter] <- G_active
    iteration_diagnostics$empty_candidates[iter] <- sum(nn[seq_len(G_active)] == 0)

    # Occupied components retain the original within-cluster Gibbs updates.
    # Empty slice proposals are redrawn from the same hierarchical base prior.
    for (g in seq_len(G_active)) {
      ind <- which(z == g)
      ng <- length(ind)
      if (!ng) next

      C <- diag(K) + crossprod(Lambda[[g]] / psi[, g], Lambda[[g]])
      V <- chol2inv(chol(C))
      centered <- sweep(X[ind, , drop = FALSE], 2, mu[, g], "-")
      M <- centered %*% (Lambda[[g]] / psi[, g]) %*% V
      eta[[g]][ind, ] <- M + matrix(rnorm(ng * K), ng, K) %*% chol(V)
      H <- eta[[g]][ind, , drop = FALSE]
      HtH <- crossprod(H)

      for (j in seq_len(P)) {
        y <- X[ind, j] - mu[j, g]
        prior <- omega * sigma[g] * phi[[g]][j, ] * tau[[g]]
        Hty <- crossprod(H, y)

        loglik_alpha <- function(value) {
          activation <- pmax(value - threshold, 0)
          R <- chol(diag(prior, K) + activation^2 * HtH / psi[j, g])
          quad <- sum(y^2) / psi[j, g] - activation^2 / psi[j, g]^2 *
            drop(crossprod(Hty, chol2inv(R) %*% Hty))
          logdet <- ng * log(psi[j, g]) + 2 * sum(log(diag(R))) -
            sum(log(prior))
          -(logdet + quad) / 2
        }
        alpha[j, g] <- ess_sampler(
          alpha[j, g], loglik_alpha, max_steps = 200L
        )
        activation <- pmax(alpha[j, g] - threshold, 0)
        R <- chol(diag(prior, K) + activation^2 * HtH / psi[j, g])
        mean_b <- chol2inv(R) %*% (activation * Hty / psi[j, g])
        slab[[g]][j, ] <- as.numeric(mean_b + backsolve(R, rnorm(K)))
        Lambda[[g]][j, ] <- activation * slab[[g]][j, ]
      }

      if (method == "loading_ess") {
        # Partially collapsed step: ESS on b|X with eta integrated out;
        # immediately restore eta|b,X before any subsequent conditional update.
        block <- rs2_loading_block_ess(
          X[ind, , drop = FALSE], mu[, g], psi[, g], alpha[, g],
          threshold, slab[[g]], phi[[g]], tau[[g]], sigma[g], omega,
          ess_sampler)
        slab[[g]] <- block$slab
        Lambda[[g]] <- sweep(slab[[g]], 1L,
                             pmax(alpha[, g] - threshold, 0), '*')
        if (block$changed)
          iteration_diagnostics$loading_ess_changes[iter] <-
            iteration_diagnostics$loading_ess_changes[iter] + 1L
        eta[[g]][ind, ] <- rs2_refresh_eta(
          X[ind, , drop = FALSE], mu[, g], psi[, g], Lambda[[g]])
        H <- eta[[g]][ind, , drop = FALSE]
      }

      active_rows <- alpha[, g] > threshold
      m <- sum(active_rows)

      phi[[g]] <- matrix(rgamma(P * K, nu1, nu2), P, K)
      if (m > 0L) {
        rate_phi <- nu2 + 0.5 * omega * sigma[g] *
          slab[[g]][active_rows, , drop = FALSE]^2 *
          matrix(rep(tau[[g]], each = m), m, K)
        phi[[g]][active_rows, ] <- matrix(
          rgamma(m * K, nu1 + 0.5, rate_phi), m, K
        )
      }

      for (h in seq_len(K)) {
        tau[[g]] <- cumprod(delta[[g]])
        columns <- h:K
        shape <- if (h == 1L) alpha1 else alpha2
        rate <- if (h == 1L) beta1 else beta2

        if (m > 0L) {
          energy <- colSums(
            phi[[g]][active_rows, columns, drop = FALSE] *
              slab[[g]][active_rows, columns, drop = FALSE]^2
          )
          rate <- rate + 0.5 * omega * sigma[g] * sum(
            tau[[g]][columns] / delta[[g]][h] * energy
          )
        }

        shape <- shape + m * length(columns) / 2
        if (h == 1L) {
          delta[[g]][h] <- rgamma(1, shape, rate)
        } else {
          log_tail <- pgamma(
            1, shape, rate = rate, lower.tail = FALSE, log.p = TRUE
          )
          delta[[g]][h] <- qgamma(
            log(runif(1)) + log_tail,
            shape, rate = rate, lower.tail = FALSE, log.p = TRUE
          )
        }
      }

      tau[[g]] <- cumprod(delta[[g]])
      energy <- if (m > 0L) {
        sum(
          phi[[g]][active_rows, , drop = FALSE] *
            slab[[g]][active_rows, , drop = FALSE]^2 *
            matrix(rep(tau[[g]], each = m), m, K)
        )
      } else 0
      sigma[g] <- rgamma(
        1, rho1 + m * K / 2, rho2 + 0.5 * omega * energy
      )

      if (m < P) {
        precision <- phi[[g]][!active_rows, , drop = FALSE] *
          matrix(rep(omega * sigma[g] * tau[[g]], each = P - m), P - m, K)
        slab[[g]][!active_rows, ] <-
          matrix(rnorm((P - m) * K), P - m, K) / sqrt(precision)
        Lambda[[g]][!active_rows, ] <- 0
      }

      fitted <- H %*% t(Lambda[[g]])
      residual <- X[ind, , drop = FALSE] - fitted
      precision_mu <- ng / psi[, g] + 1 / mu_sd^2
      mean_mu <- colSums(residual) / psi[, g] / precision_mu
      mu[, g] <- rnorm(P, mean_mu, sqrt(1 / precision_mu))

      residual <- sweep(X[ind, , drop = FALSE], 2, mu[, g], "-") - fitted
      psi[, g] <- 1 / rgamma(
        P, a_psi + ng / 2, psi_rate + colSums(residual^2) / 2
      )
    }

    occupied <- which(nn > 0)
    psi_rate <- rgamma(
      P, bpsi_shape + length(occupied) * a_psi,
      bpsi_rate + rowSums(1 / psi[, occupied, drop = FALSE])
    )

    omega_shape <- omega1
    omega_rate <- omega2
    for (g in occupied) {
      active_rows <- alpha[, g] > threshold
      m <- sum(active_rows)
      if (!m) next

      energy <- sum(
        phi[[g]][active_rows, , drop = FALSE] *
          slab[[g]][active_rows, , drop = FALSE]^2 *
          matrix(rep(tau[[g]], each = m), m, K)
      )
      omega_shape <- omega_shape + m * K / 2
      omega_rate <- omega_rate + 0.5 * sigma[g] * energy
    }
    omega <- rgamma(1, omega_shape, omega_rate)

    # Omega was sampled after integrating out inactive slabs. Restore them
    # under the current precision BEFORE threshold can turn their rows on.
    for (g in occupied) {
      inactive <- which(alpha[, g] <= threshold)
      if (!length(inactive)) next
      precision <- phi[[g]][inactive, , drop = FALSE] *
        matrix(rep(omega * sigma[g] * tau[[g]], each = length(inactive)),
               length(inactive), K)
      slab[[g]][inactive, ] <- matrix(rnorm(length(inactive) * K),
                                      length(inactive), K) / sqrt(precision)
    }

    loglik_threshold <- function(value) {
      current <- threshold_mean + threshold_sd * value
      out <- 0

      for (g in occupied) {
        ind <- which(z == g)
        if (!length(ind)) next
        activation <- pmax(alpha[, g] - current, 0)
        L <- slab[[g]] * activation
        fitted <- eta[[g]][ind, , drop = FALSE] %*% t(L)
        residual <- sweep(X[ind, , drop = FALSE], 2, mu[, g], "-") - fitted
        out <- out - sum(sweep(residual^2, 2, psi[, g], "/")) / 2
      }

      out
    }

    threshold_z <- ess_sampler(
      threshold_z, loglik_threshold, max_steps = 300L
    )
    threshold <- threshold_mean + threshold_sd * threshold_z
    for (g in seq_len(G_active)) {
      Lambda[[g]] <- slab[[g]] * pmax(alpha[, g] - threshold, 0)
    }

    # Empty components were integrated out of the hyperparameter updates.
    # Their candidates must now be drawn under the NEW common hyperparameters.
    for (g in which(nn[seq_len(G_active)] == 0L)) {
        mu[, g] <- rnorm(P, 0, mu_sd)
        psi[, g] <- 1 / rgamma(P, a_psi, psi_rate)
        alpha[, g] <- rnorm(P)
        sigma[g] <- rgamma(1, rho1, rho2)
        delta[[g]] <- c(
          rgamma(1, alpha1, beta1),
          qgamma(
            log(runif(K - 1L)) + log_tail_delta,
            alpha2, rate = beta2, lower.tail = FALSE, log.p = TRUE
          )
        )
        tau[[g]] <- cumprod(delta[[g]])
        phi[[g]] <- matrix(rgamma(P * K, nu1, nu2), P, K)
        precision <- phi[[g]] * matrix(
          rep(omega * sigma[g] * tau[[g]], each = P), P, K
        )
        slab[[g]] <- matrix(rnorm(P * K), P, K) / sqrt(precision)
        Lambda[[g]] <- slab[[g]] * pmax(alpha[, g] - threshold, 0)
    }

    if (method == "collapsed_alloc") {
      # PCG: z|H,psi,gate,MGP,sticks,slice after marginalizing mu and slab.
      # Must redraw BOTH mu/slab and eta immediately afterwards.
      moved <- rs2_collapsed_allocation(
        X, z, eta, u_slice, xi, log_mix, G_active,
        mu, slab, Lambda, alpha, threshold, phi, tau, psi,
        sigma, omega, mu_sd, passes = collapsed_passes)
      z <- moved$z
      mu <- moved$mu
      slab <- moved$slab
      Lambda <- moved$Lambda
      eta <- moved$eta
      iteration_diagnostics$collapsed_proposed[iter] <- moved$proposed
      iteration_diagnostics$collapsed_accepted[iter] <- moved$accepted
      empty_best <- occupied_best <- rep(NA_real_, N)
    } else {
      # p(z_i=g | u_i, -) is proportional to pi_g / xi_g times the MFA density.
      logp <- matrix(-Inf, N, G_active)
      empty_best <- occupied_best <- rep(-Inf, N)

      for (g in seq_len(G_active)) {
        eligible <- which(u_slice < xi[g])
        centered <- sweep(X[eligible, , drop = FALSE], 2, mu[, g], "-")
        Dinv <- 1 / psi[, g]
        XD <- centered * rep(Dinv, each = length(eligible))
        C <- diag(K) + crossprod(Lambda[[g]] * Dinv, Lambda[[g]])
        R <- chol(C)
        Bmat <- XD %*% Lambda[[g]]
        quad <- rowSums(centered * XD) -
          rowSums((Bmat %*% chol2inv(R)) * Bmat)
        logdet <- sum(log(psi[, g])) + 2 * sum(log(diag(R)))
        logf <- -0.5 * (P * log(2 * pi) + logdet + quad)
        logp[eligible, g] <- log_mix[g] - log(xi[g]) + logf
        if (nn[g] == 0) empty_best[eligible] <- pmax(empty_best[eligible], logf)
        else occupied_best[eligible] <- pmax(occupied_best[eligible], logf)
      }

      z <- max.col(
        logp - log(-log(matrix(runif(N * G_active), N, G_active))),
        ties.method = "first"
      )

    }

    counts <- tabulate(z, G_max)
    component_id[counts == 0] <- 0L
    for (g in which(counts > 0 & component_id == 0)) {
      id <- nrow(birth_events) + 1L
      component_id[g] <- id
      birth_events[id, ] <- list(id, "slice", iter, NA_integer_, counts[g], counts[g])
      iteration_diagnostics$slice_births[iter] <-
        iteration_diagnostics$slice_births[iter] + 1L
    }
    iteration_diagnostics$G_after_slice[iter] <- sum(counts > 0)
    gap <- empty_best - occupied_best
    iteration_diagnostics$empty_favoured_fraction[iter] <- mean(gap > 0)
    if (any(is.finite(gap))) iteration_diagnostics$empty_loglik_gap[iter] <-
      median(gap[is.finite(gap)])
    # u_slice is now discarded. Subsequent moves target its marginal density.

    # Two reversible, in-chain moves for the indexed stick representation.
    # Move 1 exchanges allocations and component states at fixed sticks.
    # Move 2 exchanges neighbouring OCCUPIED sticks as well; its ratio includes their
    # index-specific beta priors and the changed allocation weights.
    if ((label_moves || empty_label_moves) && G_max > 1L) for (move in 1:3) {
      if ((move <= 2L && !label_moves) || (move == 3L && !empty_label_moves)) next
      counts <- tabulate(z, G_max)
      if (move == 3L) {
        labels <- which(counts > 0)
        selected <- labels[sample.int(length(labels), 1L)]
        neighbour <- selected + sample(c(-1L, 1L), 1L)
        if (neighbour < 1L || neighbour > G_max) next
        sw <- sort(c(selected, neighbour))
        # A newly materialized neighbour is genuinely from the current base prior.
        if (!is.finite(log_v[neighbour])) {
          g <- neighbour
          va <- 1 - pyp_discount
          vb <- pyp_concentration + g * pyp_discount
          lg1 <- log(rgamma(1, va + (va < 1))) - rexp(1) / va * (va < 1)
          lg2 <- log(rgamma(1, vb + (vb < 1))) - rexp(1) / vb * (vb < 1)
          normalizer <- max(lg1, lg2) + log1p(exp(-abs(lg1 - lg2)))
          log_v[g] <- lg1 - normalizer
          log_1mv[g] <- lg2 - normalizer
          log_mix <- log_v + c(0, cumsum(log_1mv[-G_max]))
          stick <- exp(log_v)
          mix <- exp(log_mix)
          mu[, g] <- rnorm(P, 0, mu_sd)
          psi[, g] <- 1 / rgamma(P, a_psi, psi_rate)
          alpha[, g] <- rnorm(P)
          sigma[g] <- rgamma(1, rho1, rho2)
          delta[[g]] <- c(rgamma(1, alpha1, beta1), qgamma(-rexp(K - 1L) +
            log_tail_delta, alpha2, rate = beta2, lower.tail = FALSE, log.p = TRUE))
          tau[[g]] <- cumprod(delta[[g]])
          phi[[g]] <- matrix(rgamma(P * K, nu1, nu2), P, K)
          slab[[g]] <- matrix(rnorm(P * K), P, K) /
            sqrt(omega * sigma[g] * sweep(phi[[g]], 2, tau[[g]], "*"))
          Lambda[[g]] <- slab[[g]] * pmax(alpha[, g] - threshold, 0)
        }
        log_ratio <- (counts[sw[1]] - counts[sw[2]]) *
          (log_mix[sw[2]] - log_mix[sw[1]])
      } else if (move == 1L) {
        if (sum(counts > 0) < 2L) next
        sw <- sample(which(counts > 0), 2L)
        log_ratio <- (counts[sw[1]] - counts[sw[2]]) *
          (log_mix[sw[2]] - log_mix[sw[1]])
      } else {
        labels <- which(counts > 0L)
        if (length(labels) < 2L) next
        adjacent <- sample.int(length(labels) - 1L, 1L)
        sw <- labels[c(adjacent, adjacent + 1L)]
        candidate_log_v <- log_v
        candidate_log_1mv <- log_1mv
        candidate_log_v[sw] <- rev(log_v[sw])
        candidate_log_1mv[sw] <- rev(log_1mv[sw])
        candidate_log_mix <- candidate_log_v + c(0, cumsum(candidate_log_1mv[-G_max]))
        prior_b <- pyp_concentration + sw * pyp_discount
        log_ratio <- sum((prior_b - 1) * (rev(log_1mv[sw]) - log_1mv[sw])) +
          sum(counts[sw] * (candidate_log_mix[rev(sw)] - log_mix[sw]))
      }
      if (log(runif(1)) >= log_ratio) next
      if (diagnostic) {
        old_z <- z
        old_mu <- mu[, sw, drop = FALSE]
        old_psi <- psi[, sw, drop = FALSE]
        old_Lambda <- Lambda[sw]
      }
      permutation <- seq_len(G_max)
      permutation[sw] <- rev(sw)
      z <- permutation[z]
      mu[, sw] <- mu[, rev(sw), drop = FALSE]
      psi[, sw] <- psi[, rev(sw), drop = FALSE]
      alpha[, sw] <- alpha[, rev(sw), drop = FALSE]
      sigma[sw] <- sigma[rev(sw)]
      slab[sw] <- slab[rev(sw)]
      Lambda[sw] <- Lambda[rev(sw)]
      phi[sw] <- phi[rev(sw)]
      delta[sw] <- delta[rev(sw)]
      tau[sw] <- tau[rev(sw)]
      eta[sw] <- eta[rev(sw)]
      component_id[sw] <- rev(component_id[sw])
      if (move == 2L) {
        log_v <- candidate_log_v
        log_1mv <- candidate_log_1mv
        log_mix <- candidate_log_mix
        stick <- exp(log_v)
        mix <- exp(log_mix)
      }
      if (diagnostic) {
        stopifnot(identical(old_z, permutation[z]),
                  isTRUE(all.equal(old_mu, mu[, rev(sw), drop = FALSE])),
                  isTRUE(all.equal(old_psi, psi[, rev(sw), drop = FALSE])),
                  isTRUE(all.equal(old_Lambda, Lambda[rev(sw)])))
      }
      move_accept[iter] <- move_accept[iter] + 10L^(move - 1L)
    }

    # Ordered-anchor split/merge on the marginal target (v, eta, phi_b removed).
    # All data-dependent proposal densities are evaluated, never forced accepted.
    if (split_merge) for (attempt in seq_len(split_attempts)) {
      anchors <- sample.int(N, 2L)
      a <- z[anchors[1]]
      b <- z[anchors[2]]
      splitting <- a == b
      counts <- tabulate(z, G_max)
      if (splitting) {
        empty <- which(counts == 0L)
        if (!length(empty)) next
        b <- empty[1]
        iteration_diagnostics$split_attempts[iter] <-
          iteration_diagnostics$split_attempts[iter] + 1L
      } else {
        reverse_counts <- counts
        reverse_counts[b] <- 0L
        if (b != which(reverse_counts == 0L)[1]) next
        iteration_diagnostics$merge_attempts[iter] <-
          iteration_diagnostics$merge_attempts[iter] + 1L
      }
      union <- which(z %in% c(a, b))
      # Covariance features: squared Frobenius distance of rank-one score products.
      F <- birth_features[union, , drop = FALSE]
      anchor_rows <- match(anchors, union)
      squared_norm <- rowSums(F^2)
      direction_metric <- runif(1) < split_direction_probability
      distances <- vapply(anchor_rows, function(h) {
        similarity <- drop(F %*% F[h, ])^2
        if (direction_metric) 1 - similarity / (squared_norm * squared_norm[h])
        else squared_norm^2 + squared_norm[h]^2 - 2 * similarity
      }, numeric(length(union)))
      responsibilities <- cbind(0.1 + 0.8 * (distances[, 1] <= distances[, 2]),
                                  0.1 + 0.8 * (distances[, 2] < distances[, 1]))
      Fc <- scale(F, center = TRUE, scale = FALSE)
      # Only proposal geometry: a regularized two-covariance EM, anchors fixed.
      for (refinement in seq_len(split_refine)) {
        log_r <- matrix(0, length(union), 2)
        for (h in 1:2) {
          weights <- responsibilities[, h]
          Rh <- chol((crossprod(Fc * sqrt(weights)) + diag(ncol(Fc))) / (sum(weights) + 1))
          Yh <- forwardsolve(t(Rh), t(Fc))
          log_r[, h] <- log(sum(weights) / length(union)) - sum(log(diag(Rh))) - colSums(Yh^2) / 2
        }
        ld <- pmax(log_r[, 1], log_r[, 2]) + log1p(exp(-abs(log_r[, 1] - log_r[, 2])))
        responsibilities <- exp(log_r - ld)
        responsibilities[anchor_rows, ] <- diag(2)
      }
      subgroup <- union[responsibilities[, 2] > responsibilities[, 1]]
      subgroup <- sort(unique(c(setdiff(subgroup, anchors[1]), anchors[2])))
      loading_kernel <- sample(split_loading_proposal, 1L)
      ns <- length(subgroup)
      empirical_mean <- colMeans(X[subgroup, , drop = FALSE])
      centered <- sweep(X[subgroup, , drop = FALSE], 2, empirical_mean, "-")
      S <- crossprod(centered) / max(ns - 1L, 1L)
      noise <- psi_rate / (a_psi - 1)
      whitened <- S / sqrt(outer(noise, noise))
      eig <- eigen(whitened, symmetric = TRUE)
      values <- pmax(eig$values[seq_len(K)] - 1, 0)
      values[eig$values[seq_len(K)] <= (1 + sqrt(P / max(ns - 1L, 1L)))^2] <- 0
      L_center <- sqrt(noise) * sweep(eig$vectors[, seq_len(K), drop = FALSE],
                                      2, sqrt(values), "*")
      q_proposal <- sum(values > 0)
      residual_variance <- diag(S) - rowSums(L_center^2)
      psi_shape <- a_psi + ns / 2
      psi_qrate <- psi_rate + ns * residual_variance / 2
      ratio_variance <- pmax(diag(S) / noise, 1)
      prior_on <- pnorm(threshold, lower.tail = FALSE)
      evidence <- qlogis(prior_on) + ns / 2 *
        (ratio_variance - 1 - log(ratio_variance)) - log1p(ns) / 2
      gate_probability <- split_gate_floor + (1 - 2 * split_gate_floor) * plogis(evidence)
      delta_shape <- c(alpha1, rep(alpha2, K - 1L))
      delta_qrate <- delta_shape / delta[[a]]
      delta_rate <- c(beta1, rep(beta2, K - 1L))
      if (splitting) {
        proposed_alpha <- numeric(P)
        on <- runif(P) < gate_probability
        proposed_alpha[on] <- threshold + 1 + qnorm(
          -rexp(sum(on)) + pnorm(1, log.p = TRUE), lower.tail = FALSE, log.p = TRUE)
        proposed_alpha[!on] <- qnorm(-rexp(sum(!on)) + pnorm(threshold, log.p = TRUE),
                                     log.p = TRUE)
        proposed_sigma <- rgamma(1, rho1, rho1 / sigma[a])
        proposed_delta <- rgamma(K, delta_shape, delta_qrate)
        proposed_delta[-1] <- qgamma(-rexp(K - 1L) + pgamma(
          1, delta_shape[-1], delta_qrate[-1], lower.tail = FALSE, log.p = TRUE),
          delta_shape[-1], delta_qrate[-1], lower.tail = FALSE, log.p = TRUE)
        proposed_psi <- 1 / rgamma(P, psi_shape, psi_qrate)
      } else {
        proposed_alpha <- alpha[, b]
        on <- proposed_alpha > threshold
        proposed_sigma <- sigma[b]
        proposed_delta <- delta[[b]]
        proposed_psi <- psi[, b]
      }
      activation <- pmax(proposed_alpha - threshold, 0)
      proposed_tau <- cumprod(proposed_delta)
      mu_variance <- 1 / (1 / mu_sd^2 + ns / proposed_psi)
      mu_center <- mu_variance * ns * empirical_mean / proposed_psi
      proposed_mu <- if (splitting) rnorm(P, mu_center, sqrt(mu_variance)) else mu[, b]
      proposed_slab <- if (splitting) matrix(0, P, K) else slab[[b]]
      log_Q <- sum(log(ifelse(on, gate_probability, 1 - gate_probability))) +
        sum(dnorm(proposed_alpha[on], threshold + 1, 1, log = TRUE) - pnorm(1, log.p = TRUE)) +
        sum(dnorm(proposed_alpha[!on], log = TRUE) - pnorm(threshold, log.p = TRUE)) +
        dgamma(proposed_sigma, rho1, rho1 / sigma[a], log = TRUE) +
        sum(dgamma(proposed_delta, delta_shape, delta_qrate, log = TRUE)) -
        sum(pgamma(1, delta_shape[-1], delta_qrate[-1], lower.tail = FALSE, log.p = TRUE)) +
        sum(dgamma(1 / proposed_psi, psi_shape, psi_qrate, log = TRUE) - 2 * log(proposed_psi)) +
        sum(dnorm(proposed_mu, mu_center, sqrt(mu_variance), log = TRUE))
      log_H <- sum(dnorm(proposed_alpha, log = TRUE)) +
        dgamma(proposed_sigma, rho1, rho2, log = TRUE) +
        sum(dgamma(proposed_delta, delta_shape, delta_rate, log = TRUE)) -
        sum(pgamma(1, delta_shape[-1], delta_rate[-1], lower.tail = FALSE, log.p = TRUE)) +
        sum(dgamma(1 / proposed_psi, a_psi, psi_rate, log = TRUE) - 2 * log(proposed_psi)) +
        sum(dnorm(proposed_mu, 0, mu_sd, log = TRUE))
      if (any(on)) for (k in seq_len(K)) {
        t_scale <- sqrt(nu2 / (nu1 * omega * proposed_sigma * proposed_tau[k]))
        # MGP tails use their exact marginal prior; H/Q cancels for these columns.
        if (k > q_proposal) {
          if (splitting) proposed_slab[on, k] <- rt(sum(on), 2 * nu1) * t_scale
          next
        }
        Cq <- diag(noise[on] / (ns * K), sum(on))
        center_b <- numeric(sum(on))
        if (loading_kernel == "covariance") {
          if (k <= q_proposal) Cq <- Cq + tcrossprod(L_center[on, , drop = FALSE]) / q_proposal
        } else {
          Cq <- diag(noise[on] / ns, sum(on))
          center_b <- L_center[on, k] / activation[on]
        }
        Cq <- split_scale^2 * Cq / outer(activation[on], activation[on])
        Rq <- chol(Cq)
        if (splitting) proposed_slab[on, k] <- drop(t(Rq) %*% rnorm(sum(on))) +
          if (loading_kernel == "spectral") sample(c(-1, 1), 1) * center_b else 0
        u1 <- forwardsolve(t(Rq), proposed_slab[on, k] - center_b)
        u2 <- forwardsolve(t(Rq), proposed_slab[on, k] + center_b)
        l1 <- -sum(u1^2) / 2
        l2 <- -sum(u2^2) / 2
        log_Q <- log_Q - sum(log(diag(Rq))) - sum(on) * log(2 * pi) / 2 +
          max(l1, l2) + log1p(exp(-abs(l1 - l2))) - log(2)
        t_scale <- sqrt(nu2 / (nu1 * omega * proposed_sigma * proposed_tau[k]))
        log_H <- log_H + sum(dt(proposed_slab[on, k] / t_scale, 2 * nu1, log = TRUE) - log(t_scale))
      }
      proposed_L <- proposed_slab * activation
      ll <- matrix(0, length(union), 2)
      for (h in 1:2) {
        Lh <- if (h == 1L) Lambda[[a]] else proposed_L
        psih <- if (h == 1L) psi[, a] else proposed_psi
        muh <- if (h == 1L) mu[, a] else proposed_mu
        Y <- sweep(X[union, , drop = FALSE], 2, muh, "-")
        XD <- sweep(Y, 2, psih, "/")
        R <- chol(diag(K) + crossprod(Lh / psih, Lh))
        U <- XD %*% Lh
        quad <- rowSums(Y * XD) - rowSums((U %*% chol2inv(R)) * U)
        ll[, h] <- -(P * log(2 * pi) + sum(log(psih)) +
                       2 * sum(log(diag(R))) + quad) / 2
      }
      # Stable log probabilities; no mixture weights because v is integrated here.
      log_denom <- pmax(ll[, 1], ll[, 2]) + log1p(exp(-abs(ll[, 1] - ll[, 2])))
      log_assign <- ll - log_denom
      other <- setdiff(seq_along(union), anchor_rows)
      new_labels <- z[union]
      if (splitting) {
        new_labels[] <- a
        new_labels[other] <- ifelse(log(runif(length(other))) < log_assign[other, 2], b, a)
        new_labels[anchor_rows] <- c(a, b)
        split_labels <- new_labels
      } else {
        split_labels <- z[union]
        new_labels[] <- a
      }
      log_qz <- sum(log_assign[cbind(other, 1L + (split_labels[other] == b))])
      delta_ll <- sum(ll[cbind(seq_along(union), 1L + (new_labels == b))] -
                      ll[cbind(seq_along(union), 1L + (z[union] == b))])
      proposed_z <- z
      proposed_z[union] <- new_labels
      indexed_probability <- numeric(2)
      for (h in 1:2) {
        zh <- if (h == 1L) z else proposed_z
        nh <- tabulate(zh, max(zh))
        jh <- seq_along(nh)
        indexed_probability[h] <- sum(lbeta(1 - pyp_discount + nh,
          pyp_concentration + jh * pyp_discount + N - cumsum(nh)) -
          lbeta(1 - pyp_discount, pyp_concentration + jh * pyp_discount))
      }
      log_ratio <- diff(indexed_probability) + delta_ll +
        if (splitting) log_H - log_Q - log_qz else log_Q + log_qz - log_H
      split_diagnostics[[length(split_diagnostics) + 1L]] <- data.frame(
        iteration = iter, splitting = splitting, subset_size = ns,
        new_size = sum(split_labels == b), q_proposal = q_proposal,
        loading_kernel = loading_kernel, direction_metric = direction_metric,
        delta_partition = diff(indexed_probability), delta_likelihood = delta_ll,
        log_prior_over_proposal = log_H - log_Q, log_qz = log_qz,
        log_ratio = log_ratio)
      if (splitting && (is.null(best_split_proposal) || log_ratio > best_split_proposal$log_ratio))
        best_split_proposal <- list(iteration = iter, log_ratio = log_ratio,
          subgroup = subgroup, proposed_z = proposed_z, new_label = b,
          proposed_L = proposed_L, parent = a, loading_kernel = loading_kernel)
      if (splitting) iteration_diagnostics$split_log_ratio[iter] <- log_ratio
      else iteration_diagnostics$merge_log_ratio[iter] <- log_ratio
      if (is.na(log_ratio) || log(runif(1)) >= log_ratio) next
      z <- proposed_z
      if (splitting) {
        alpha[, b] <- proposed_alpha
        sigma[b] <- proposed_sigma
        delta[[b]] <- proposed_delta
        tau[[b]] <- proposed_tau
        mu[, b] <- proposed_mu
        psi[, b] <- proposed_psi
        slab[[b]] <- proposed_slab
        # Restore phi from its exact conditional after the marginal MH step.
        phi[[b]] <- matrix(rgamma(P * K, nu1, nu2), P, K)
        if (any(on)) phi[[b]][on, ] <- matrix(rgamma(sum(on) * K, nu1 + 0.5,
          nu2 + omega * proposed_sigma * sweep(proposed_slab[on, , drop = FALSE]^2,
                                                2, proposed_tau, "*") / 2), sum(on), K)
        if (any(!on)) slab[[b]][!on, ] <- matrix(rnorm(sum(!on) * K), sum(!on), K) /
          sqrt(omega * proposed_sigma * sweep(phi[[b]][!on, , drop = FALSE], 2, proposed_tau, "*"))
        Lambda[[b]] <- slab[[b]] * activation
        id <- nrow(birth_events) + 1L
        component_id[b] <- id
        size <- sum(z == b)
        birth_events[id, ] <- list(id, "split", iter, NA_integer_, size, size)
        iteration_diagnostics$split_accepted[iter] <- iteration_diagnostics$split_accepted[iter] + 1L
      } else {
        component_id[b] <- 0L
        iteration_diagnostics$merge_accepted[iter] <- iteration_diagnostics$merge_accepted[iter] + 1L
      }
      # Auxiliary variables are restored before output or their next conditional use.
      for (g in unique(z[union])) {
        ind <- which(z == g)
        V <- chol2inv(chol(diag(K) + crossprod(Lambda[[g]] / psi[, g], Lambda[[g]])))
        M <- sweep(X[ind, , drop = FALSE], 2, mu[, g], "-") %*%
          (Lambda[[g]] / psi[, g]) %*% V
        eta[[g]][ind, ] <- M + matrix(rnorm(length(ind) * K), length(ind), K) %*% chol(V)
      }
      # Draw the integrated sticks conditional on the accepted indexed allocation.
      prefix <- max(G_active, max(z))
      nh <- tabulate(z, G_max)
      va <- 1 - pyp_discount + nh[seq_len(prefix)]
      vb <- pyp_concentration + seq_len(prefix) * pyp_discount + N - cumsum(nh)[seq_len(prefix)]
      lg1 <- log(rgamma(prefix, va + (va < 1))) - rexp(prefix) / va * (va < 1)
      lg2 <- log(rgamma(prefix, vb + (vb < 1))) - rexp(prefix) / vb * (vb < 1)
      normalizer <- pmax(lg1, lg2) + log1p(exp(-abs(lg1 - lg2)))
      log_v[] <- -Inf
      log_1mv[] <- 0
      log_v[seq_len(prefix)] <- lg1 - normalizer
      log_1mv[seq_len(prefix)] <- lg2 - normalizer
      log_mix <- log_v + c(0, cumsum(log_1mv[-G_max]))
      stick <- exp(log_v)
      mix <- exp(log_mix)
    }

    sizes <- tabulate(z, G_max)
    alive <- component_id[sizes > 0]
    birth_events$max_size[alive] <- pmax(birth_events$max_size[alive], sizes[sizes > 0])
    ended <- which(is.na(birth_events$death) & !birth_events$id %in% alive)
    birth_events$death[ended] <- iter
    iteration_diagnostics$G_after[iter] <- length(alive)

    if (iter %in% keep) {
      save <- save + 1L
      z_store[save, ] <- z
      mix_store[save, ] <- mix
      stick_store[save, ] <- stick
      omega_store[save] <- omega
      threshold_store[save] <- threshold
      alpha_pyp_store[save] <- pyp_concentration
      discount_store[save] <- pyp_discount
      slice_store[save] <- G_active
      state_prefix_store[save] <- max(which(is.finite(log_v)))
      slice_min_store[save] <- min(u_slice)
      tail_mass_store[save] <- 1 - sum(mix)
      occupied <- which(tabulate(z, G_max) > 0)
      covariance_draws[[save]] <- vector("list", G_max)

      for (g in occupied) {
        row_store[, g, save] <- alpha[, g] > threshold
        norm_store[, g, save] <- sqrt(rowSums(Lambda[[g]]^2))
        psi_store[, g, save] <- psi[, g]
        mu_store[, g, save] <- mu[, g]
        tau_store[, g, save] <- tau[[g]]
        sigma_store[save, g] <- sigma[g]
        active <- which(alpha[, g] > threshold)
        covariance_draws[[save]][[g]] <- list(
          rows = active,
          L = Lambda[[g]][active, , drop = FALSE],
          psi = psi[, g]
        )

        values <- svd(Lambda[[g]] / sqrt(psi[, g]), nu = 0, nv = 0)$d^2
        values <- c(values, rep(0, K - length(values)))
        eig_store[, g, save] <- values
        signal <- values[values > rank_abs]
        q_store[save, g] <- if (!length(signal)) {
          0L
        } else {
          which(cumsum(signal) / sum(signal) >= rank_prop)[1]
        }
      }
    }

    if (verbose && iter %% 100L == 0L) {
      sizes <- tabulate(z, G_max)
      cat(
        "iteration", iter,
        "occupied", sum(sizes > 0),
        "slice proposals", G_active,
        "cluster sizes", sizes[sizes > 0],
        "omega", round(omega, 3), "\n"
      )
    }
  }

  list(
    state = list(
      z = z,
      mu = mu,
      psi = psi,
      psi_rate = psi_rate,
      threshold_z = threshold_z,
      threshold = threshold,
      alpha = alpha,
      omega = omega,
      sigma = sigma,
      slab = slab,
      phi = phi,
      delta = delta,
      tau = tau,
      Lambda = Lambda,
      eta = eta,
      pyp_concentration = pyp_concentration,
      pyp_discount = pyp_discount
    ),
    draws = list(
      z_store = z_store,
      row_store = row_store,
      norm_store = norm_store,
      q_store = q_store,
      eig_store = eig_store,
      psi_store = psi_store,
      mu_store = mu_store,
      tau_store = tau_store,
      sigma_store = sigma_store,
      mix_store = mix_store,
      stick_store = stick_store,
      slice_store = slice_store,
      slice_min_store = slice_min_store,
      tail_mass_store = tail_mass_store,
      omega_store = omega_store,
      threshold_store = threshold_store,
      alpha_pyp_store = alpha_pyp_store,
      discount_store = discount_store,
      move_accept = move_accept,
      alpha_accept = alpha_accept,
      discount_accept = discount_accept,
      cap_hits = cap_hits,
      covariance_draws = covariance_draws,
      state_prefix_store = state_prefix_store,
      stick = stick,
      mix = mix
    ),
    diagnostics = list(
      component_id = component_id,
      birth_events = birth_events,
      iteration_diagnostics = iteration_diagnostics,
      split_diagnostics = split_diagnostics,
      best_split_proposal = best_split_proposal
    )
  )
}



# Pass to group_sparse_imifa(..., mcmc_backend = rs_two_kernel_backend("..."))
rs_two_kernel_backend <- function(method = c("loading_ess", "collapsed_alloc"),
                                  collapsed_passes = 1L) {
  method <- match.arg(method)
  collapsed_passes <- as.integer(collapsed_passes)
  stopifnot(length(collapsed_passes) == 1L, !is.na(collapsed_passes),
            collapsed_passes >= 1L)
  function(X, state, control, ess_sampler = ESS.Gibbs) {
    rs_imifa_mcmc_two_methods(X, state, control, ess_sampler,
                              method = method, collapsed_passes = collapsed_passes)
  }
}
