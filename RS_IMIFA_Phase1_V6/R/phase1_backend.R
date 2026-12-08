# Phase-1 experimental backends, preserving the original
# group_sparse_imifa(X,...,mcmc_backend=...) contract without editing it.
# A = augmented-target replica-exchange tempering.
# Cstar = independently implemented reversible tempered bridge prototype.

phase1_ladder <- function(n_temps = 8L, beta_min = .20, curvature = 1) {
  stopifnot(n_temps >= 2L, beta_min > 0, beta_min < 1, curvature > 0)
  t <- seq(0, 1, length.out = n_temps)
  exp(log(beta_min) * t^curvature)
}

phase1_hash <- function(object) {
  f <- tempfile(fileext = '.rds')
  on.exit(unlink(f), add = TRUE)
  saveRDS(object, f, compress = FALSE)
  unname(tools::md5sum(f))
}

phase1_empty_draws <- function(N, P, K, G, B, n_iter) {
  list(
    z_store = matrix(0L, B, N),
    row_store = array(NA, c(P, G, B)),
    norm_store = array(NA_real_, c(P, G, B)),
    q_store = matrix(NA_integer_, B, G),
    eig_store = array(NA_real_, c(K, G, B)),
    psi_store = array(NA_real_, c(P, G, B)),
    mu_store = array(NA_real_, c(P, G, B)),
    tau_store = array(NA_real_, c(K, G, B)),
    sigma_store = matrix(NA_real_, B, G),
    mix_store = matrix(0, B, G),
    stick_store = matrix(0, B, G),
    slice_store = integer(B),
    slice_min_store = numeric(B), tail_mass_store = numeric(B),
    omega_store = numeric(B), threshold_store = numeric(B),
    alpha_pyp_store = numeric(B), discount_store = numeric(B),
    move_accept = integer(n_iter), alpha_accept = integer(n_iter),
    discount_accept = integer(n_iter),
    cap_hits = logical(n_iter),
    covariance_draws = vector('list', B),
    state_prefix_store = integer(B),
    stick = rep(NA_real_, G), mix = rep(NA_real_, G)
  )
}

phase1_empty_iteration_diagnostics <- function(n_iter) {
  data.frame(
    iteration = seq_len(n_iter), G_before = integer(n_iter),
    G_after_slice = integer(n_iter), G_after = integer(n_iter),
    slice_prefix = integer(n_iter), empty_candidates = integer(n_iter),
    empty_favoured_fraction = numeric(n_iter),
    empty_loglik_gap = rep(NA_real_, n_iter),
    slice_births = integer(n_iter),
    split_attempts = integer(n_iter), split_accepted = integer(n_iter),
    merge_attempts = integer(n_iter), merge_accepted = integer(n_iter),
    split_log_ratio = rep(NA_real_, n_iter),
    merge_log_ratio = rep(NA_real_, n_iter)
  )
}

phase1_sample_sticks <- function(state, control) {
  G <- control$G_max
  N <- length(state$z)
  n <- tabulate(state$z, G)
  a <- state$pyp_concentration
  d <- state$pyp_discount
  j <- seq_len(G)
  v <- rbeta(G, 1 - d + n, a + j * d + N - cumsum(n))
  previous <- if (G == 1L) 1 else c(1, cumprod(1 - v)[seq_len(G - 1L)])
  weights <- v * previous
  xi <- control$xi
  u <- runif(N, 0, xi[state$z])
  cap <- log(min(u)) < log1p(-control$slice_rho) + G * log(control$slice_rho)
  list(v = v, weights = weights, active_prefix = min(G, sum(min(u) < xi)),
       u_min = min(u), tail_mass = max(0, 1 - sum(weights)), cap = cap)
}

phase1_snapshot <- function(draws, b, state, control) {
  G <- control$G_max
  P <- nrow(state$mu)
  K <- control$K
  active <- which(tabulate(state$z, G) > 0L)
  draws$z_store[b, ] <- state$z
  draws$omega_store[b] <- state$omega
  draws$threshold_store[b] <- state$threshold
  draws$alpha_pyp_store[b] <- state$pyp_concentration
  draws$discount_store[b] <- state$pyp_discount
  stick <- phase1_sample_sticks(state, control)
  draws$stick_store[b, ] <- stick$v
  draws$mix_store[b, ] <- stick$weights
  draws$slice_store[b] <- stick$active_prefix
  draws$state_prefix_store[b] <- stick$active_prefix
  draws$slice_min_store[b] <- stick$u_min
  draws$tail_mass_store[b] <- stick$tail_mass
  draws$stick <- stick$v
  draws$mix <- stick$weights
  draws$covariance_draws[[b]] <- vector('list', G)
  for (g in active) {
    L <- state$Lambda[[g]]
    psi <- state$psi[, g]
    rows <- which(state$alpha[, g] > state$threshold)
    draws$row_store[, g, b] <- state$alpha[, g] > state$threshold
    draws$norm_store[, g, b] <- sqrt(rowSums(L^2))
    draws$psi_store[, g, b] <- psi
    draws$mu_store[, g, b] <- state$mu[, g]
    draws$tau_store[, g, b] <- state$tau[[g]]
    draws$sigma_store[b, g] <- state$sigma[g]
    draws$covariance_draws[[b]][[g]] <- list(rows = rows,
      L = L[rows, , drop = FALSE], psi = psi)
    values <- svd(L / sqrt(psi), nu = 0, nv = 0)$d^2
    values <- c(values, rep(0, max(0L, K - length(values))))[seq_len(K)]
    draws$eig_store[, g, b] <- values
    signal <- values[values > control$rank_abs]
    draws$q_store[b, g] <- if (!length(signal)) 0L else
      which(cumsum(signal) / sum(signal) >= control$rank_prop)[1L]
  }
  draws
}

phase1_birth_events <- function(z_store, keep, G, z_initial, n_iter) {
  present <- sapply(seq_len(G), function(g) rowSums(z_store == g))
  if (is.null(dim(present))) present <- matrix(present, ncol = G)
  used <- which(colSums(present > 0) > 0 | seq_len(G) %in% z_initial)
  initial_count <- tabulate(z_initial, G)
  data.frame(id = used,
    source = ifelse(initial_count[used] > 0L, 'initial_index', 'sampled_index'),
    born = vapply(used, function(g) if (initial_count[g] > 0) 0L else
      as.integer(keep[which(present[, g] > 0L)[1L]]), integer(1)),
    death = vapply(used, function(g) {
      on <- which(present[, g] > 0L)
      if (length(on) && tail(on, 1L) == nrow(present)) NA_integer_
      else if (length(on)) as.integer(keep[tail(on, 1L)])
      else 0L
    }, integer(1)),
    initial_size = initial_count[used],
    max_size = apply(present[, used, drop = FALSE], 2L, max))
}

phase1_atomic_checkpoint <- function(object, filename) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(filename, '.tmp')
  saveRDS(object, tmp, compress = TRUE)
  if (!file.rename(tmp, filename)) {
    unlink(tmp)
    stop('Could not atomically write checkpoint (existing checkpoint kept): ', filename)
  }
}

# Exact marginal of the augmented tempered target after integrating eta.
# This is NOT an observed-likelihood power and does not integrate Lambda.
phase1_loglik_eta_collapsed <- function(X, state, beta) {
  stopifnot(beta > 0, beta <= 1)
  P <- ncol(X)
  total <- 0
  for (g in sort(unique(state$z))) {
    ind <- which(state$z == g)
    ng <- length(ind)
    L <- state$Lambda[[g]]
    psi <- state$psi[, g]
    invpsi <- 1 / psi
    Y <- sweep(X[ind, , drop = FALSE], 2, state$mu[, g], '-')
    YD <- sweep(Y, 2, invpsi, '*')
    C <- diag(ncol(L)) + beta * crossprod(L * invpsi, L)
    R <- chol(C)
    B <- YD %*% L
    quad <- beta * sum(Y * YD) -
      beta^2 * sum((B %*% chol2inv(R)) * B)
    logdet <- ng * (beta * (P * log(2 * pi) + sum(log(psi))) +
                    2 * sum(log(diag(R))))
    total <- total - (logdet + quad) / 2
  }
  total
}

# After a marginal state exchange, restore eta at the destination beta.
phase1_resample_eta <- function(X, state, beta) {
  for (g in sort(unique(state$z))) {
    ind <- which(state$z == g)
    ng <- length(ind)
    L <- state$Lambda[[g]]
    K <- ncol(L)
    invpsi <- 1 / state$psi[, g]
    C <- diag(K) + beta * crossprod(L * invpsi, L)
    V <- chol2inv(chol(C))
    Y <- sweep(X[ind, , drop = FALSE], 2, state$mu[, g], '-')
    M <- beta * Y %*% (L * invpsi) %*% V
    state$eta[[g]][ind, ] <- M +
      matrix(rnorm(ng * K), ng, K) %*% chol(V)
  }
  state
}

phase1_backend_factory <- function(method = c('A', 'Cstar'),
                                   n_temps = 8L, beta_min = .20,
                                   ladder_curvature = 1,
                                   exchange_every = 10L,
                                   bridge_every = 10L, bridge_levels = 6L,
                                   bridge_steps = 50L,
                                   bridge_prefix = 12L,
                                   checkpoint_file = NULL,
                                   checkpoint_every = 250L,
                                   resume = FALSE, recorder = NULL,
                                   print_every = 250L) {
  method <- match.arg(method)
  if (method == 'A') beta <- phase1_ladder(n_temps, beta_min, ladder_curvature)
  else beta <- 1
  stopifnot(exchange_every >= 1L, bridge_every >= 1L,
            checkpoint_every >= 1L, bridge_steps >= 1L,
            bridge_prefix >= 2L,
            print_every >= 0L, is.null(recorder) || is.environment(recorder))

  function(X, state, control, ess_sampler = ESS.Gibbs) {
    stopifnot(is.function(ess_sampler))
    n_iter <- control$n_iter
    keep <- control$keep
    B <- length(keep)
    G <- control$G_max
    if (isTRUE(control$split_merge)) {
      warning('Phase1 disables original split_merge. All methods run with split_merge=FALSE.')
    }
    control$split_merge <- FALSE
    control$verbose <- FALSE
    X <- as.matrix(X)
    signature <- phase1_hash(list(X = X, initial_state = state,
      control = control[c('K', 'G_max', 'n_iter', 'keep', 'xi', 'rank_abs',
                          'rank_prop', 'mu_sd', 'a_psi', 'nu1', 'nu2',
                          'alpha1', 'beta1', 'alpha2', 'beta2',
                          'rho1', 'rho2', 'omega1', 'omega2',
                          'bpsi_shape', 'bpsi_rate', 'threshold_mean',
                          'threshold_sd', 'pyp_discount', 'pyp_concentration',
                          'learn_alpha', 'learn_discount', 'kappa')],
      method = method, beta = beta, exchange_every = exchange_every,
      bridge_every = bridge_every, bridge_levels = bridge_levels,
      bridge_steps = bridge_steps, bridge_prefix = bridge_prefix))
    states <- replicate(length(beta), state, simplify = FALSE)
    draws <- phase1_empty_draws(nrow(X), ncol(X), control$K, G, B, n_iter)
    iter_diag <- phase1_empty_iteration_diagnostics(n_iter)
    swap_records <- list()
    bridge_records <- list()
    energy_records <- list()
    walker <- seq_along(states)
    visited_hot <- rep(FALSE, length(states))
    roundtrips <- integer(length(states))
    done <- 0L
    b <- 0L
    exchange_round <- 0L
    z_initial <- state$z

    if (!is.null(checkpoint_file) && file.exists(checkpoint_file)) {
      if (!resume) stop('Checkpoint exists. Set resume=TRUE; no results overwritten: ', checkpoint_file)
      cp <- readRDS(checkpoint_file)
      stopifnot(identical(cp$version, 'phase1-v1'), identical(cp$signature, signature))
      states <- cp$states
      draws <- cp$draws
      iter_diag <- cp$iter_diag
      swap_records <- cp$swap_records
      bridge_records <- cp$bridge_records
      energy_records <- cp$energy_records
      walker <- cp$walker
      visited_hot <- cp$visited_hot
      roundtrips <- cp$roundtrips
      done <- cp$done
      b <- cp$b
      exchange_round <- cp$exchange_round
      z_initial <- cp$z_initial
      assign('.Random.seed', cp$rng, envir = .GlobalEnv)
    }
    if (!is.null(checkpoint_file) && resume && !file.exists(checkpoint_file))
      stop('Resume requested but checkpoint absent: ', checkpoint_file)

    tick <- if (method == 'A') exchange_every else bridge_every
    events <- function(step) if (step > n_iter) integer(0) else
      seq.int(step, n_iter, by = step)
    cutpoints <- sort(unique(c(keep, events(tick), events(checkpoint_every), n_iter)))
    for (end in cutpoints[cutpoints > done]) {
      nstep <- end - done
      last_cold_run <- NULL
      for (j in seq_along(states)) {
        ctl <- control
        ctl$beta <- beta[j]
        ctl$refresh_eta <- TRUE
        ctl$n_iter <- nstep
        ctl$keep <- nstep
        ctl$B <- 1L
        segment <- rs_imifa_mcmc_phase1_segment(X, states[[j]], ctl, ess_sampler)
        states[[j]] <- segment$state
        # For exchange, every empty atom in the finite indexed state must
        # follow the current shared-hyperparameter prior (not a stale draw).
        if (method == 'A' && end %% exchange_every == 0L)
          states[[j]] <- phase1_refresh_empty_atoms(states[[j]], control)
        if (j == 1L) last_cold_run <- segment
        energy_records[[length(energy_records) + 1L]] <- data.frame(
          iteration = end, temperature = j, beta = beta[j],
          loglik_augmented = phase1_loglik_augmented(X, states[[j]]),
          G = length(unique(states[[j]]$z)),
          second_size = phase1_second_size(states[[j]]$z))
      }
      idx <- seq.int(done + 1L, end)
      iter_diag[idx, ] <- last_cold_run$diagnostics$iteration_diagnostics
      iter_diag$iteration[idx] <- idx
      draws$move_accept[idx] <- last_cold_run$draws$move_accept
      draws$alpha_accept[idx] <- last_cold_run$draws$alpha_accept
      draws$discount_accept[idx] <- last_cold_run$draws$discount_accept
      draws$cap_hits[idx] <- last_cold_run$draws$cap_hits

      if (method == 'A' && end %% exchange_every == 0L) {
        exchange_round <- exchange_round + 1L
        pairs <- if (exchange_round %% 2L == 1L)
          seq.int(1L, length(beta) - 1L, by = 2L)
        else if (length(beta) > 2L)
          seq.int(2L, length(beta) - 1L, by = 2L)
        else integer(0)
        for (j in pairs) {
          # Swap (z, parameters) on the eta-integrated marginal target.
          # The four cross-temperature marginal evaluations give the exact
          # MH ratio without the high-dimensional eta sampling noise.
          a <- states[[j]]
          b_state <- states[[j + 1L]]
          ll_aa <- phase1_loglik_eta_collapsed(X, a, beta[j])
          ll_ab <- phase1_loglik_eta_collapsed(X, a, beta[j + 1L])
          ll_ba <- phase1_loglik_eta_collapsed(X, b_state, beta[j])
          ll_bb <- phase1_loglik_eta_collapsed(X, b_state, beta[j + 1L])
          lr <- ll_ba + ll_ab - ll_aa - ll_bb
          accepted <- is.finite(lr) && log(runif(1)) < lr
          old_walkers <- walker[c(j, j + 1L)]
          if (accepted) {
            states[c(j, j + 1L)] <- states[c(j + 1L, j)]
            walker[c(j, j + 1L)] <- rev(old_walkers)
            # The swap integrated eta; draw it under each new temperature.
            states[[j]] <- phase1_resample_eta(X, states[[j]], beta[j])
            states[[j + 1L]] <- phase1_resample_eta(X, states[[j + 1L]], beta[j + 1L])
          }
          swap_records[[length(swap_records) + 1L]] <- data.frame(
            iteration = end, left = j, right = j + 1L,
            beta_left = beta[j], beta_right = beta[j + 1L],
            log_ratio = lr, accepted = accepted,
            walker_left_before = old_walkers[1L],
            walker_right_before = old_walkers[2L])
        }
        visited_hot[walker[length(walker)]] <- TRUE
        if (visited_hot[walker[1L]]) {
          roundtrips[walker[1L]] <- roundtrips[walker[1L]] + 1L
          visited_hot[walker[1L]] <- FALSE
        }
      } else if (method == 'Cstar' && end %% bridge_every == 0L) {
        bridge_control <- control
        bridge_control$bridge_prefix <- min(G, bridge_prefix)
        # The fixed bridge label set may include empty atoms that the slice
        # sampler never materialized during this segment. Draw their priors.
        states[[1L]] <- phase1_refresh_empty_atoms(
          states[[1L]], control, prefix = bridge_control$bridge_prefix)
        trial <- phase1_bridge_move(X, states[[1L]], bridge_control,
                                   beta_min = beta_min, levels = bridge_levels,
                                   steps_per_level = bridge_steps)
        states[[1L]] <- trial$state
        bridge_records[[length(bridge_records) + 1L]] <-
          data.frame(iteration = end, as.data.frame(trial$diagnostics))
      }
      iter_diag$G_after[end] <- length(unique(states[[1L]]$z))
      if (end %in% keep) {
        b <- b + 1L
        draws <- phase1_snapshot(draws, b, states[[1L]], control)
      }
      done <- end
      if (!is.null(checkpoint_file) &&
          (done %% checkpoint_every == 0L || done == n_iter)) {
        phase1_atomic_checkpoint(list(version = 'phase1-v1', signature = signature,
          states = states, draws = draws, iter_diag = iter_diag,
          swap_records = swap_records, bridge_records = bridge_records,
          energy_records = energy_records, walker = walker,
          visited_hot = visited_hot, roundtrips = roundtrips,
          done = done, b = b, exchange_round = exchange_round,
          z_initial = z_initial, rng = .Random.seed), checkpoint_file)
      }
      if (print_every > 0L && (done %% print_every == 0L || done == n_iter)) {
        cat('Phase1', method, 'iteration', done, 'of', n_iter,
            'G', length(unique(states[[1L]]$z)),
            'second', phase1_second_size(states[[1L]]$z), '\n')
      }
    }
    stopifnot(b == B, done == n_iter)
    end_state <- states[[1L]]
    final_stick <- phase1_sample_sticks(end_state, control)
    draws$stick <- final_stick$v
    draws$mix <- final_stick$weights
    label_ids <- which(tabulate(end_state$z, G) > 0)
    component_id <- integer(G)
    component_id[label_ids] <- label_ids
    # Index-occupancy episodes are NOT persistent component genealogies.
    births <- phase1_birth_events(draws$z_store, keep, G, z_initial, n_iter)
    extras <- list(method = method, beta = beta,
       swaps = if (length(swap_records)) do.call(rbind, swap_records) else data.frame(),
       bridges = if (length(bridge_records)) do.call(rbind, bridge_records) else data.frame(),
       energies = if (length(energy_records)) do.call(rbind, energy_records) else data.frame(),
       roundtrips = roundtrips,
       total_iterations = n_iter, retained_draws = B,
       bridge_prefix = if (method == 'Cstar') min(G, bridge_prefix) else NA_integer_,
       checkpoint_file = checkpoint_file,
       note = if (method == 'Cstar') 'New C* reversible bridge prototype, not archived V6 C.'
              else 'Augmented-likelihood tempering with eta-marginal replica exchanges. No old split-merge.')
    if (!is.null(recorder)) recorder$result <- extras
    list(state = end_state, draws = draws,
      diagnostics = list(component_id = component_id, birth_events = births,
        iteration_diagnostics = iter_diag,
        split_diagnostics = list(), best_split_proposal = NULL,
        phase1 = extras))
  }
}
