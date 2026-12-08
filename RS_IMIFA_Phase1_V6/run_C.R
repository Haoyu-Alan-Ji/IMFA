# RS-IMIFA Phase 1 C*: single-file Positron runner.
# Uses the existing RS_IMIFA_Phase1_V6/original and R source files.
# Does not write RDS, checkpoints, figures, or log files.
# C* is a NEW bridge proposal, not the archived V6-C implementation.

root <- "E:/positron/IMFA/RS_IMIFA_Phase1_V6"

# --- Change only this small experiment block ---
p <- 60L                 # 20 or 60
data_seed <- 200L        # 200 or 201
fit_seed <- 700L
n_iter <- 6000L           # quick pilot; not a convergence run
burn <- 1000L
thin <- 5L
K <- 8L
G_init <- 6L
G_max <- 80L
bridge_every <- 20L
bridge_levels <- 4L
bridge_steps <- 15L     # each level uses this many random-scan steps
bridge_beta_min <- 0.25
bridge_prefix <- 12L    # fixed indexed atom set for the bridge
print_every <- 100L
# ----------------------------------------------

source(file.path(root, "original", "rs_imifa_mcmc.R"))
source(file.path(root, "original", "rs_imifa.R"))
source(file.path(root, "original", "simfun.R"))
source(file.path(root, "R", "phase1_tempered_segment.R"))
source(file.path(root, "R", "phase1_bridge.R"))
source(file.path(root, "R", "phase1_backend.R"))
source(file.path(root, "R", "phase1_diagnostics.R"))

# With checkpoint_file=NULL below, no signature or temporary RDS is needed.
phase1_hash <- function(object) "no-checkpoint"

# A random-scan bridge step. Each move is reversible at fixed beta:
# - z: marginal MH integrating the observation's factor score, then draw eta;
# - eta, mu, psi: conjugate Gibbs blocks;
# - slab: an entire cluster's loading rows, conditional Gaussian Gibbs;
# - gate: a fixed-size row subset, marginal ESS for alpha + conditional slab;
# - empty: Gibbs refresh of currently unoccupied atom parameters.
# Random-scan mixtures, and their powers, are reversible at fixed beta.
phase1_bridge_random_scan <- function(
    X, state, beta, control, steps = 15L,
    move_probs = c(z = .48, eta = .12, mu = .10, psi = .10,
                   slab = .10, gate = .06, empty = .04),
    gate_batch = 12L, birth_mass = 0.15) {
  stopifnot(beta > 0, beta <= 1, steps >= 0L,
            all(move_probs >= 0),
            abs(sum(move_probs) - 1) < 1e-12)
  N <- nrow(X)
  P <- ncol(X)
  K <- control$K
  prefix <- min(control$G_max, as.integer(control$bridge_prefix))
  stopifnot(prefix >= 2L, max(state$z) <= control$G_max,
            birth_mass > 0, birth_mass < 1)
  z_accepted <- 0L
  counts <- setNames(integer(length(move_probs)), names(move_probs))

  # Gaussian integral: int p(eta) p(x | eta, g)^beta d(eta).
  # The beta-dependent determinant of Psi MUST be retained.
  log_f <- function(i, g) {
    L <- state$Lambda[[g]]
    ps <- state$psi[, g]
    inv <- 1 / ps
    y <- X[i, ] - state$mu[, g]
    R <- chol(diag(K) + beta * crossprod(L * inv, L))
    h <- drop(crossprod(L * inv, y))
    quad <- beta * sum(y^2 * inv) -
      beta^2 * sum(h * (chol2inv(R) %*% h))
    -0.5 * (beta * (P * log(2 * pi) + sum(log(ps))) +
              2 * sum(log(diag(R))) + quad)
  }

  for (s in seq_len(steps)) {
    move <- sample(names(move_probs), 1L, prob = move_probs)
    counts[move] <- counts[move] + 1L

    if (move == "z") {
      i <- sample.int(N, 1L)
      g0 <- state$z[i]
      if (g0 > prefix) next
      # Proposal depends only on z[-i], so the same weights apply in reverse.
      # Concentrate proposals on occupied atoms; still allow empty-atom births.
      n_minus <- tabulate(state$z[-i], nbins = prefix)[seq_len(prefix)]
      occ <- which(n_minus > 0L)
      emp <- which(n_minus == 0L)
      w <- numeric(prefix)
      if (length(occ) && length(emp)) {
        w[occ] <- (1 - birth_mass) / length(occ)
        w[emp] <- birth_mass / length(emp)
      } else w[] <- 1 / prefix
      g1 <- sample.int(prefix, 1L, prob = w)
      if (g1 == g0) next
      z1 <- state$z
      z1[i] <- g1
      lp <- phase1_indexed_logprior(z1, state$pyp_concentration,
                                    state$pyp_discount) -
            phase1_indexed_logprior(state$z, state$pyp_concentration,
                                    state$pyp_discount)
      lr <- lp + log_f(i, g1) - log_f(i, g0) + log(w[g0] / w[g1])
      if (is.finite(lr) && log(runif(1L)) < lr) {
        # Propose the new eta from its exact beta-conditional posterior.
        # This makes the MH acceptance ratio collapsed in eta.
        L <- state$Lambda[[g1]]
        inv <- 1 / state$psi[, g1]
        y <- X[i, ] - state$mu[, g1]
        R <- chol(diag(K) + beta * crossprod(L * inv, L))
        mean_eta <- beta * chol2inv(R) %*% crossprod(L * inv, y)
        state$eta[[g1]][i, ] <- drop(mean_eta + backsolve(R, rnorm(K)))
        state$z <- z1
        z_accepted <- z_accepted + 1L
      }

    } else if (move == "eta") {
      for (g in sort(unique(state$z))) {
        idx <- which(state$z == g)
        ng <- length(idx)
        L <- state$Lambda[[g]]
        inv <- 1 / state$psi[, g]
        R <- chol(diag(K) + beta * crossprod(L * inv, L))
        V <- chol2inv(R)
        Y <- sweep(X[idx, , drop = FALSE], 2, state$mu[, g], "-")
        M <- beta * Y %*% (L * inv) %*% V
        E <- t(backsolve(R, matrix(rnorm(K * ng), K, ng)))
        state$eta[[g]][idx, ] <- M + E
      }

    } else if (move == "mu") {
      # A single Gibbs block: mu_g are independent across g given everything else.
      for (g in seq_len(prefix)) {
        idx <- which(state$z == g)
        ng <- length(idx)
        precision <- 1 / control$mu_sd^2 + beta * ng / state$psi[, g]
        if (ng) {
          H <- state$eta[[g]][idx, , drop = FALSE]
          resid <- X[idx, , drop = FALSE] - H %*% t(state$Lambda[[g]])
          m <- beta * colSums(resid) / state$psi[, g] / precision
        } else m <- rep(0, P)
        state$mu[, g] <- rnorm(P, mean = m, sd = sqrt(1 / precision))
      }

    } else if (move == "psi") {
      # Inverse-Gamma conjugacy with likelihood raised to beta.
      for (g in seq_len(prefix)) {
        idx <- which(state$z == g)
        ng <- length(idx)
        rate <- state$psi_rate
        if (ng) {
          H <- state$eta[[g]][idx, , drop = FALSE]
          resid <- sweep(X[idx, , drop = FALSE], 2, state$mu[, g], "-") -
                   H %*% t(state$Lambda[[g]])
          rate <- rate + beta * colSums(resid^2) / 2
        }
        state$psi[, g] <- 1 / rgamma(P, shape = control$a_psi + beta * ng / 2,
                                    rate = rate)
      }

    } else if (move == "slab" || move == "gate") {
      # Choose g and rows independently of the current state to retain reversibility.
      g <- sample.int(prefix, 1L)
      idx <- which(state$z == g)
      ng <- length(idx)
      H <- state$eta[[g]][idx, , drop = FALSE]
      HtH <- crossprod(H)
      HtY <- if (ng) {
        crossprod(H, sweep(X[idx, , drop = FALSE], 2, state$mu[, g], "-"))
      } else matrix(0, K, P)
      rows <- if (move == "slab") seq_len(P) else
        sample.int(P, min(P, as.integer(gate_batch)))

      for (j in rows) {
        prior <- state$omega * state$sigma[g] *
          state$phi[[g]][j, ] * state$tau[[g]]
        ps <- state$psi[j, g]
        h <- HtY[, j]
        if (move == "gate") {
          # Marginal alpha likelihood after integrating the whole slab row.
          marginal_ll <- function(alpha_value) {
            a <- max(alpha_value - state$threshold, 0)
            if (a == 0 || ng == 0L) return(0)
            R <- chol(diag(prior, K) + beta * a^2 * HtH / ps)
            w <- beta * a * h / ps
            -sum(log(diag(R))) + 0.5 * sum(log(prior)) +
              0.5 * sum(w * (chol2inv(R) %*% w))
          }
          state$alpha[j, g] <- ESS.Gibbs(state$alpha[j, g], marginal_ll,
                                         sd = 1, max_steps = 200L)
        }
        a <- max(state$alpha[j, g] - state$threshold, 0)
        R <- chol(diag(prior, K) + beta * a^2 * HtH / ps)
        w <- beta * a * h / ps
        b <- drop(chol2inv(R) %*% w + backsolve(R, rnorm(K)))
        state$slab[[g]][j, ] <- b
        state$Lambda[[g]][j, ] <- a * b
      }

    } else if (move == "empty") {
      # Empty components are conditionally independent base-prior atoms.
      state <- phase1_refresh_empty_atoms(state, control, prefix = prefix)
    }
  }
  list(state = state, move_counts = counts, z_accepted = z_accepted)
}

# Use the existing, already explicit palindromic-path MH correction.
# Only replace the default mixture of its reversible inner moves.
fml <- formals(phase1_bridge_move)
fml$move_probs <- quote(c(z = .48, eta = .12, mu = .10, psi = .10,
                          slab = .10, gate = .06, empty = .04))
formals(phase1_bridge_move) <- fml
rm(fml)

# --- Experiment: no disk writes ---
stopifnot(p %in% c(20L, 60L), data_seed %in% c(200L, 201L),
          n_iter > burn, thin >= 1L, bridge_prefix >= G_init,
          bridge_prefix <= G_max, bridge_beta_min > 0,
          bridge_beta_min < 1)
master <- simfun_study(n = 50, p = 240, q = c(2, 3, 4),
                       active = 5, loadings = c(2, 4, 6),
                       psi = 1, seed = data_seed)
X <- master$X[, seq_len(p), drop = FALSE]
truth <- master$z_true
recorder <- new.env(parent = emptyenv())
backend <- phase1_backend_factory(
  method = "Cstar", beta_min = bridge_beta_min,
  bridge_every = bridge_every, bridge_levels = bridge_levels,
  bridge_steps = bridge_steps, bridge_prefix = bridge_prefix,
  checkpoint_file = NULL, resume = FALSE,
  recorder = recorder, print_every = print_every)

start <- proc.time()[["elapsed"]]
fit <- group_sparse_imifa(
  X, K = K, G_init = G_init, G_max = G_max,
  n_iter = n_iter, burn = burn, thin = thin,
  init_method = "hc", init_projection = TRUE,
  spectral_init = "pooled", split_merge = FALSE,
  # No changes to the model's prior or Group-ReLU construction.
  mcmc_backend = backend, truth = NULL,
  seed = fit_seed, verbose = FALSE)
seconds <- proc.time()[["elapsed"]] - start

br <- recorder$result$bridges
cat("\nC* p=", p, " data_seed=", data_seed, " fit_seed=", fit_seed,
    "\nInitial ARI=", round(phase1_ari(fit$data_info$initial_partition, truth), 4),
    " final ARI=", round(phase1_ari(fit$z_hat, truth), 4),
    " G_mode=", phase1_mode(fit$G_store),
    " seconds=", round(seconds, 2),
    "\nBridge accepted=", sum(br$accepted), "/", nrow(br),
    " mean log-ratio=", round(mean(br$log_ratio), 2),
    "\nProposed G changes=", sum(br$start_G != br$proposed_G),
    " accepted G changes=", sum(br$accepted & br$start_G != br$end_G),
    "\nG transitions in stored draws=", sum(diff(fit$G_store) != 0),
    "\nSaved G: ", paste(names(table(fit$G_store)), table(fit$G_store),
                            sep = ":", collapse = ", "), "\n", sep = "")

# Detailed objects remain in this R session: fit, br, recorder, X, truth.
