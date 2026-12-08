# Group-ReLU spectral RS-MIFA (finite) / RS-IMIFA (Pitman-Yor).
# Posterior postprocessing and model initialization. See rs_imifa_mcmc.R for the MCMC kernel.
# Relabeling uses clue; model-based initialization uses mclust.

relabel_mifa <- function(
  z_store, row_store, norm_store, q_store, eig_store,
  psi_store, mu_store, tau_store, sigma_store, mix_store, z_final
) {
  B <- nrow(z_store)
  N <- ncol(z_store)
  P <- dim(row_store)[1]
  G <- dim(row_store)[2]
  K <- dim(eig_store)[1]

  G_draw <- apply(z_store, 1, function(x) length(unique(x)))
  G_mode <- as.integer(names(which.max(table(G_draw))))
  conditioned <- which(G_draw == G_mode)

  psm <- matrix(0, N, N)
  for (b in conditioned) {
    psm <- psm + outer(z_store[b, ], z_store[b, ], "==")
  }
  psm <- psm / length(conditioned)

  loss <- vapply(conditioned, function(b) {
    sum((outer(z_store[b, ], z_store[b, ], "==") - psm)^2)
  }, numeric(1))
  reference <- z_store[conditioned[which.min(loss)], ]
  reference <- match(reference, sort(unique(reference)))
  maps <- matrix(0L, B, G)

  for (b in seq_len(B)) {
    labels <- sort(unique(z_store[b, ]))
    square <- max(length(labels), G_mode)
    counts <- matrix(0, square, square)
    counts[seq_along(labels), seq_len(G_mode)] <- table(
      factor(z_store[b, ], levels = labels),
      factor(reference, levels = seq_len(G_mode))
    )
    assignment <- as.integer(clue::solve_LSAP(counts, maximum = TRUE))
    map <- integer(G)
    map[labels] <- assignment[seq_along(labels)]
    map[setdiff(seq_len(G), labels)] <- setdiff(seq_len(G), map[labels])
    permutation <- order(map)
    maps[b, ] <- map
    z_store[b, ] <- map[z_store[b, ]]
    row_store[, , b] <- matrix(row_store[, , b], P, G)[, permutation, drop = FALSE]
    norm_store[, , b] <- matrix(norm_store[, , b], P, G)[, permutation, drop = FALSE]
    q_store[b, ] <- q_store[b, permutation]
    eig_store[, , b] <- matrix(eig_store[, , b], K, G)[, permutation, drop = FALSE]
    psi_store[, , b] <- matrix(psi_store[, , b], P, G)[, permutation, drop = FALSE]
    mu_store[, , b] <- matrix(mu_store[, , b], P, G)[, permutation, drop = FALSE]
    tau_store[, , b] <- matrix(tau_store[, , b], K, G)[, permutation, drop = FALSE]
    sigma_store[b, ] <- sigma_store[b, permutation]
    mix_store[b, ] <- mix_store[b, permutation]
  }

  labels <- sort(unique(z_final))
  square <- max(length(labels), G_mode)
  counts <- matrix(0, square, square)
  counts[seq_along(labels), seq_len(G_mode)] <- table(
    factor(z_final, levels = labels),
    factor(reference, levels = seq_len(G_mode))
  )
  assignment <- as.integer(clue::solve_LSAP(counts, maximum = TRUE))
  final_map <- integer(G)
  final_map[labels] <- assignment[seq_along(labels)]
  final_map[setdiff(seq_len(G), labels)] <- setdiff(seq_len(G), final_map[labels])

  list(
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
    z_ref = reference,
    G_mode = G_mode,
    conditioned = conditioned,
    psm = psm,
    maps = maps,
    final_map = final_map
  )
}


# For mixture="PYP", G_max is only the computational slice ceiling.
# For mixture="finite", G is the fixed number of candidate components.
group_sparse_imifa <- function(
  X, K = round(3 * log(ncol(X))),
  n_iter = 6000, burn = 2000, thin = 2,
  G_init = min(ceiling(log(nrow(X))), nrow(X) - 1L),
  G_max = max(G_init, min(nrow(X) - 1L, 80L)),
  mixture = c("PYP", "finite"), G = NULL,
  equal_weights = FALSE, mix_alpha = 1,
  pyp_concentration = 0.5, pyp_discount = 0.1, slice_rho = 0.75,
  learn_alpha = TRUE, alpha_hyper = c(2, 4),
  learn_discount = TRUE, d_hyper = c(1, 1), kappa = 0,
  init_method = "hc", init_projection = TRUE,
  label_moves = TRUE, empty_label_moves = TRUE,
  split_merge = TRUE, split_attempts = 1L,
  split_scale = 1, split_gate_floor = 0.01, split_direction_probability = 0.5,
  split_loading_proposal = c("spectral", "covariance"), split_refine = 6L,
  diagnostic = FALSE,
  nu1 = 3, nu2 = 2,
  alpha1 = 2.1, beta1 = 1, alpha2 = 3.1, beta2 = 1,
  rho1 = 3, rho2 = 2, omega1 = 3, omega2 = 2,
  a_psi = 3, bpsi_shape = 4, bpsi_rate = 2,
  mu_sd = 1, init_noise = bpsi_shape / (bpsi_rate * (a_psi - 1)),
  rank_prop = 0.99, rank_abs = 1.5,
  threshold_mean = 1.28, threshold_sd = 0.5,
  spectral_init = "pooled",
  z_init = NULL,
  truth = NULL, pip_cut = 0.5,
  seed = 200, verbose = TRUE,
  mcmc_backend = NULL, ess_sampler = NULL
) {
  set.seed(seed)

  X <- as.matrix(X)
  N <- nrow(X)
  P <- ncol(X)
  K <- min(as.integer(K), P - 1L, N - 1L)
  mixture <- match.arg(mixture)
  if (mixture == "finite") {
    if (is.null(G) || length(G) != 1L || !is.finite(G) || G != as.integer(G))
      stop("For mixture='finite', supply an integer G, e.g. G=9L.")
    G <- as.integer(G)
    stopifnot(G >= 1L, G < N, mix_alpha > 0)
    G_init <- G_max <- G
    # Indexed PYP moves have no finite-mixture MH correction; disable them.
    split_merge <- label_moves <- empty_label_moves <- FALSE
  }
  G_init <- as.integer(G_init)
  G_max <- as.integer(G_max)
  stopifnot(
    K >= 1L, n_iter > burn, thin >= 1L,
    G_init >= 1L, G_max >= G_init,
    pyp_discount >= 0, pyp_discount < 1,
    pyp_concentration > -pyp_discount,
    !learn_alpha || pyp_concentration > 0,
    !learn_discount || pyp_concentration > 0,
    split_attempts >= 1L, split_scale > 0,
    split_gate_floor > 0, split_gate_floor < 0.5,
    split_direction_probability >= 0, split_direction_probability <= 1,
    all(split_loading_proposal %in% c("spectral", "covariance")), split_refine >= 0,
    slice_rho > 0, slice_rho < 1,
    length(alpha_hyper) == 2L, all(alpha_hyper > 0),
    length(d_hyper) == 2L, all(d_hyper > 0),
    kappa >= 0, kappa <= 1,
    init_method %in% c("hc", "kmeans", "mclust", "prior")
  )
  if (is.logical(spectral_init)) spectral_init <- if (spectral_init) "pooled" else "none"
  stopifnot(spectral_init %in% c("pooled", "local", "none"))
  if (G_init > N / 5) warning("Initial partition has many small clusters.")
  if (slice_rho < 0.5) warning("A small rho may require a very large slice ceiling.")
  if (!learn_discount && pyp_discount > 0.5) warning("Fixed high PYP discount favours over-partitioning.")
  if (K > floor((P - 1) / 2)) warning("Working K exceeds the conservative factor-identifiability bound; check effective rank.")

  feature_names <- colnames(X)
  if (is.null(feature_names)) feature_names <- paste0("V", seq_len(P))

  # Use the model's uniqueness scale, not the total variance of signal rows.
  # This is essential when all P variables carry signal (e.g. P=5).
  X_init <- X
  if (init_projection || spectral_init == "pooled") {
    global_centered <- scale(X, center = TRUE, scale = FALSE)
    global_cov <- crossprod(global_centered) / (N - 1)
    global_eig <- eigen(global_cov, symmetric = TRUE)
    global_noise <- init_noise
    signal_directions <- which(global_eig$values >
      global_noise * (1 + sqrt(P / (N - 1)))^2)
    if (init_projection) {
      directions <- if (length(signal_directions)) signal_directions else seq_len(K)
      X_init <- global_centered %*% global_eig$vectors[, directions, drop = FALSE]
    }
  }

  birth_eig <- eigen(crossprod(scale(X, center = TRUE, scale = FALSE)) / (N - 1),
                     symmetric = TRUE)
  birth_directions <- which(birth_eig$values > init_noise * (1 + sqrt(P / (N - 1)))^2)
  if (!length(birth_directions)) birth_directions <- seq_len(min(K, P))
  birth_features <- scale(X, center = TRUE, scale = FALSE) %*%
    birth_eig$vectors[, birth_directions, drop = FALSE]

  z <- if (is.null(z_init)) {
    if (init_method == "hc") {
      if (!requireNamespace("mclust", quietly = TRUE))
        stop("mclust is required for init_method='hc'.")
      as.integer(mclust::hclass(
        if (ncol(X_init) >= N) mclust::hcEII(X_init) else mclust::hcVVV(X_init),
        G = G_init
      ))
    } else if (init_method == "kmeans") {
      kmeans(X_init, centers = G_init, nstart = 10)$cluster
    } else if (init_method == "mclust") {
      if (!requireNamespace("mclust", quietly = TRUE)) stop("mclust is required for init_method='mclust'.")
      mclustBIC <- mclust::mclustBIC
      mclust::Mclust(X_init, G = G_init, modelNames = "VVV",
                     prior = mclust::priorControl(), verbose = FALSE)$classification
    } else sample.int(G_init, N, replace = TRUE)
  } else {
    as.integer(factor(z_init, levels = sort(unique(z_init))))
  }
  z_initial <- z
  stopifnot(max(z) <= G_max)
  if (min(tabulate(z, G_max)[tabulate(z, G_max) > 0]) < 3L)
    warning("Initial partition contains clusters with fewer than three observations.")
  initial_pyp_concentration <- pyp_concentration
  initial_pyp_discount <- pyp_discount

  mu <- matrix(rnorm(P * G_max, 0, mu_sd), P, G_max)
  for (g in sort(unique(z))) {
    mu[, g] <- colMeans(X[z == g, , drop = FALSE])
  }
  psi_rate <- rep(bpsi_shape / bpsi_rate, P)
  psi <- matrix(
    1 / rgamma(P * G_max, a_psi, rep(psi_rate, G_max)), P, G_max
  )
  psi[, sort(unique(z))] <- init_noise

  threshold_z <- 0
  threshold <- threshold_mean
  alpha <- matrix(rnorm(P * G_max), P, G_max)
  alpha[, sort(unique(z))] <- threshold + 1

  omega <- rgamma(1, omega1, omega2)
  sigma <- rgamma(G_max, rho1, rho2)
  slab <- phi <- delta <- tau <- Lambda <- eta <- vector("list", G_max)
  # Independent slice sequence from Kalli et al. (2011), as used by IMIFA.
  xi <- (1 - slice_rho) * slice_rho^(seq_len(G_max) - 1L)

  log_tail_delta <- pgamma(
    1, alpha2, rate = beta2, lower.tail = FALSE, log.p = TRUE
  )

  for (g in seq_len(G_max)) {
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
    eta[[g]] <- matrix(0, N, K)
  }

  if (spectral_init != "none") {
    if (spectral_init == "pooled") {
      global_values <- pmax(global_eig$values[seq_len(K)] - global_noise, 0)
      global_values[global_eig$values[seq_len(K)] <=
        global_noise * (1 + sqrt(P / (N - 1)))^2] <- 0
      global_basis <- global_eig$vectors[, seq_len(K), drop = FALSE]
    }
    for (g in sort(unique(z))) {
      ind <- which(z == g)
      if (length(ind) < 2L) next
      centered <- sweep(X[ind, , drop = FALSE], 2, mu[, g], "-")
      if (spectral_init == "local") {
        S <- crossprod(centered) / (length(ind) - 1)
        eig <- eigen(S, symmetric = TRUE)
        noise <- init_noise
        values <- pmax(eig$values[seq_len(K)] - noise, 0)
        values[eig$values[seq_len(K)] <=
          noise * (1 + sqrt(P / (length(ind) - 1)))^2] <- 0
        Lambda[[g]] <- sweep(eig$vectors[, seq_len(K), drop = FALSE],
                              2, sqrt(values), "*")
      } else {
        noise <- global_noise
        projected <- centered %*% global_basis
        values <- pmax(colSums(projected^2) / (length(ind) - 1) - noise, 0)
        values[global_values == 0] <- 0
        Lambda[[g]] <- sweep(global_basis, 2, sqrt(values), "*")
      }
      alpha[, g] <- threshold + 1
      slab[[g]] <- Lambda[[g]]
      psi[, g] <- noise
    }
  }

  # A backend may be replaced without changing initialization or postprocessing.
  # It must implement: backend(X, state, control, ess_sampler)
  #                  -> list(state = ..., draws = ..., diagnostics = ...).
  if (is.null(mcmc_backend)) {
    if (!exists("rs_imifa_mcmc_current", mode = "function"))
      stop("Source R/rs_imifa_mcmc.R before calling group_sparse_imifa().")
    mcmc_backend <- rs_imifa_mcmc_current
  }
  if (is.null(ess_sampler)) {
    if (!exists("ESS.Gibbs", mode = "function"))
      stop("Source R/rs_imifa_mcmc.R to load the default ESS sampler.")
    ess_sampler <- ESS.Gibbs
  }
  stopifnot(is.function(mcmc_backend), is.function(ess_sampler))

  keep <- seq.int(burn + 1L, n_iter, by = thin)
  B <- length(keep)
  chain <- mcmc_backend(
    X = X,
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
    control = list(
      K = K,
      G_max = G_max,
      mixture = mixture,
      equal_weights = equal_weights,
      mix_alpha = mix_alpha,
      n_iter = n_iter,
      keep = keep,
      B = B,
      learn_alpha = learn_alpha,
      alpha_hyper = alpha_hyper,
      learn_discount = learn_discount,
      d_hyper = d_hyper,
      kappa = kappa,
      slice_rho = slice_rho,
      diagnostic = diagnostic,
      nu1 = nu1,
      nu2 = nu2,
      alpha1 = alpha1,
      beta1 = beta1,
      alpha2 = alpha2,
      beta2 = beta2,
      rho1 = rho1,
      rho2 = rho2,
      omega1 = omega1,
      omega2 = omega2,
      a_psi = a_psi,
      bpsi_shape = bpsi_shape,
      bpsi_rate = bpsi_rate,
      mu_sd = mu_sd,
      threshold_mean = threshold_mean,
      threshold_sd = threshold_sd,
      rank_prop = rank_prop,
      rank_abs = rank_abs,
      split_merge = split_merge,
      split_attempts = split_attempts,
      split_scale = split_scale,
      split_gate_floor = split_gate_floor,
      split_direction_probability = split_direction_probability,
      split_loading_proposal = split_loading_proposal,
      split_refine = split_refine,
      label_moves = label_moves,
      empty_label_moves = empty_label_moves,
      verbose = verbose,
      xi = xi,
      log_tail_delta = log_tail_delta,
      birth_features = birth_features
    ),
    ess_sampler = ess_sampler
  )
  stopifnot(is.list(chain), all(c("state", "draws", "diagnostics") %in% names(chain)))
  z <- chain$state$z
  mu <- chain$state$mu
  psi <- chain$state$psi
  psi_rate <- chain$state$psi_rate
  threshold_z <- chain$state$threshold_z
  threshold <- chain$state$threshold
  alpha <- chain$state$alpha
  omega <- chain$state$omega
  sigma <- chain$state$sigma
  slab <- chain$state$slab
  phi <- chain$state$phi
  delta <- chain$state$delta
  tau <- chain$state$tau
  Lambda <- chain$state$Lambda
  eta <- chain$state$eta
  pyp_concentration <- chain$state$pyp_concentration
  pyp_discount <- chain$state$pyp_discount
  z_store <- chain$draws$z_store
  row_store <- chain$draws$row_store
  norm_store <- chain$draws$norm_store
  q_store <- chain$draws$q_store
  eig_store <- chain$draws$eig_store
  psi_store <- chain$draws$psi_store
  mu_store <- chain$draws$mu_store
  tau_store <- chain$draws$tau_store
  sigma_store <- chain$draws$sigma_store
  mix_store <- chain$draws$mix_store
  stick_store <- chain$draws$stick_store
  slice_store <- chain$draws$slice_store
  slice_min_store <- chain$draws$slice_min_store
  tail_mass_store <- chain$draws$tail_mass_store
  omega_store <- chain$draws$omega_store
  threshold_store <- chain$draws$threshold_store
  alpha_pyp_store <- chain$draws$alpha_pyp_store
  discount_store <- chain$draws$discount_store
  move_accept <- chain$draws$move_accept
  alpha_accept <- chain$draws$alpha_accept
  discount_accept <- chain$draws$discount_accept
  cap_hits <- chain$draws$cap_hits
  covariance_draws <- chain$draws$covariance_draws
  state_prefix_store <- chain$draws$state_prefix_store
  stick <- chain$draws$stick
  mix <- chain$draws$mix
  component_id <- chain$diagnostics$component_id
  birth_events <- chain$diagnostics$birth_events
  iteration_diagnostics <- chain$diagnostics$iteration_diagnostics
  split_diagnostics <- chain$diagnostics$split_diagnostics
  best_split_proposal <- chain$diagnostics$best_split_proposal

  post <- relabel_mifa(
    z_store, row_store, norm_store, q_store, eig_store,
    psi_store, mu_store, tau_store, sigma_store, mix_store, z
  )
  if (mean(cap_hits[keep]) > 0)
    warning("Slice proposal set reached G_max; increase G_max to assess tail bias.")
  stick_final_raw <- stick
  order_final <- order(post$final_map)

  z <- post$final_map[z]
  mu <- mu[, order_final, drop = FALSE]
  psi <- psi[, order_final, drop = FALSE]
  alpha <- alpha[, order_final, drop = FALSE]
  mix <- mix[order_final]
  sigma <- sigma[order_final]
  slab <- slab[order_final]
  Lambda <- Lambda[order_final]
  phi <- phi[order_final]
  delta <- delta[order_final]
  tau <- tau[order_final]
  eta <- eta[order_final]

  z_hat_reference <- post$z_ref
  truth_map <- seq_len(G_max)
  z_true <- NULL
  G_true <- NULL

  if (!is.null(truth) && !is.null(truth$z_true)) {
    z_true <- as.integer(factor(
      truth$z_true, levels = sort(unique(truth$z_true))
    ))
    G_true <- length(unique(z_true))
    labels <- sort(unique(z_hat_reference))
    square <- max(length(labels), G_true)
    counts <- matrix(0, square, square)
    counts[seq_along(labels), seq_len(G_true)] <- table(
      factor(z_hat_reference, levels = labels),
      factor(z_true, levels = seq_len(G_true))
    )
    assignment <- as.integer(clue::solve_LSAP(counts, maximum = TRUE))
    truth_map <- integer(G_max)
    truth_map[labels] <- assignment[seq_along(labels)]
    truth_map[setdiff(seq_len(G_max), labels)] <-
      setdiff(seq_len(G_max), truth_map[labels])
    truth_order <- order(truth_map)

    post$z_store <- matrix(truth_map[post$z_store], B, N)
    post$row_store <- post$row_store[, truth_order, , drop = FALSE]
    post$norm_store <- post$norm_store[, truth_order, , drop = FALSE]
    post$q_store <- post$q_store[, truth_order, drop = FALSE]
    post$eig_store <- post$eig_store[, truth_order, , drop = FALSE]
    post$psi_store <- post$psi_store[, truth_order, , drop = FALSE]
    post$mu_store <- post$mu_store[, truth_order, , drop = FALSE]
    post$tau_store <- post$tau_store[, truth_order, , drop = FALSE]
    post$sigma_store <- post$sigma_store[, truth_order, drop = FALSE]
    post$mix_store <- post$mix_store[, truth_order, drop = FALSE]
    post$z_ref <- truth_map[post$z_ref]

    z <- truth_map[z]
    mu <- mu[, truth_order, drop = FALSE]
    psi <- psi[, truth_order, drop = FALSE]
    alpha <- alpha[, truth_order, drop = FALSE]
    mix <- mix[truth_order]
    sigma <- sigma[truth_order]
    slab <- slab[truth_order]
    Lambda <- Lambda[truth_order]
    phi <- phi[truth_order]
    delta <- delta[truth_order]
    tau <- tau[truth_order]
    eta <- eta[truth_order]
  }

  # Within-cluster summaries use only draws at modal G where the component exists.
  size_store <- t(vapply(seq_len(B), function(b) {
    tabulate(post$z_store[b, ], G_max)
  }, integer(G_max)))
  occupied_store <- size_store > 0
  G_store <- rowSums(occupied_store)
  G_mode <- post$G_mode
  inferential <- G_store == G_mode

  row_pip <- row_norm <- psi_mean <- mu_mean <- matrix(
    NA_real_, P, G_max
  )
  eigen_mean <- tau_mean <- matrix(NA_real_, K, G_max)
  q_hat_all <- rep(NA_integer_, G_max)

  for (g in seq_len(G_max)) {
    retained <- which(inferential & occupied_store[, g])
    if (!length(retained)) next
    row_pip[, g] <- rowMeans(matrix(
      post$row_store[, g, retained], P, length(retained)
    ))
    row_norm[, g] <- rowMeans(matrix(
      post$norm_store[, g, retained], P, length(retained)
    ))
    psi_mean[, g] <- rowMeans(matrix(
      post$psi_store[, g, retained], P, length(retained)
    ))
    mu_mean[, g] <- rowMeans(matrix(
      post$mu_store[, g, retained], P, length(retained)
    ))
    eigen_mean[, g] <- rowMeans(matrix(
      post$eig_store[, g, retained], K, length(retained)
    ))
    tau_mean[, g] <- rowMeans(matrix(
      post$tau_store[, g, retained], K, length(retained)
    ))
    q_values <- post$q_store[retained, g]
    q_hat_all[g] <- as.integer(names(which.max(table(q_values))))
  }

  z_hat <- post$z_ref
  reported <- sort(unique(z_hat))
  cluster_names <- paste0("cluster_", seq_len(G_max))
  rownames(row_pip) <- rownames(row_norm) <- rownames(psi_mean) <-
    rownames(mu_mean) <- feature_names
  colnames(row_pip) <- colnames(row_norm) <- colnames(psi_mean) <-
    colnames(mu_mean) <- cluster_names
  rownames(eigen_mean) <- rownames(tau_mean) <- paste0("factor_", seq_len(K))
  colnames(eigen_mean) <- colnames(tau_mean) <- cluster_names
  colnames(post$q_store) <- colnames(post$sigma_store) <-
    colnames(post$mix_store) <- cluster_names

  q_summary <- data.frame(
    cluster = reported,
    occupied_probability = colMeans(occupied_store)[reported],
    mean_size = colMeans(size_store)[reported],
    dahl_size = tabulate(z_hat, G_max)[reported],
    q_mean = vapply(reported, function(g) {
      mean(post$q_store[inferential & occupied_store[, g], g])
    }, numeric(1)),
    q_median = vapply(reported, function(g) {
      median(post$q_store[inferential & occupied_store[, g], g])
    }, numeric(1)),
    q_mode = q_hat_all[reported]
  )
  if (!is.null(truth) && !is.null(truth$q)) {
    q_summary$q_true <- ifelse(
      q_summary$cluster <= length(truth$q),
      truth$q[pmin(q_summary$cluster, length(truth$q))], NA
    )
    q_summary$correct <- q_summary$q_mode == q_summary$q_true
  }

  G_summary <- data.frame(
    mean = mean(G_store),
    sd = sd(G_store),
    q025 = unname(quantile(G_store, 0.025)),
    median = median(G_store),
    q975 = unname(quantile(G_store, 0.975)),
    mode = G_mode,
    dahl = length(reported),
    conditioned_draws = sum(inferential),
    truth = if (is.null(G_true)) NA_integer_ else G_true
  )
  G_distribution <- data.frame(
    G = as.integer(names(table(G_store))),
    probability = as.numeric(prop.table(table(G_store)))
  )
  component_summary <- data.frame(
    cluster = seq_len(G_max),
    occupied_probability = colMeans(occupied_store),
    occupied_probability_at_mode = colMeans(occupied_store[inferential, , drop = FALSE]),
    mean_size = colMeans(size_store),
    mean_size_when_occupied = vapply(seq_len(G_max), function(g) {
      if (any(occupied_store[, g])) {
        mean(size_store[occupied_store[, g], g])
      } else NA_real_
    }, numeric(1)),
    dahl_size = tabulate(z_hat, G_max),
    weight_mean = colMeans(post$mix_store)
  )

  confusion <- NULL
  RI <- ARI <- accuracy <- NA_real_
  if (!is.null(z_true)) {
    confusion <- table(
      truth = factor(z_true, levels = seq_len(G_true)),
      estimate = factor(z_hat, levels = reported)
    )
    same_both <- sum(confusion * (confusion - 1) / 2)
    same_truth <- sum(rowSums(confusion) * (rowSums(confusion) - 1) / 2)
    same_estimate <- sum(colSums(confusion) * (colSums(confusion) - 1) / 2)
    total_pairs <- N * (N - 1) / 2
    different_both <- total_pairs - same_truth - same_estimate + same_both
    expected <- same_truth * same_estimate / total_pairs
    maximum <- (same_truth + same_estimate) / 2
    RI <- (same_both + different_both) / total_pairs
    ARI <- (same_both - expected) / (maximum - expected)
    accuracy <- mean(z_hat == z_true)
  }

  gamma_true <- if (!is.null(truth) && !is.null(truth$gamma_true)) {
    as.matrix(truth$gamma_true) != 0
  } else NULL

  reported_names <- paste0("cluster_", reported)
  selected_rows <- setNames(vector("list", length(reported)), reported_names)
  true_active_rows <- selected_true_rows <- false_positive_rows <-
    false_negative_rows <- setNames(
      vector("list", length(reported)), reported_names
    )
  row_summary <- vector("list", length(reported))

  for (r in seq_along(reported)) {
    g <- reported[r]
    selected <- row_pip[, g] >= pip_cut
    selected_rows[[r]] <- which(selected)
    has_truth <- !is.null(gamma_true) && g <= ncol(gamma_true)
    active <- if (has_truth) gamma_true[, g] else selected
    noise <- !active
    q_reference <- if (!is.null(truth) && !is.null(truth$q) &&
                       g <= length(truth$q)) {
      truth$q[g]
    } else q_hat_all[g]
    total_energy <- sum(eigen_mean[, g])
    tail_energy <- if (q_reference >= K || total_energy == 0) {
      0
    } else {
      sum(eigen_mean[(q_reference + 1L):K, g]) / total_energy
    }

    TP <- TN <- FP <- FN <- NA_integer_
    selection_accuracy <- precision <- recall <- specificity <- F1 <- NA_real_
    if (has_truth) {
      TP <- sum(selected & active)
      TN <- sum(!selected & noise)
      FP <- sum(selected & noise)
      FN <- sum(!selected & active)
      selection_accuracy <- (TP + TN) / P
      precision <- if (TP + FP == 0) NA_real_ else TP / (TP + FP)
      recall <- if (TP + FN == 0) NA_real_ else TP / (TP + FN)
      specificity <- if (TN + FP == 0) NA_real_ else TN / (TN + FP)
      F1 <- if (2 * TP + FP + FN == 0) {
        NA_real_
      } else {
        2 * TP / (2 * TP + FP + FN)
      }
      true_active_rows[[r]] <- which(active)
      selected_true_rows[[r]] <- which(selected & active)
      false_positive_rows[[r]] <- which(selected & noise)
      false_negative_rows[[r]] <- which(!selected & active)
    }

    row_summary[[r]] <- data.frame(
      cluster = g,
      occupied_probability = mean(occupied_store[, g]),
      selected_n = sum(selected),
      true_active_n = if (has_truth) sum(active) else NA_integer_,
      TP = TP, TN = TN, FP = FP, FN = FN,
      selection_accuracy = selection_accuracy,
      precision = precision,
      recall = recall,
      specificity = specificity,
      F1 = F1,
      active_PIP = if (any(active)) mean(row_pip[active, g]) else NA_real_,
      noise_PIP = if (any(noise)) mean(row_pip[noise, g]) else NA_real_,
      active_norm = if (any(active)) mean(row_norm[active, g]) else NA_real_,
      noise_norm = if (any(noise)) mean(row_norm[noise, g]) else NA_real_,
      active_psi = if (any(active)) mean(psi_mean[active, g]) else NA_real_,
      noise_psi = if (any(noise)) mean(psi_mean[noise, g]) else NA_real_,
      tail_energy = tail_energy
    )
  }
  row_summary <- do.call(rbind, row_summary)

  omega_summary <- data.frame(
    mean = mean(omega_store),
    sd = sd(omega_store),
    q025 = unname(quantile(omega_store, 0.025)),
    median = median(omega_store),
    q975 = unname(quantile(omega_store, 0.975)),
    final = omega
  )
  threshold_summary <- data.frame(
    mean = mean(threshold_store),
    sd = sd(threshold_store),
    q025 = unname(quantile(threshold_store, 0.025)),
    median = median(threshold_store),
    q975 = unname(quantile(threshold_store, 0.975)),
    final = threshold
  )
  sigma_summary <- do.call(rbind, lapply(reported, function(g) {
    values <- post$sigma_store[inferential & occupied_store[, g], g]
    data.frame(
      cluster = g,
      mean = mean(values), sd = sd(values),
      q025 = unname(quantile(values, 0.025)),
      median = median(values),
      q975 = unname(quantile(values, 0.975)),
      final = sigma[g]
    )
  }))

  tau_final <- delta_final <- matrix(0, K, length(reported))
  for (r in seq_along(reported)) {
    g <- reported[r]
    tau_final[, r] <- tau[[g]]
    delta_final[, r] <- delta[[g]]
  }
  rownames(tau_final) <- rownames(delta_final) <- paste0("factor_", seq_len(K))
  colnames(tau_final) <- colnames(delta_final) <- reported_names

  Sigma_final <- Sigma_posterior <- column_diagnostics <- vector("list", length(reported))
  covariance_summary <- vector("list", length(reported))
  names(Sigma_final) <- names(Sigma_posterior) <-
    names(column_diagnostics) <- reported_names

  for (r in seq_along(reported)) {
    g <- reported[r]
    Sigma_final[[r]] <- tcrossprod(Lambda[[g]]) + diag(psi[, g])
    retained <- which(inferential & occupied_store[, g])
    Sigma_posterior[[r]] <- matrix(0, P, P)
    for (b in retained) {
      raw_g <- which(truth_map[post$maps[b, ]] == g)
      draw <- covariance_draws[[b]][[raw_g]]
      Sigma_posterior[[r]] <- Sigma_posterior[[r]] + diag(draw$psi, P)
      rows <- draw$rows
      if (length(rows)) Sigma_posterior[[r]][rows, rows] <-
        Sigma_posterior[[r]][rows, rows] + tcrossprod(draw$L)
    }
    Sigma_posterior[[r]] <- Sigma_posterior[[r]] / length(retained)
    active <- if (!is.null(gamma_true) && g <= ncol(gamma_true)) {
      gamma_true[, g]
    } else {
      row_pip[, g] >= pip_cut
    }
    fitted_block <- Sigma_posterior[[r]][active, active, drop = FALSE]
    fitted_offdiag <- if (sum(active) > 1L) {
      mean(abs(fitted_block[row(fitted_block) != col(fitted_block)]))
    } else NA_real_
    fitted_diagonal <- if (sum(active) > 0L) {
      mean(diag(fitted_block))
    } else NA_real_

    true_eigen <- true_block <- NULL
    true_offdiag <- true_diagonal <- NA_real_
    if (!is.null(truth) && !is.null(truth$Lambda) &&
        !is.null(truth$psi) && g <= length(truth$Lambda)) {
      psi_true <- if (length(truth$psi) == 1L) {
        rep(truth$psi, P)
      } else if (is.matrix(truth$psi)) {
        truth$psi[, g]
      } else {
        truth$psi
      }
      true_eigen <- svd(
        truth$Lambda[[g]] / sqrt(psi_true), nu = 0, nv = 0
      )$d^2
    }
    if (!is.null(truth) && !is.null(truth$Sigma) &&
        g <= length(truth$Sigma) && any(active)) {
      true_block <- truth$Sigma[[g]][active, active, drop = FALSE]
      true_offdiag <- if (sum(active) > 1L) {
        mean(abs(true_block[row(true_block) != col(true_block)]))
      } else NA_real_
      true_diagonal <- mean(diag(true_block))
    }

    column_diagnostics[[r]] <- list(
      q_mean = q_summary$q_mean[r],
      q_median = q_summary$q_median[r],
      q_mode = q_summary$q_mode[r],
      q_true = if (!is.null(truth) && !is.null(truth$q) &&
                   g <= length(truth$q)) truth$q[g] else NULL,
      tail_energy = row_summary$tail_energy[r],
      fitted_eigenvalues = eigen_mean[, g],
      true_eigenvalues = true_eigen,
      tau_posterior_mean = tau_mean[, g],
      tau_final = tau[[g]],
      active_covariance_fitted = fitted_block,
      active_covariance_true = true_block
    )
    covariance_summary[[r]] <- data.frame(
      cluster = g,
      mean_abs_offdiag_true = true_offdiag,
      mean_abs_offdiag_fitted = fitted_offdiag,
      mean_diagonal_true = true_diagonal,
      mean_diagonal_fitted = fitted_diagonal
    )
  }
  covariance_summary <- do.call(rbind, covariance_summary)

  truth_info <- NULL
  if (!is.null(truth)) {
    truth_info <- list(
      cluster_sizes = if (!is.null(z_true)) tabulate(z_true, G_true) else NULL,
      q = truth$q,
      active_rows = if (!is.null(gamma_true)) {
        lapply(seq_len(ncol(gamma_true)), function(g) which(gamma_true[, g]))
      } else NULL,
      loadings = truth$loadings,
      psi = truth$psi,
      covariance_distance = truth$covariance_distance,
      seed = truth$seed
    )
  }

  list(
    model = if (mixture == "finite") {
      if (equal_weights) "Group-ReLU spectral MIFA with fixed equal weights"
      else "Group-ReLU spectral MIFA with finite Dirichlet mixture"
    } else "Group-ReLU spectral IMIFA with PYP slice sampling",
    iteration_diagnostics = iteration_diagnostics,
    split_diagnostics = if(length(split_diagnostics)) do.call(rbind, split_diagnostics) else NULL,
    best_split_proposal = best_split_proposal,
    birth_events = transform(birth_events, lifetime =
      ifelse(is.na(death), n_iter + 1L, death) - born,
      right_censored = is.na(death)),
    call = match.call(),
    settings = list(
      mixture = mixture, G = if (mixture == "finite") G else NULL,
      equal_weights = if (mixture == "finite") equal_weights else NULL,
      mix_alpha = if (mixture == "finite") mix_alpha else NULL,
      K = K, G_init = G_init, G_max = G_max,
      n_iter = n_iter, burn = burn, thin = thin,
      retained_draws = B, pip_cut = pip_cut,
      rank_prop = rank_prop, rank_abs = rank_abs,
      pyp_concentration_initial = initial_pyp_concentration,
      pyp_discount_initial = initial_pyp_discount,
      learn_alpha = learn_alpha, alpha_hyper = alpha_hyper,
      learn_discount = learn_discount, d_hyper = d_hyper, kappa = kappa,
      init_method = if (is.null(z_init)) init_method else "user",
      init_projection = init_projection, init_noise = init_noise,
      label_moves = label_moves, empty_label_moves = empty_label_moves,
      split_merge = split_merge,
      split_attempts = split_attempts, split_scale = split_scale,
      split_gate_floor = split_gate_floor,
      split_direction_probability = split_direction_probability,
      split_loading_proposal = split_loading_proposal, split_refine = split_refine,
      diagnostic = diagnostic,
      slice_rho = slice_rho,
      nu1 = nu1, nu2 = nu2,
      alpha1 = alpha1, beta1 = beta1,
      alpha2 = alpha2, beta2 = beta2,
      rho1 = rho1, rho2 = rho2,
      omega1 = omega1, omega2 = omega2,
      a_psi = a_psi, bpsi_shape = bpsi_shape, bpsi_rate = bpsi_rate,
      mu_sd = mu_sd,
      threshold_mean = threshold_mean, threshold_sd = threshold_sd,
      spectral_init = spectral_init,
      seed = seed
    ),
    data_info = list(
      N = N, P = P, K = K, G_init = length(unique(z_initial)),
      G_max = G_max, posterior_mode_G = G_mode,
      dahl_G = length(reported),
      feature_names = feature_names,
      initial_cluster_sizes = table(z_initial),
      initial_partition = z_initial,
      initial_projection_dimension = ncol(X_init),
      estimated_cluster_sizes = setNames(
        tabulate(z_hat, G_max)[reported], reported_names
      ),
      final_state_cluster_sizes = table(z)
    ),
    truth_info = truth_info,
    clustering = list(
      G_summary = G_summary,
      G_distribution = G_distribution,
      RI = RI, ARI = ARI, accuracy = accuracy,
      confusion_matrix = confusion,
      estimated_cluster_sizes = setNames(
        tabulate(z_hat, G_max)[reported], reported_names
      ),
      true_cluster_sizes = if (!is.null(z_true)) {
        tabulate(z_true, G_true)
      } else NULL
    ),
    finite_mixture = if (mixture == "finite") list(
      G = G, equal_weights = equal_weights, mix_alpha = mix_alpha,
      weight_mean = colMeans(post$mix_store),
      occupied_G = G_summary
    ) else NULL,
    pyp = if (mixture == "PYP") list(
      concentration = pyp_concentration,
      discount = pyp_discount,
      alpha_store = alpha_pyp_store,
      discount_store = discount_store,
      alpha_summary = c(mean = mean(alpha_pyp_store),
                        median = median(alpha_pyp_store), final = pyp_concentration),
      discount_summary = c(mean = mean(discount_store),
                           median = median(discount_store), final = pyp_discount,
                           spike_probability = mean(discount_store == 0)),
      move_acceptance = c(fixed_sticks = mean(move_accept %% 10L == 1L),
                          adjacent_sticks = mean(move_accept %% 100L >= 10L),
                          adjacent_empty = mean(move_accept >= 100L)),
      alpha_acceptance = mean(alpha_accept),
      discount_acceptance = mean(discount_accept),
      slice_rho = slice_rho,
      xi = xi,
      G_summary = G_summary,
      G_distribution = G_distribution,
      component_summary = component_summary,
      slice_summary = data.frame(
        mean = mean(slice_store),
        median = median(slice_store),
        max = max(slice_store),
        cap_hit_probability = mean(cap_hits[keep]),
        mean_tail_mass = mean(tail_mass_store)
      )
    ) else NULL,
    factor_summary = q_summary,
    row_summary = row_summary,
    selected_rows = selected_rows,
    true_active_rows = if (!is.null(gamma_true)) true_active_rows else NULL,
    selected_true_rows = if (!is.null(gamma_true)) selected_true_rows else NULL,
    false_positive_rows = if (!is.null(gamma_true)) false_positive_rows else NULL,
    false_negative_rows = if (!is.null(gamma_true)) false_negative_rows else NULL,
    global_shrinkage = list(
      omega = omega_summary,
      threshold = threshold_summary,
      sigma = sigma_summary,
      tau_posterior_mean = tau_mean[, reported, drop = FALSE],
      tau_final = tau_final,
      delta_final = delta_final
    ),
    column_diagnostics = column_diagnostics,
    covariance_summary = covariance_summary,
    row_pip = row_pip[, reported, drop = FALSE],
    row_norm = row_norm[, reported, drop = FALSE],
    selected = row_pip[, reported, drop = FALSE] >= pip_cut,
    mu_mean = mu_mean[, reported, drop = FALSE],
    psi_mean = psi_mean[, reported, drop = FALSE],
    eigen_mean = eigen_mean[, reported, drop = FALSE],
    tau_mean = tau_mean[, reported, drop = FALSE],
    z_store = post$z_store,
    G_store = G_store,
    slice_store = slice_store,
    state_prefix_store = state_prefix_store,
    occupied_store = occupied_store,
    inferential_draws = inferential,
    size_store = size_store,
    row_store = post$row_store,
    norm_store = post$norm_store,
    q_store = post$q_store,
    eigen_store = post$eig_store,
    psi_store = post$psi_store,
    mu_store = post$mu_store,
    tau_store = post$tau_store,
    sigma_store = post$sigma_store,
    mix_store = post$mix_store,
    stick_store_raw = stick_store,
    slice_min_store = slice_min_store,
    tail_mass_store = tail_mass_store,
    omega_store = omega_store,
    threshold_store = threshold_store,
    z_hat = z_hat,
    z = z,
    z_ref = post$z_ref,
    psm = post$psm,
    label_maps = post$maps,
    truth_map = truth_map,
    reported_clusters = reported,
    q_hat = setNames(q_hat_all[reported], reported_names),
    Sigma = Sigma_posterior,
    Sigma_final = Sigma_final,
    Lambda = Lambda,
    slab = slab,
    phi = phi,
    delta = delta,
    tau = tau,
    sigma = sigma,
    omega = omega,
    psi_rate = psi_rate,
    alpha = alpha,
    activation = pmax(alpha - threshold, 0),
    alpha0 = threshold,
    mu = mu,
    psi = psi,
    mix = mix,
    stick_raw = stick_final_raw,
    eta = eta
  )
}

# Compatibility entrypoint for a finite RS-MIFA with a specified G.
group_sparse_mifa <- function(X, G, ...) {
  group_sparse_imifa(X = X, mixture = "finite", G = G, ...)
}
