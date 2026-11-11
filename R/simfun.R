# Unified RS-IMIFA simulation data generator and optional original benchmark driver.
# simfun_study() replaces the overlapping implementation in historical simfun.R;
# test_sparse_imifa_simulation() is retained verbatim for optional IMIFA comparisons.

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

# All methods see the same X in each scenario; neither fit sees the truth.
# For the no-noise p=5 control, q and covariance errors are descriptive only:
# q=(2,3,4) exceeds the factor-analysis identifiability bound at p=5.
test_sparse_imifa_simulation <- function(
  n_iter = 6000L, burn = 2000L, thin = 2L,
  p = c(5L, 20L, 60L, 150L, 240L),
  K = 8L, G_init = NULL, G_max = 80L,
  init_method = "hc", init_projection = TRUE, spectral_init = "pooled",
  split_merge = TRUE, native_kappa = 0,
  pyp_concentration = 0.5, pyp_discount = 0.1,
  data_seed = 200L, fit_seed = 700L,
  methods = c("rs_learned", "native_learned", "oracle_union_imifa"),
  keep_fits = FALSE, verbose = FALSE, scenario_filter = NULL
) {
  methods <- match.arg(methods, c("rs_learned", "native_learned", "rs_fixed", "native_fixed",
                                  "rs_matched", "native_matched", "oracle_union_imifa"),
                       several.ok = TRUE)
  stopifnot(n_iter > burn, thin >= 1, pyp_discount > 0, pyp_discount < 1,
            pyp_concentration > -pyp_discount,
            all(p %in% c(5L, 20L, 60L, 150L, 240L)), G_max >= 1L)
  if (any(startsWith(methods, "rs_"))) {
    stopifnot(exists("group_sparse_imifa", mode = "function"))
  }
  if (any(startsWith(methods, "native_") | methods == "oracle_union_imifa")) {
    stopifnot(requireNamespace("IMIFA", quietly = TRUE))
  }
  stopifnot(requireNamespace("clue", quietly = TRUE))

  # Baseline is generated once at p=240. Every smaller X is a column prefix.
  master <- simfun_study(n = 50, p = 240, q = c(2, 3, 4), active = 5,
                         loadings = c(2, 4, 6), seed = data_seed)
  if (is.null(G_init)) G_init <- ceiling(log(nrow(master$X)))
  stopifnot(G_init <= G_max)
  subset_data <- function(sim, columns) {
    sim$X <- sim$X[, columns, drop = FALSE]
    sim$X_cluster <- lapply(sim$X_cluster, function(x) x[, columns, drop = FALSE])
    sim$noise <- lapply(sim$noise, function(x) x[, columns, drop = FALSE])
    sim$Lambda <- lapply(sim$Lambda, function(x) x[columns, , drop = FALSE])
    sim$Sigma <- lapply(sim$Sigma, function(x) x[columns, columns, drop = FALSE])
    sim$gamma_true <- sim$gamma_true[columns, , drop = FALSE]
    sim$p <- length(columns)
    sim$active <- lapply(seq_len(sim$G), function(g) which(sim$gamma_true[, g] == 1L))
    sim$covariance_distance <- outer(seq_len(sim$G), seq_len(sim$G),
      Vectorize(function(g, h) sqrt(sum((sim$Sigma[[g]] - sim$Sigma[[h]])^2))))
    sim
  }
  baseline <- subset_data(master, seq_len(60L))
  scenarios <- c(
    setNames(lapply(p, function(d) subset_data(master, seq_len(d))),
             paste0("dimension_p", p)),
    list(
      partial_overlap = simfun_study(
        n = 50, p = 60, q = c(2, 3, 4),
        active = list(1:5, c(1, 2, 6, 7, 8), c(1, 2, 9, 10, 11)),
        loadings = c(2, 4, 6), seed = data_seed + 1L),
      unequal_support = simfun_study(
        n = 50, p = 60, q = c(2, 3, 4),
        active = list(1:5, 1:10, 1:15),
        loadings = c(2, 4, 6), equal_energy = TRUE,
        seed = data_seed + 2L),
      imbalanced_75_50_25 = simfun_study(
        n = c(75, 50, 25), p = 60, q = c(2, 3, 4), active = 5,
        loadings = c(2, 4, 6), seed = data_seed + 3L),
      five_clusters = simfun_study(
        n = rep(30, 5), p = 60, q = 1:5, active = 5,
        loadings = 2:6, seed = data_seed + 4L)
    )
  )
  # Use the exact same object for the baseline in all three sections.
  if (60L %in% p) scenarios$dimension_p60 <- baseline
  blocks <- c(rep("irrelevant_dimensions", length(p)),
              "support_structure", "support_structure",
              "pyp_cluster_stress", "pyp_cluster_stress")

  if (!is.null(scenario_filter)) {
    selected_scenarios <- names(scenarios) %in% scenario_filter
    scenarios <- scenarios[selected_scenarios]
    blocks <- blocks[selected_scenarios]
  }
  score_partition <- function(z_true, z_hat) {
    tab <- table(z_true, z_hat)
    both <- sum(choose(tab, 2))
    same_t <- sum(choose(rowSums(tab), 2))
    same_e <- sum(choose(colSums(tab), 2))
    total <- choose(length(z_true), 2)
    expected <- same_t * same_e / total
    ari <- if (0.5 * (same_t + same_e) == expected) NA_real_ else
      (both - expected) / (0.5 * (same_t + same_e) - expected)
    # Truth is used here solely to evaluate the fit, not to initialise it.
    square <- matrix(0, max(nrow(tab), ncol(tab)), max(nrow(tab), ncol(tab)))
    square[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
    match_est <- as.integer(clue::solve_LSAP(square, maximum = TRUE))[
      seq_len(nrow(tab))]
    accuracy <- sum(square[cbind(seq_len(nrow(tab)), match_est)]) / length(z_true)
    list(ARI = ari, accuracy = accuracy, match_est = match_est)
  }
  score_rows <- function(pip, gamma) {
    if (is.null(pip)) return(c(F1 = NA_real_, TPR = NA_real_,
                                FPR = NA_real_, AUPRC = NA_real_))
    selected <- pip >= 0.5
    TP <- sum(selected & gamma == 1L)
    FP <- sum(selected & gamma == 0L)
    FN <- sum(!selected & gamma == 1L)
    ord <- order(pip, decreasing = TRUE)
    groups <- split(gamma[ord], cumsum(c(TRUE, diff(pip[ord]) != 0)))
    positives <- vapply(groups, sum, numeric(1))
    counts <- lengths(groups)
    auprc <- sum(positives * cumsum(positives) / cumsum(counts)) / sum(gamma)
    c(F1 = 2 * TP / (2 * TP + FP + FN), TPR = TP / sum(gamma),
      FPR = if (sum(gamma == 0L)) FP / sum(gamma == 0L) else NA_real_,
      AUPRC = auprc)
  }

  results <- vector("list", length(scenarios) * length(methods))
  details <- if (keep_fits) vector("list", length(results)) else NULL
  row <- 0L
  for (s in seq_along(scenarios)) {
    sim <- scenarios[[s]]
    name <- names(scenarios)[s]
    # External X-only initialization, generated ONCE for the matched pair.
    z_external <- NULL
    if (any(grepl("matched|fixed", methods))) {
      X_initial <- sim$X
      if (init_projection) {
        E <- eigen(cov(X_initial), symmetric = TRUE)
        directions <- which(E$values > (1 + sqrt(ncol(X_initial) / (nrow(X_initial) - 1)))^2)
        if (!length(directions)) directions <- seq_len(min(K, ncol(X_initial) - 1L))
        X_initial <- scale(X_initial, center = TRUE, scale = FALSE) %*%
          E$vectors[, directions, drop = FALSE]
      }
      set.seed(fit_seed)
      z_external <- if (init_method == "hc") as.integer(mclust::hclass(
        if (ncol(X_initial) >= nrow(X_initial)) mclust::hcEII(X_initial) else mclust::hcVVV(X_initial),
        G = G_init)) else if (init_method == "kmeans") {
          kmeans(X_initial, G_init, nstart = 10)$cluster
        } else stop("Matched initialization supports hc or kmeans.")
    }
    for (method in methods) {
      row <- row + 1L
      if (verbose) message(name, ": ", method)
      X_fit <- if (method == "oracle_union_imifa") {
        sim$X[, which(rowSums(sim$gamma_true) > 0), drop = FALSE]
      } else sim$X
      start <- proc.time()[[3L]]
      fixed_pyp <- grepl("fixed", method)
      if (startsWith(method, "rs_")) {
        set.seed(fit_seed)
        fit <- group_sparse_imifa(
          X = X_fit, K = K, n_iter = n_iter, burn = burn, thin = thin,
          G_init = G_init, G_max = G_max,
          pyp_concentration = pyp_concentration,
          pyp_discount = pyp_discount,
          learn_alpha = !fixed_pyp, learn_discount = !fixed_pyp, kappa = 0,
          init_method = init_method, init_projection = init_projection,
          spectral_init = spectral_init, split_merge = split_merge,
          z_init = if (method %in% c("rs_matched", "rs_fixed")) z_external else NULL, truth = NULL,
          seed = fit_seed, verbose = verbose)
        z_hat <- fit$z_hat
        G_draw <- fit$G_store
        q_hat <- fit$q_hat
        # The repaired sampler returns the modal-G posterior covariance mean.
        cov_est <- fit$Sigma
        pip <- fit$row_pip
      } else {
        set.seed(fit_seed)
        invisible(Rfast::matrnorm(0L, 1L, seed = fit_seed))
        native_args <- list(
          X_fit, method = "IMIFA", range.G = G_init,
          range.Q = min(K, ncol(X_fit) - 1L),
          alpha = pyp_concentration,
          n.iters = n_iter, burnin = burn, thinning = thin,
          centering = FALSE, scaling = "none",
          z.init = if (method %in% c("native_matched", "native_fixed")) "list" else init_method,
          learn.alpha = !fixed_pyp, discount = pyp_discount, learn.d = !fixed_pyp,
          kappa = native_kappa, alpha.hyper = c(2, 4), d.hyper = c(1, 1),
          load.switch = TRUE, psi.switch = TRUE, mu.switch = TRUE,
          score.switch = FALSE, pi.switch = TRUE,
          truncated = TRUE, trunc.G = G_max, verbose = verbose)
        if (method %in% c("native_matched", "native_fixed")) native_args$z.list <- list(factor(z_external))
        raw <- do.call(IMIFA::mcmc_IMIFA, native_args)
        native <- IMIFA::get_IMIFA_results(raw, error.metrics = FALSE)
        G_draw <- raw[[1L]][[1L]]$G.store
        z_hat <- if (native$GQ.results$G == 1L) rep(1L, nrow(sim$X)) else
          as.integer(native$Clust$MAP)
        q_hat <- as.integer(native$GQ.results$Q)
        # All stored columns, no last-draw or posterior-mean-loading shortcut.
        # Match each modal-G draw to the native reference using labels only.
        chain <- raw[[1L]][[1L]]
        G_native <- as.integer(names(which.max(table(G_draw))))
        retained <- which(G_draw == G_native)
        native_load <- as.array(chain$load)
        cov_est <- lapply(seq_len(G_native), function(g) matrix(0, ncol(X_fit), ncol(X_fit)))
        for (b in retained) {
          labels <- sort(unique(chain$z.store[b, ]))
          contingency <- table(factor(chain$z.store[b, ], levels = labels),
                               factor(z_hat, levels = seq_len(G_native)))
          assignment <- as.integer(clue::solve_LSAP(contingency, maximum = TRUE))
          for (h in seq_along(labels)) {
            g <- labels[h]
            L <- matrix(native_load[, , g, b], ncol(X_fit), dim(native_load)[2])
            cov_est[[assignment[h]]] <- cov_est[[assignment[h]]] +
              tcrossprod(L) + diag(chain$psi[, g, b], ncol(X_fit))
          }
        }
        cov_est <- lapply(cov_est, function(S) S / length(retained))
        pip <- NULL
        fit <- if (keep_fits) list(raw = raw, summary = native, Sigma = cov_est,
                                       z_initial = as.integer(attr(raw[[1L]], "Z.init"))) else NULL
      }
      elapsed <- proc.time()[[3L]] - start
      partition <- score_partition(sim$z_true, z_hat)
      G_true <- sim$G
      G_mode <- as.integer(names(which.max(table(G_draw))))
      # Cluster-wise q and covariance comparisons require a one-to-one match.
      q_mae <- q_exact <- cov_re <- NA_real_
      if (length(unique(z_hat)) == G_true && length(q_hat) == G_true &&
          length(cov_est) == G_true &&
          all(partition$match_est <= G_true)) {
        q_aligned <- q_hat[partition$match_est]
        q_mae <- mean(abs(q_aligned - sim$q))
        q_exact <- as.numeric(all(q_aligned == sim$q))
        # Compare the same signal covariance block for all three methods.
        active_union <- which(rowSums(sim$gamma_true) > 0)
        cov_re <- mean(vapply(seq_len(G_true), function(g) {
          fitted <- cov_est[[partition$match_est[g]]]
          if (method != "oracle_union_imifa") {
            fitted <- fitted[active_union, active_union, drop = FALSE]
          }
          truth <- sim$Sigma[[g]][active_union, active_union, drop = FALSE]
          sqrt(sum((fitted - truth)^2) / sum(truth^2))
        }, numeric(1)))
      }
      row_metrics <- c(F1 = NA_real_, TPR = NA_real_, FPR = NA_real_,
                       AUPRC = NA_real_)
      if (startsWith(method, "rs_") && length(unique(z_hat)) == G_true &&
          ncol(pip) == G_true && all(partition$match_est <= G_true)) {
        row_metrics <- rowMeans(vapply(seq_len(G_true), function(g) {
          score_rows(pip[, partition$match_est[g]], sim$gamma_true[, g])
        }, numeric(4)))
      }
      results[[row]] <- data.frame(
        block = blocks[s], scenario = name, method = method,
        N = nrow(sim$X), p = sim$p, G_true = G_true,
        learned_PYP = !fixed_pyp, G_init = G_init,
        matched_initialization = grepl("matched|fixed", method),
        initial_sizes = if (startsWith(method, "rs_"))
          paste(as.integer(fit$data_info$initial_cluster_sizes), collapse="/") else
          paste(as.integer(table(attr(raw[[1L]], "Z.init"))), collapse="/"),
        native_version = if (startsWith(method, "native_") || method == "oracle_union_imifa")
          as.character(utils::packageVersion("IMIFA")) else NA_character_,
        G_mode = G_mode, P_G_true = mean(G_draw == G_true),
        E_abs_G_error = mean(abs(G_draw - G_true)),
        ARI = partition$ARI, accuracy = partition$accuracy,
        q_MAE = if (sim$p == 5L) NA_real_ else q_mae,
        q_exact = if (sim$p == 5L) NA_real_ else q_exact,
        covariance_active_RE = if (sim$p == 5L) NA_real_ else cov_re,
        F1 = row_metrics["F1"], TPR = row_metrics["TPR"],
        FPR = row_metrics["FPR"], AUPRC = row_metrics["AUPRC"],
        G_mode_first = as.integer(names(which.max(table(G_draw[seq_len(length(G_draw) %/% 2)])))),
        G_mode_second = as.integer(names(which.max(table(G_draw[-seq_len(length(G_draw) %/% 2)])))),
        G_changes = sum(diff(G_draw) != 0),
        alpha_mean = if (startsWith(method, "rs_")) mean(fit$pyp$alpha_store) else
          if (!fixed_pyp) mean(chain$alpha) else pyp_concentration,
        discount_mean = if (startsWith(method, "rs_")) mean(fit$pyp$discount_store) else
          if (!fixed_pyp) mean(as.numeric(as.matrix(chain$discount))) else pyp_discount,
        seconds = elapsed, row.names = NULL)
      if (keep_fits) details[[row]] <- fit
    }
  }
  summary <- do.call(rbind, results)
  if (keep_fits) names(details) <- paste(summary$scenario, summary$method, sep = "/")
  list(summary = summary, scenarios = scenarios, fits = details,
       note = "RS alpha~Gamma(2,4); native alpha+discount~Gamma(2,4). Learned PYP baselines use each native conditional, kappa=0. Oracle-union uses true support union only.")
}

# source("group_sparse_imifa.R")
# pilot <- test_sparse_imifa_simulation()
# print(pilot$summary, row.names = FALSE, digits = 3)
# pilot$scenarios$dimension_p5$X ==
#   pilot$scenarios$dimension_p240$X[, 1:5]  # all TRUE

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

