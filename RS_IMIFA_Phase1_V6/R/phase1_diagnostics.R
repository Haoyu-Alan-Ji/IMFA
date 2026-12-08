# Compact, truth-separated Phase-1 diagnostics.
phase1_ari <- function(z, truth) {
  tab <- table(z, truth)
  both <- sum(choose(tab, 2))
  same_z <- sum(choose(rowSums(tab), 2))
  same_t <- sum(choose(colSums(tab), 2))
  tot <- choose(length(z), 2)
  den <- (same_z + same_t) / 2 - same_z * same_t / tot
  if (den == 0) return(NA_real_)
  (both - same_z * same_t / tot) / den
}

phase1_psm <- function(z_store) {
  N <- ncol(z_store)
  acc <- matrix(0, N, N)
  for (b in seq_len(nrow(z_store))) {
    same <- outer(z_store[b, ], z_store[b, ], '==')
    acc <- acc + same
  }
  acc / nrow(z_store)
}

phase1_psm_rms <- function(psm_a, psm_b) {
  stopifnot(identical(dim(psm_a), dim(psm_b)))
  sqrt(mean((psm_a[upper.tri(psm_a)] - psm_b[upper.tri(psm_b)])^2))
}

phase1_mode <- function(x) as.integer(names(which.max(table(x))))

phase1_summary_run <- function(path) {
  x <- readRDS(path)
  z <- x$fit$z_store
  Gs <- x$fit$G_store
  sizes <- apply(z, 1L, phase1_second_size)
  diagnostics <- x$phase1
  swap_rate <- if (nrow(diagnostics$swaps)) mean(diagnostics$swaps$accepted) else NA_real_
  bridge_rate <- if (nrow(diagnostics$bridges)) mean(diagnostics$bridges$accepted) else NA_real_
  data.frame(file = normalizePath(path), method = x$meta$method,
             config = x$meta$config, p = x$meta$p, data_seed = x$meta$data_seed,
             fit_seed = x$meta$fit_seed,
             n_iter = x$meta$n_iter, kept = nrow(z),
             G_mode = phase1_mode(Gs), G_mean = mean(Gs),
             P_second_ge10 = mean(sizes >= 10L),
             median_second_size = median(sizes),
             ARI = phase1_ari(x$fit$z_hat, x$truth$z_true),
             swap_accept_rate = swap_rate,
             bridge_accept_rate = bridge_rate,
             roundtrips = sum(diagnostics$roundtrips),
             seconds = x$meta$seconds)
}

phase1_compare_chains <- function(paths, max_pairs = 256L, seed = 111L) {
  stopifnot(length(paths) >= 2L)
  runs <- lapply(paths, readRDS)
  meta <- lapply(runs, `[[`, 'meta')
  same <- function(field) length(unique(vapply(meta, `[[`, numeric(1), field))) == 1L
  stopifnot(same('p'), same('data_seed'), same('n_iter'),
            length(unique(vapply(meta, `[[`, character(1), 'method'))) == 1L,
            length(unique(vapply(meta, `[[`, character(1), 'config'))) == 1L)
  z <- lapply(runs, function(x) x$fit$z_store)
  stopifnot(length(unique(vapply(z, nrow, integer(1)))) == 1L,
            length(unique(vapply(z, ncol, integer(1)))) == 1L)
  psms <- lapply(z, phase1_psm)
  cmb <- combn(seq_along(z), 2L)
  between <- apply(cmb, 2L, function(cc) phase1_psm_rms(psms[[cc[1]]], psms[[cc[2]]]))
  half <- vapply(z, function(zz) {
    middle <- floor(nrow(zz) / 2)
    phase1_psm_rms(phase1_psm(zz[seq_len(middle), , drop = FALSE]),
                   phase1_psm(zz[seq.int(middle + 1L, nrow(zz)), , drop = FALSE]))
  }, numeric(1))
  N <- ncol(z[[1L]])
  pairs <- which(upper.tri(matrix(TRUE, N, N)), arr.ind = TRUE)
  if (max_pairs > 0L && nrow(pairs) > max_pairs) {
    set.seed(seed)
    pairs <- pairs[sample.int(nrow(pairs), max_pairs), , drop = FALSE]
  }
  # A same-seed subset is a PILOT diagnostic, not an all-pair formal pass.
  constants <- vapply(seq_len(nrow(pairs)), function(k) {
    a <- pairs[k, 1L]
    b <- pairs[k, 2L]
    vals <- vapply(z, function(zz) {
      ss <- zz[, a] == zz[, b]
      if (all(ss)) 1L else if (!any(ss)) 0L else -1L
    }, integer(1))
    all(vals != -1L) && length(unique(vals)) > 1L
  }, logical(1))
  dominant_G <- vapply(z, function(zz) phase1_mode(apply(zz, 1, function(row) length(unique(row)))), integer(1))
  second_prob <- vapply(z, function(zz) mean(apply(zz, 1, phase1_second_size) >= 10L), numeric(1))
  out <- list(max_between_PSM_RMS = max(between),
              max_half_PSM_RMS = max(half),
              n_pairs_tested = nrow(pairs),
              n_pairs_total = choose(N, 2),
              constant_conflicts = sum(constants),
              n_chains_mode_G1 = sum(dominant_G == 1L),
              min_chain_P_second_ge10 = min(second_prob),
              pair_Rhat_max = NA_real_,
              pair_ESS_bulk_min = NA_real_,
              pair_ESS_tail_min = NA_real_,
              pair_MCSE_max = NA_real_,
              scalar_Rhat_max = NA_real_,
              scalar_ESS_bulk_min = NA_real_,
              scalar_ESS_tail_min = NA_real_)
  if (!requireNamespace('posterior', quietly = TRUE)) {
    out$mixing_gate <- 'NOT_ASSESSED'
    out$recovery_flag <- if (all(dominant_G == 1L)) 'ALL_CHAINS_G1' else 'CHECK_G_AND_ARI'
    out$note <- 'Install posterior for rank-normalized Rhat, ESS and MCSE; not assessed.'
    return(out)
  }
  calc <- function(arr) {
    x <- posterior::as_draws_array(arr)
    list(rhat = suppressWarnings(posterior::rhat(x)),
         bulk = suppressWarnings(posterior::ess_bulk(x)),
         tail = suppressWarnings(posterior::ess_tail(x)),
         mcse = suppressWarnings(posterior::mcse_mean(x)))
  }
  # Process pair diagnostics in chunks to avoid a large 3D 11,175-pair array.
  all_r <- all_b <- all_t <- all_m <- numeric(0)
  nchains <- length(z)
  ndraws <- nrow(z[[1]])
  for (chunk in split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / 100L))) {
    arr <- array(0, c(ndraws, nchains, length(chunk)))
    for (ch in seq_len(nchains)) for (kk in seq_along(chunk)) {
      ab <- pairs[chunk[kk], ]
      arr[, ch, kk] <- as.numeric(z[[ch]][, ab[1]] == z[[ch]][, ab[2]])
    }
    res <- calc(arr)
    all_r <- c(all_r, res$rhat)
    all_b <- c(all_b, res$bulk)
    all_t <- c(all_t, res$tail)
    all_m <- c(all_m, res$mcse)
  }
  max_valid <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  min_valid <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  out$pair_Rhat_max <- max_valid(all_r)
  out$pair_ESS_bulk_min <- min_valid(all_b)
  out$pair_ESS_tail_min <- min_valid(all_t)
  out$pair_MCSE_max <- max_valid(all_m)
  # These scalar quantities require no posthoc relabeling.
  names_scalar <- c('G_store', 'omega_store', 'threshold_store',
                    'alpha_pyp_store', 'discount_store')
  scalar <- array(0, c(ndraws, nchains, length(names_scalar)),
                  dimnames = list(NULL, NULL, names_scalar))
  for (ch in seq_len(nchains)) for (k in seq_along(names_scalar))
    scalar[, ch, k] <- runs[[ch]]$fit[[names_scalar[k]]]
  s <- calc(scalar)
  out$scalar_Rhat_max <- max_valid(s$rhat)
  out$scalar_ESS_bulk_min <- min_valid(s$bulk)
  out$scalar_ESS_tail_min <- min_valid(s$tail)
  all_values <- c(out$pair_Rhat_max, out$pair_ESS_bulk_min,
                  out$pair_ESS_tail_min, out$pair_MCSE_max,
                  out$scalar_Rhat_max, out$scalar_ESS_bulk_min,
                  out$scalar_ESS_tail_min)
  if (nrow(pairs) < choose(N, 2)) {
    out$mixing_gate <- 'PILOT_NO_PASS'
  } else if (any(!is.finite(all_values))) {
    out$mixing_gate <- 'NOT_ASSESSED'
  } else {
    ok <- out$constant_conflicts == 0L &&
      out$max_between_PSM_RMS <= .05 && out$max_half_PSM_RMS <= .05 &&
      out$pair_Rhat_max <= 1.01 && out$scalar_Rhat_max <= 1.01 &&
      out$pair_ESS_bulk_min >= 400 && out$pair_ESS_tail_min >= 400 &&
      out$scalar_ESS_bulk_min >= 400 && out$scalar_ESS_tail_min >= 400 &&
      out$pair_MCSE_max <= .025
    out$mixing_gate <- if (ok) 'M_PASS_NUMERICAL' else 'M_FAIL'
  }
  out$recovery_flag <- if (all(dominant_G == 1L)) 'ALL_CHAINS_G1'
                       else if (min(second_prob) < .5) 'WEAK_SECOND_CLUSTER'
                       else 'CHECK_ARI_AND_COVARIANCE'
  out$note <- if (nrow(pairs) < choose(N, 2))
    'Pilot sampled-pair diagnostics; not a full convergence certification.'
    else 'All observation pairs evaluated; interpret recovery separately.'
  out
}

phase1_diagnostic_figure <- function(paths, filename) {
  runs <- lapply(paths, readRDS)
  z <- lapply(runs, function(x) x$fit$z_store)
  psms <- lapply(z, phase1_psm)
  consensus <- Reduce('+', psms) / length(psms)
  maxdelta <- Reduce(pmax, lapply(psms, function(P) abs(P - consensus)))
  png(filename, width = 1200, height = 520, res = 130)
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 2))
  on.exit({par(op); dev.off()}, add = TRUE)
  image(seq_len(nrow(maxdelta)), seq_len(ncol(maxdelta)), maxdelta,
        main = 'Max chain PSM deviation', xlab = 'Observation', ylab = 'Observation')
  Gs <- lapply(runs, function(x) x$fit$G_store)
  matplot(do.call(cbind, Gs), type = 'l', lty = 1,
          main = 'Occupied G across saved draws', xlab = 'Saved draw', ylab = 'G')
  invisible(filename)
}
