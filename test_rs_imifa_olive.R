# Original RS-IMIFA on IMIFA::olive (no Phase 1 kernels, no file outputs).
# Run in Positron: source('E:/positron/IMFA/test_rs_imifa_olive.R')

# Directory containing your ORIGINAL rs_imifa.R and rs_imifa_mcmc.R.
# The path below is the previously confirmed original-code copy.
model_dir <- 'E:/positron/IMFA/RS_IMIFA_Phase1_V6/original'

n_iter <- 6000L
burn <- 2000L
thin <- 4L
fit_seed <- 700L
K <- 3L                 # p=8: conservative K <= floor((p-1)/2)
G_init <- 10L            # ceiling(log(572)); not a fixed cluster count
G_max <- 80L            # computational slice ceiling, not a target G
run_native_imifa <- FALSE  # TRUE: fit the package's original IMIFA as a comparator
show_plots <- TRUE

stopifnot(requireNamespace('IMIFA', quietly = TRUE),
          requireNamespace('mclust', quietly = TRUE),
          requireNamespace('clue', quietly = TRUE))
stopifnot(file.exists(file.path(model_dir, 'rs_imifa_mcmc.R')),
          file.exists(file.path(model_dir, 'rs_imifa.R')))
source(file.path(model_dir, 'rs_imifa_mcmc.R'))
source(file.path(model_dir, 'rs_imifa.R'))
stopifnot(exists('rs_imifa_mcmc_current', mode = 'function'),
          exists('group_sparse_imifa', mode = 'function'))

data('olive', package = 'IMIFA')
area <- olive$area
region <- olive$region
X_raw <- as.matrix(olive[, -(1:2), drop = FALSE])
stopifnot(is.numeric(X_raw), ncol(X_raw) == 8L, !anyNA(X_raw),
          all(apply(X_raw, 2, sd) > 0))
X <- scale(X_raw, center = TRUE, scale = TRUE)
# Data labels are NEVER passed to the fitted model.
cat('Olive: N =', nrow(X), 'p =', ncol(X),
    '| annotated areas =', nlevels(area),
    '| annotated regions =', nlevels(region), '\n')

start <- proc.time()[['elapsed']]
fit <- group_sparse_imifa(
  X = X, K = K,
  n_iter = n_iter, burn = burn, thin = thin,
  G_init = G_init, G_max = G_max,
  init_method = 'hc', init_projection = TRUE,
  spectral_init = 'pooled',
  split_merge = TRUE,
  seed = fit_seed, verbose = FALSE,
  truth = NULL,
  mcmc_backend = rs_imifa_mcmc_current
)
seconds <- proc.time()[['elapsed']] - start

ari <- mclust::adjustedRandIndex
z <- fit$z_hat
stopifnot(length(z) == nrow(X))
cat('\n--- ORIGINAL RS-IMIFA: OLIVE ---\n')
cat('Elapsed seconds:', round(seconds, 1), '\n')
cat('Initial ARI (area):', round(ari(fit$data_info$initial_partition, area), 4), '\n')
cat('Dahl ARI (area):  ', round(ari(z, area), 4), '\n')
cat('Initial ARI (region):', round(ari(fit$data_info$initial_partition, region), 4), '\n')
cat('Dahl ARI (region):  ', round(ari(z, region), 4), '\n')
cat('Posterior modal G:', fit$clustering$G_summary$mode, '\n')
cat('Dahl G:', length(unique(z)), '\n')
cat('G changes in stored samples:', sum(diff(fit$G_store) != 0), '\n')
cat('\nPosterior G frequencies:\n')
print(round(prop.table(table(fit$G_store)), 3))
cat('\nDahl cluster sizes:\n')
print(table(z))
cat('\nEstimated clusters by annotated area:\n')
print(table(cluster = z, area = area))
cat('\nEstimated clusters by annotated region:\n')
print(table(cluster = z, region = region))
cat('\nCluster-specific factor summary:\n')
print(fit$factor_summary)
cat('\nCluster-specific loading-row PIP:\n')
print(round(fit$row_pip, 2))
cat('\nSelected row count per cluster (PIP >= 0.5):\n')
print(colSums(fit$row_pip >= 0.5, na.rm = TRUE))

if (is.data.frame(fit$iteration_diagnostics)) {
  d <- fit$iteration_diagnostics
  cat('\nOriginal split/merge diagnostics:\n')
  print(c(split_attempts = sum(d$split_attempts),
          split_accepted = sum(d$split_accepted),
          merge_attempts = sum(d$merge_attempts),
          merge_accepted = sum(d$merge_accepted)))
}
cat('\nSlice ceiling hit probability:',
    round(fit$pyp$slice_summary$cap_hit_probability, 5), '\n')

if (show_plots) {
  old_par <- par(no.readonly = TRUE)
  par(mfrow = c(1, 2), mar = c(6, 4, 3, 1))
  plot(fit$G_store, type = 'l', xlab = 'Saved MCMC draw',
       ylab = 'Occupied clusters', main = 'Posterior G trace')
  pip <- fit$row_pip
  if (ncol(pip) >= 2L) {
    image(x = seq_len(nrow(pip)), y = seq_len(ncol(pip)), z = pip,
          zlim = c(0, 1), col = gray.colors(25, start = 1, end = 0),
          xlab = '', ylab = '', axes = FALSE, main = 'Loading-row PIP')
    axis(1, at = seq_len(nrow(pip)), labels = rownames(pip), las = 2, cex.axis = 0.75)
    axis(2, at = seq_len(ncol(pip)), labels = colnames(pip), las = 2, cex.axis = 0.75)
  } else {
    barplot(pip[, 1], names.arg = rownames(pip), las = 2,
            ylim = c(0, 1), main = 'Loading-row PIP')
  }
  par(old_par)
}

# Optional: same standardized X, but IMIFA is a different model/prior.
if (run_native_imifa) {
  native_start <- proc.time()[['elapsed']]
  native_raw <- IMIFA::mcmc_IMIFA(
    X, method = 'IMIFA', range.G = G_init, range.Q = K,
    n.iters = n_iter, burnin = burn, thinning = thin,
    centering = FALSE, scaling = 'none', z.init = 'hc',
    alpha = 0.5, discount = 0.1, learn.alpha = TRUE,
    learn.d = TRUE, kappa = 0, trunc.G = G_max,
    score.switch = FALSE, verbose = FALSE
  )
  native <- IMIFA::get_IMIFA_results(native_raw, error.metrics = FALSE)
  native_z <- if (native$GQ.results$G == 1L) {
    rep(1L, nrow(X))
  } else {
    as.integer(factor(native$Clust$MAP))
  }
  cat('\n--- NATIVE IMIFA COMPARISON ---\n')
  cat('Elapsed seconds:', round(proc.time()[['elapsed']] - native_start, 1), '\n')
  cat('Estimated G:', length(unique(native_z)), '\n')
  cat('ARI (area):', round(ari(native_z, area), 4), '\n')
  cat('ARI (region):', round(ari(native_z, region), 4), '\n')
  cat('ARI between RS and native partitions:', round(ari(z, native_z), 4), '\n')
}

# Everything remains in the R session; nothing is written to disk.
# Key objects: fit, X, area, region, z, and (optionally) native/native_raw.
