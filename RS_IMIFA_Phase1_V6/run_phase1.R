# Run: Rscript run_phase1.R --method=A --p=20 --data-seed=200 --fit-seed=700
root <- "E:/positron/IMFA/RS_IMIFA_Phase1_V6"
source(file.path(root, 'original', 'rs_imifa_mcmc.R'))
source(file.path(root, 'original', 'rs_imifa.R'))
source(file.path(root, 'original', 'simfun.R'))
source(file.path(root, 'R', 'phase1_tempered_segment.R'))
source(file.path(root, 'R', 'phase1_bridge.R'))
source(file.path(root, 'R', 'phase1_backend.R'))
source(file.path(root, 'R', 'phase1_diagnostics.R'))

parse_flags <- function(args) {
  fields <- strsplit(sub('^--', '', args), '=', fixed = TRUE)
  out <- list()
  for (item in fields) {
    if (length(item) != 2L) stop('Use --key=value: ', paste(item, collapse = '='))
    out[[item[1L]]] <- item[2L]
  }
  out
}
options <- parse_flags(commandArgs(trailingOnly = TRUE))
get <- function(key, default) if (is.null(options[[key]])) default else options[[key]]
method <- get('method', 'A')
config <- get('config', 'pilot')
if (!grepl('^[A-Za-z0-9_-]+$', config)) stop('Invalid --config identifier')
if (!method %in% c('A', 'Cstar')) stop('method must be A or Cstar')
p <- as.integer(get('p', '60'))
data_seed <- as.integer(get('data-seed', '201'))
fit_seed <- as.integer(get('fit-seed', '700'))
n_iter <- as.integer(get('iters', '600'))
burn <- as.integer(get('burn', '250'))
thin <- as.integer(get('thin', '5'))
G_init <- as.integer(get('G-init', '6'))
G_max <- as.integer(get('G-max', '80'))
K <- as.integer(get('K', '8'))
n_temps <- as.integer(get('temps', '12'))
beta_min <- as.numeric(get('beta-min', '0.20'))
curvature <- as.numeric(get('curvature', '1'))
exchange_every <- as.integer(get('exchange-every', '10'))
bridge_every <- as.integer(get('bridge-every', '10'))
bridge_levels <- as.integer(get('bridge-levels', '6'))
bridge_steps <- as.integer(get('bridge-steps', '50'))
bridge_prefix <- as.integer(get('bridge-prefix', '12'))
resume <- tolower(get('resume', 'false')) == 'true'
stopifnot(p %in% c(20L, 60L), data_seed %in% c(200L, 201L),
          n_iter > burn, burn >= 0L, thin > 0L, G_init <= G_max, K < p)


# Generate p=240 ONCE, then take a strict prefix. No mean-shift is introduced.
master <- simfun_study(n = 50, p = 240, q = c(2, 3, 4), active = 5,
                       loadings = c(2, 4, 6), psi = 1, seed = data_seed)
X <- master$X[, seq_len(p), drop = FALSE]
truth <- list(z_true = master$z_true, q = master$q,
              gamma_true = master$gamma_true[seq_len(p), , drop = FALSE])
recorder <- new.env(parent = emptyenv())

backend <- phase1_backend_factory(
  method = method,
  n_temps = n_temps,
  beta_min = beta_min,
  ladder_curvature = curvature,
  exchange_every = exchange_every,
  bridge_every = bridge_every,
  bridge_levels = bridge_levels,
  bridge_steps = bridge_steps,
  bridge_prefix = bridge_prefix,
  checkpoint_file = NULL,
  resume = FALSE,
  recorder = recorder,
  print_every = 250L
)

start <- proc.time()[['elapsed']]
fit <- group_sparse_imifa(
  X, K = K, n_iter = n_iter, burn = burn, thin = thin,
  G_init = G_init, G_max = G_max,
  init_method = 'hc', init_projection = TRUE, spectral_init = 'pooled',
  split_merge = FALSE,
  # All model priors are the unchanged originals.
  pyp_concentration = .5, pyp_discount = .1,
  learn_alpha = TRUE, alpha_hyper = c(2, 4),
  learn_discount = TRUE, d_hyper = c(1, 1), kappa = 0,
  mcmc_backend = backend, truth = NULL, seed = fit_seed, verbose = FALSE)
seconds <- proc.time()[["elapsed"]] - start

cat(
  "\nARI =", round(phase1_ari(fit$z_hat, truth$z_true), 4),
  "\nG_mode =", phase1_mode(fit$G_store),
  "\nSeconds =", round(seconds, 2),
  "\n"
)
