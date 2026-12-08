# RS-IMIFA: run one of TWO alternative MCMC updates, with NO disk saving.
# Positron: source("E:/positron/IMFA/RS_IMIFA_Phase1_V6/run_two_methods.R")
# Only change 'mode', 'p', 'data_seed', 'fit_seed', and n_iter/burn as needed.

root <- "E:/positron/IMFA/RS_IMIFA_Phase1_V6"
mode <- "collapsed_alloc"       # "loading_ess", "collapsed_alloc", or "baseline"
p <- 60L                   # 20L or 60L
data_seed <- 200L         # 200L or 201L
fit_seed <- 700L
n_iter <- 6000L             # engineering pilot only; NOT convergence evidence
burn <- 1000L
thin <- 5L
K <- 8L
G_init <- 6L
G_max <- 80L
collapsed_passes <- 1L     # used only by "collapsed_alloc"; 1 or 2 initially
smoke_test <- TRUE         # tiny correctness/interface check before full fit

stopifnot(mode %in% c("loading_ess", "collapsed_alloc", "baseline"),
          p %in% c(20L, 60L), data_seed %in% c(200L, 201L),
          n_iter > burn, K < p, G_init <= G_max,
          collapsed_passes >= 1L)
source(file.path(root, "original", "rs_imifa_mcmc.R"))
source(file.path(root, "original", "rs_imifa.R"))
source(file.path(root, "original", "simfun.R"))
source(file.path(root, "R", "rs_imifa_two_methods.R"))

rs2_ari <- function(z, truth) {
  tab <- table(z, truth)
  both <- sum(choose(tab, 2))
  s1 <- sum(choose(rowSums(tab), 2))
  s2 <- sum(choose(colSums(tab), 2))
  expected <- s1 * s2 / choose(length(z), 2)
  denominator <- (s1 + s2) / 2 - expected
  if (denominator == 0) return(NA_real_)
  (both - expected) / denominator
}

# Must hold for the collapsed allocator regardless of the DGP or fit seed.
rs2_check_loading_identity()
rs2_check_gaussian_identity()

if (smoke_test) {
  toy <- simfun_study(n = 8, p = 10, q = c(2, 2, 2),
                      active = 3, loadings = c(2, 3, 4), seed = 991)
  for (m in c("loading_ess", "collapsed_alloc")) {
    toy_fit <- group_sparse_imifa(
      toy$X, K = 3, n_iter = 16, burn = 8, thin = 2,
      G_init = 3, G_max = 12, init_method = "kmeans",
      init_projection = FALSE, spectral_init = "none",
      split_merge = FALSE, learn_alpha = FALSE, learn_discount = FALSE,
      label_moves = FALSE, empty_label_moves = FALSE,
      mcmc_backend = rs_two_kernel_backend(m), seed = 991, verbose = FALSE)
    stopifnot(length(toy_fit$z_hat) == nrow(toy$X),
              all(is.finite(toy_fit$psm)),
              nrow(toy_fit$z_store) == 4L,
              all(toy_fit$G_store >= 1L))
  }
  rm(toy, toy_fit)
  cat("Gaussian identity and both small R smoke tests passed.\n")
}

master <- simfun_study(n = 50, p = 240, q = c(2, 3, 4),
                       active = 5, loadings = c(2, 4, 6),
                       psi = 1, seed = data_seed)
X <- master$X[, seq_len(p), drop = FALSE]
z_true <- master$z_true

backend <- if (mode == "baseline") rs_imifa_mcmc_current else
  rs_two_kernel_backend(mode, collapsed_passes = collapsed_passes)

start <- proc.time()[["elapsed"]]
fit <- group_sparse_imifa(
  X, K = K, n_iter = n_iter, burn = burn, thin = thin,
  G_init = G_init, G_max = G_max,
  init_method = "hc", init_projection = TRUE, spectral_init = "pooled",
  split_merge = FALSE, label_moves = TRUE, empty_label_moves = TRUE,
  mcmc_backend = backend, truth = NULL, seed = fit_seed, verbose = FALSE)
seconds <- proc.time()[["elapsed"]] - start

diag_iter <- fit$iteration_diagnostics
cat("\nMode:", mode, "p:", p, "data seed:", data_seed,
    "fit seed:", fit_seed,
    "\nInitial ARI:", round(rs2_ari(fit$data_info$initial_partition, z_true), 4),
    "Dahl ARI:", round(rs2_ari(fit$z_hat, z_true), 4),
    "G_mode:", fit$clustering$G_summary$mode,
    "Seconds:", round(seconds, 2), "\n")
print(table(fit$G_store))
if (mode == "loading_ess") {
  cat("Cluster-wide ESS steps with changed active slabs:",
      sum(diag_iter$loading_ess_changes), "\n")
}
if (mode == "collapsed_alloc") {
  prop <- sum(diag_iter$collapsed_proposed)
  acc <- sum(diag_iter$collapsed_accepted)
  cat("Collapsed allocation MH:", acc, "/", prop,
      "(accepted/proposed distinct-index moves)\n")
}
# Objects left in the current R session: fit, X, z_true, diag_iter, master.
# No checkpoint, RDS, CSV, figures, or logs are written.
