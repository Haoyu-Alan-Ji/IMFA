# Rscript tests/test_phase1.R
root <- "E:/positron/IMFA/RS_IMIFA_Phase1_V6"
source(file.path(root, 'original', 'rs_imifa_mcmc.R'))
source(file.path(root, 'original', 'rs_imifa.R'))
source(file.path(root, 'original', 'simfun.R'))
source(file.path(root, 'R', 'phase1_tempered_segment.R'))
source(file.path(root, 'R', 'phase1_bridge.R'))
source(file.path(root, 'R', 'phase1_backend.R'))
source(file.path(root, 'R', 'phase1_diagnostics.R'))
if (!requireNamespace('clue', quietly = TRUE)) stop('Tests require package clue')

# Exact beta-integrated augmented Gaussian identity, including psi normalizer.
set.seed(13)
p <- 4L
K <- 2L
L <- matrix(rnorm(p * K), p, K)
psi <- runif(p, .7, 1.5)
y <- rnorm(p)
for (beta in c(.15, .4, .8, 1)) {
  C <- diag(K) + beta * crossprod(L / psi, L)
  b <- drop(crossprod(L / psi, y))
  log1 <- -(beta * p * log(2 * pi) + beta * sum(log(psi)) +
            as.numeric(determinant(C, logarithm = TRUE)$modulus) +
            beta * sum(y^2 / psi) - beta^2 * drop(crossprod(b, solve(C, b)))) / 2
  S <- tcrossprod(L) + diag(psi / beta)
  log2 <- ((1 - beta) * (p * log(2 * pi) + sum(log(psi))) -
             p * log(beta)) / 2 -
    (p * log(2 * pi) + as.numeric(determinant(S, logarithm = TRUE)$modulus) +
       drop(crossprod(y, solve(S, y)))) / 2
  stopifnot(isTRUE(all.equal(log1, log2, tolerance = 1e-9)))
}
stopifnot(isTRUE(all.equal(phase1_ladder(2, .2), c(1, .2))))

# Smoke test: use original DGP with p=5 and no mean shift, but no expensive runs.
set.seed(3)
sim <- simfun_study(n = 10, p = 6, q = c(1, 2, 2), active = 3,
                    loadings = c(2, 3, 4), seed = 3)
record <- new.env(parent = emptyenv())
a <- group_sparse_imifa(sim$X, K = 2, G_init = 3, G_max = 6,
      n_iter = 20, burn = 10, thin = 2, init_method = 'prior',
      init_projection = FALSE, spectral_init = 'none',
      split_merge = FALSE,
      mcmc_backend = phase1_backend_factory(method = 'A', n_temps = 2,
          beta_min = .5, exchange_every = 2, recorder = record,
          print_every = 0), seed = 30, verbose = FALSE)
stopifnot(nrow(a$z_store) == 5, ncol(a$z_store) == 30,
          all(is.finite(a$G_store)),
          all(diag(a$psm) == 1),
          identical(a$psm, t(a$psm)),
          all(is.finite(record$result$swaps$log_ratio)))

record_c <- new.env(parent = emptyenv())
cstar <- group_sparse_imifa(sim$X, K = 2, G_init = 3, G_max = 6,
      n_iter = 20, burn = 10, thin = 2, init_method = 'prior',
      init_projection = FALSE, spectral_init = 'none',
      split_merge = FALSE,
      mcmc_backend = phase1_backend_factory(method = 'Cstar',
          beta_min = .5, bridge_every = 5, bridge_levels = 2,
          bridge_steps = 8, recorder = record_c, print_every = 0),
      seed = 30, verbose = FALSE)
stopifnot(nrow(cstar$z_store) == 5,
          nrow(record_c$result$bridges) == 4,
          all(is.finite(record_c$result$bridges$log_ratio)))
cat('Phase1 R smoke tests passed.\n')
