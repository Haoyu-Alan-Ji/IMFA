args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
repo <- normalizePath(args[2], mustWork = TRUE)
out <- normalizePath(args[3], mustWork = TRUE)
capacity <- as.integer(args[4])
ps <- as.integer(args[-(1:4)])
source(file.path(repo, "R", "simfun.R"))
source(file.path(repo, "R", "rs_imifa_mcmc.R"))
source(file.path(repo, "R", "rs_imifa.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
fp <- function(prefix, p) file.path(out, sprintf("%s_p%d.rds", prefix, p))
hash <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 2L)
ari <- mclust::adjustedRandIndex
common_summary <- function(Z, truth) {
  stopifnot(ncol(Z) == length(truth), nrow(Z) == 50)
  g <- apply(Z, 1, function(z) length(unique(z)))
  mode <- as.integer(names(which.max(table(g))))
  idx <- which(g == mode)
  psm <- function(ix) Reduce("+", lapply(ix, function(i) outer(Z[i, ], Z[i, ], "=="))) / length(ix)
  M <- psm(idx)
  loss <- vapply(idx, function(i) sum((outer(Z[i, ], Z[i, ], "==") - M)^2), numeric(1))
  z <- as.integer(Z[idx[which.min(loss)], ])
  half <- nrow(Z) %/% 2L
  dm <- psm(seq_len(half)) - psm(seq.int(half+1L,nrow(Z)))
  list(z = z, G = mode, G_trace = g, Z = Z, ARI = ari(truth, z),
       PSM = psm(seq_len(nrow(Z))), PSM_half_RMS = sqrt(mean(dm[lower.tri(dm)]^2)),
       ARI_draw_range = range(apply(Z, 1, ari, y = truth)))
}
if (mode == "prepare") {
  master <- simfun_study(n = 50, p = 240, q = c(2,3,4), active = 5,
                         loadings = c(2,4,6), psi = 1, equal_energy = FALSE, seed = 200)
  for (p in ps) {
    X <- master$X[, seq_len(p), drop = FALSE]
    truth <- master$z_true
    K <- min(8L, p - 1L)
    xc <- scale(X, center = TRUE, scale = FALSE)
    s <- eigen(crossprod(xc)/(nrow(X) - 1), symmetric = TRUE)
    directions <- which(s$values > (1 + sqrt(p/(nrow(X) - 1)))^2)
    if (length(directions) == 0L) directions <- seq_len(K)
    projected <- xc %*% s$vectors[, directions, drop = FALSE]
    set.seed(700)
    hc <- if (ncol(projected) >= nrow(projected)) mclust::hcEII(projected) else mclust::hcVVV(projected)
    z0 <- as.integer(mclust::hclass(hc, G = capacity))
    scores <- sapply(master$Sigma, function(cov) {
      L <- chol(cov[seq_len(5),seq_len(5)])
      -sum(log(diag(L))) - 0.5 * colSums(backsolve(L, t(X[,seq_len(5)]), transpose = TRUE)^2)
    })
    oracle <- max.col(scores, ties.method = "first")
    stopifnot(abs(ari(oracle, truth) - .9025385) < 1e-6)
    d <- list(X = X, truth = truth, oracle = oracle, z0 = z0, K = K, p = p,
              sha256 = hash(X), directions = directions, source_seed = 200L)
    saveRDS(d, fp("data",p))
    cat("p", p, "start", table(z0), "ARI", ari(truth,z0), hash(X), "\n")
  }
}
if (mode %in% c("rs", "native")) for (p in ps) {
  d <- readRDS(fp("data",p))
  stopifnot(hash(d$X) == d$sha256)
  set.seed(700L)
  invisible(Rfast::matrnorm(0L, 1L, seed = 700L))
  t0 <- proc.time()[["elapsed"]]
  if (mode == "rs") {
    fit <- group_sparse_mifa(d$X, G = capacity, K = d$K, n_iter = 300L, burn = 100L,
              thin = 4L, equal_weights = FALSE, mix_alpha = 1, z_init = d$z0,
              init_method = "hc", init_projection = TRUE, spectral_init = "pooled",
              a_psi = 20, bpsi_shape = 38, bpsi_rate = 2, seed = 700L,
              truth = NULL, verbose = FALSE)
    stopifnot(fit$settings$mixture == "finite", fit$settings$G == capacity)
    o <- common_summary(fit$z_store,d$truth)
    o$method_partition <- as.integer(fit$z_hat)
    o$settings <- fit$settings
    o$row_pip <- fit$row_pip
    o$details <- fit[intersect(names(fit),c("Sigma","mu_mean","mix_store","reported_clusters","Lambda","psi","mu","mix","psi_mean","z_final","q_hat","diagnostics","initial_partition"))]
  } else {
    raw <- IMIFA::mcmc_IMIFA(d$X, method = "MIFA", range.G = capacity, range.Q = d$K,
             n.iters = 300L, burnin = 100L, thinning = 4L, centering = FALSE,
             scaling = "none", z.init = "list", z.list = list(factor(d$z0)),
             alpha = 1, score.switch = FALSE, verbose = FALSE)
    zcheck <- as.integer(attr(raw[[1L]],"Z.init"))
    stopifnot(length(zcheck) == nrow(d$X), abs(ari(zcheck, d$z0)-1) < 1e-12)
    ch <- raw[[1L]][[1L]]
    o <- common_summary(ch$z.store,d$truth)
    o$initial_K_actual <- attr(raw,"Q")
    nfit <- tryCatch(IMIFA::get_IMIFA_results(raw,G = capacity, nonempty = TRUE,error.metrics = FALSE),
                     error = function(e) {message(conditionMessage(e)); NULL})
    if (!is.null(nfit)) o$method_partition <- as.integer(nfit$Clust$MAP)
  }
  o$data_hash <- d$sha256
  o$time <- proc.time()[["elapsed"]] - t0
  o$versions <- sapply(c("IMIFA","mclust","Rfast"), function(pk) as.character(packageVersion(pk)))
  saveRDS(o, fp(mode,p))
  cat(mode,p,o$G,o$ARI,o$time,"\n")
}
