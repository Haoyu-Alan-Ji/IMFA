# Rscript historical_geometry.R <repo root> <output directory>
# Base R only. Analytic geometry, oracle classifications; no model fitting.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1]), dir.exists(args[2]))
source(file.path(args[1], "R", "simfun.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
s <- 5L
p_master <- 240L
data_seeds <- c(200L, 201L)
dims <- c(5L, 20L, 60L, 150L, 240L)
table_file <- function(x, name) {
  write.csv(x, file.path(args[2], paste0(name, ".csv")), row.names = FALSE)
}
frob <- function(x) sqrt(sum(x^2))
logdet <- function(x) 2 * sum(log(diag(chol(x))))
ari <- function(z, pred) {
  tab <- table(z, pred)
  same <- sum(choose(tab, 2))
  t <- sum(choose(rowSums(tab), 2))
  e <- sum(choose(colSums(tab), 2))
  expected <- t * e / choose(sum(tab), 2)
  (same - expected) / ((t + e) / 2 - expected)
}
classifier_scores <- function(x, sigma, spec = "full") {
  k <- ncol(x)
  vapply(sigma, function(a) {
    if (spec == "variance_scale") a <- diag(mean(diag(a)), k)
    r <- chol(a)
    quad <- colSums(forwardsolve(t(r), t(x))^2)
    # Direction-only angular central Gaussian score; term depending solely on x discarded.
    if (spec == "angle") quad <- k * log(quad / rowSums(x^2))
    -sum(log(diag(r))) - quad / 2
  }, numeric(nrow(x)))
}
oracle_summary <- function(seed, x, z, sigma, split) {
  do.call(rbind, lapply(c("full", "variance_scale", "angle"), function(method) {
    pred <- max.col(classifier_scores(x, sigma, method), ties.method = "first")
    counts <- table(factor(pred, levels = 1:3))
    data.frame(data_seed = seed, set = split, n = length(z), score = method,
               ARI = ari(z, pred), accuracy = mean(z == pred),
               sizes = paste(counts, collapse = "/"))
  }))
}
distances <- function(a, b) {
  k <- nrow(a)
  d_ab <- sum(diag(solve(b, a)))
  d_ba <- sum(diag(solve(a, b)))
  # Half of directed KLs' sum; equal Gaussian means and equal mixture weights.
  kl <- (d_ab + d_ba - 2 * k) / 4
  bh <- (logdet((a + b) / 2) - (logdet(a) + logdet(b)) / 2) / 2
  c(half_sum_KL = kl, Bhattacharyya = bh, Frobenius = frob(a-b),
    E_g_mahalanobis2_under_h = d_ab,
    E_h_mahalanobis2_under_g = d_ba)
}
masters <- lapply(data_seeds, function(seed) simfun_study(
  n = 50, p = p_master, q = c(2, 3, 4), active = s,
  loadings = c(2, 4, 6), psi = 1, equal_energy = FALSE, seed = seed))
metrics <- pairs <- oracle <- prefix <- seed_diff <- list()
for (a in seq_along(masters)) {
  m <- masters[[a]]
  seed <- data_seeds[a]
  signal <- lapply(m$Sigma, function(x) x[seq_len(s), seq_len(s), drop = FALSE])
  factors <- lapply(signal, function(x) x - diag(s))
  x <- m$X[,seq_len(s),drop=FALSE]
  for (g in seq_along(signal)) {
    b <- factors[[g]]
    eig <- eigen(b, symmetric = TRUE, only.values = TRUE)$values
    for (p in dims) {
      t <- signal[[g]]
      metrics[[length(metrics)+1L]] <- data.frame(data_seed = seed, p = p, g = g,
        q = m$q[g], active_rows = s, rank_factor = sum(eig > 1e-8),
        row_norm = m$loadings[g], factor_trace = sum(diag(b)), factor_eig_max = max(eig),
        factor_frobenius = frob(b), signal_nonzero_eigenvalues = paste(round(eig[eig>1e-8],5),collapse="/"),
        sigma_trace = sum(diag(t)) + p-s, sigma_eig_max = max(eig)+1,
        sigma_frobenius = sqrt(frob(t)^2 + (p-s)))
    }
  }
  for (idx in combn(3L, 2L, simplify=FALSE)) {
    g <- idx[1]; h <- idx[2]
    b <- factors[[g]]; c <- factors[[h]]
    total <- frob(b-c)^2
    # Exact orthogonal projection onto equal-diagonal scale and off-diagonal entries.
    diag_share <- sum((diag(b)-diag(c))^2) / total
    for (method in c("full","diagonal_scale_only","equal_factor_trace_80")) {
      v <- switch(method, full = signal,
        diagonal_scale_only = lapply(signal,function(t)diag(mean(diag(t)),s)),
        equal_factor_trace_80 = lapply(factors,function(b)diag(s)+80*b/sum(diag(b))))
      st <- distances(v[[g]],v[[h]])
      pairs[[length(pairs)+1L]] <- data.frame(data_seed=seed,g=g,h=h,
        comparison=method, as.list(st), squared_frob_diagonal_share_original=diag_share)
    }
  }
  signal_scores <- classifier_scores(x,signal)
  signal_odds <- sweep(signal_scores,1,signal_scores[,1],"-")
  for (p in dims) {
    cols <- seq_len(p)
    scores <- classifier_scores(m$X[,cols,drop=FALSE],
       lapply(m$Sigma,function(t) t[cols,cols,drop=FALSE]))
    odds <- sweep(scores,1,scores[,1],"-")
    pred <- max.col(scores,ties.method="first")
    # All pairwise differences, not only odds relative to group 1.
    error <- max(vapply(combn(3L,2L,simplify=FALSE), function(ix)
      max(abs((odds[,ix[1]]-odds[,ix[2]]) -
              (signal_odds[,ix[1]]-signal_odds[,ix[2]]))),numeric(1)))
    prefix[[length(prefix)+1L]] <- data.frame(data_seed=seed,p=p,noise=p-s,
        ARI=ari(m$z_true,pred), accuracy=mean(pred==m$z_true),
        oracle_sizes=paste(tabulate(pred,nbins=3),collapse="/"),
        label_disagreements=sum(pred!=max.col(signal_scores,ties.method="first")),
        max_abs_log_odds_error=error)
  }
  oracle[[length(oracle)+1L]] <- oracle_summary(seed,x,m$z_true,signal,"historical_N150")
  # Independent observations at this fixed geometry. Use same reference noise
  # for the two geometries to reduce simulation noise in their comparison.
  set.seed(620082L)
  ntest <- 20000L
  test <- do.call(rbind,lapply(signal,function(t) matrix(rnorm(ntest*s),ntest,s) %*% chol(t)))
  oracle[[length(oracle)+1L]] <- oracle_summary(seed,test,rep(1:3,each=ntest),
                                                signal,"fresh_N60000")
}
for (g in 1:3) {
  ix <- seq_len(s)
  a <- masters[[1]]$Sigma[[g]][ix,ix]-diag(s)
  b <- masters[[2]]$Sigma[[g]][ix,ix]-diag(s)
  seed_diff[[g]] <- data.frame(g=g, from_seed=200L, to_seed=201L,
    factor_Frobenius_change=frob(a-b), normalized_change=frob(a/sum(diag(a))-b/sum(diag(b))),
    factor_matrix_cosine=sum(a*b)/(frob(a)*frob(b)), max_abs_covariance_change=max(abs(a-b)))
}
table_file(do.call(rbind,metrics),"historical_energy")
table_file(do.call(rbind,pairs),"historical_pair_distances")
table_file(do.call(rbind,oracle),"historical_oracle_scores")
table_file(do.call(rbind,prefix),"historical_prefix_check")
table_file(do.call(rbind,seed_diff),"historical_seed_geometry")
