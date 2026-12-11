# Rebuild only the input geometry and hierarchical initialization from archived training rows.
# Usage: Rscript --vanilla hc_projection.R <synthetic_simulation> <hc_projection.csv>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
archive <- normalizePath(args[1], mustWork = TRUE)
for (pkg in c("digest", "mclust")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package required: ", pkg)
}

verify_case <- function(id, variant) {
  d <- readRDS(file.path(archive, "data", paste0(id, ".rds")))
  fit <- readRDS(file.path(archive, "rs", "fits", sprintf("rs_%s_%s.rds", id, variant)))
  X <- d$X[d$train, , drop = FALSE]
  n <- nrow(X)
  p <- ncol(X)
  settings <- fit$settings
  stopifnot(identical(d$train, fit$train),
            identical(digest::digest(X, "sha256", serializeVersion = 2L), fit$train_hash),
            identical(id, fit$condition), identical(variant, fit$variant))
  Xc <- scale(X, center = TRUE, scale = FALSE)
  eig <- eigen(crossprod(Xc) / (n - 1), symmetric = TRUE)
  edge <- settings$init_noise * (1 + sqrt(p / (n - 1)))^2
  passed <- which(eig$values > edge)
  fallback <- !length(passed)
  K <- min(as.integer(fit$controls$K), p - 1L, n - 1L)
  selected <- if (fallback) seq_len(K) else passed
  projected <- isTRUE(settings$init_projection)
  input <- if (projected) Xc %*% eig$vectors[, selected, drop = FALSE] else X
  method <- settings$init_method
  initial <- as.integer(fit$zinit)
  same_labels <- NA
  same_partition <- NA
  if (method == "hc") {
    geometry <- if (ncol(input) >= n) "hcEII" else "hcVVV"
    tree <- if (geometry == "hcEII") mclust::hcEII(input) else mclust::hcVVV(input)
    rebuilt <- as.integer(mclust::hclass(tree, G = settings$G_init))
    same_labels <- identical(rebuilt, initial)
    same_partition <- isTRUE(all.equal(mclust::adjustedRandIndex(rebuilt, initial), 1))
    stopifnot(same_partition)
  } else {
    geometry <- if (method == "mclust") "Mclust VVV" else "kmeans"
  }
  stopifnot(length(initial) == n, length(unique(initial)) == settings$G_init,
            isTRUE(all.equal(settings$init_noise,
                             settings$bpsi_shape / (settings$bpsi_rate * (settings$a_psi - 1)))))
  data.frame(condition = id, variant = variant, seed = fit$seed, n = n, p = p,
             projected = projected, method = method, input_geometry = geometry, K = K,
             noise_variance = settings$init_noise, eigenvalue_cutoff = edge,
             n_above_cutoff = length(passed),
             fallback_used = projected && fallback,
             projection_dim = if (projected) length(selected) else NA_integer_,
             actual_input_dim = ncol(input), init_G = length(unique(initial)),
             HC_labels_identical = same_labels, HC_partition_identical = same_partition,
             train_sha256 = fit$train_hash, mclust_version = as.character(utils::packageVersion("mclust")),
             dimension_source = if (projected) "reconstructed_from_archived_training_X_and_fit_settings" else "archived_training_X_columns")
}

cases <- do.call(rbind, lapply(c("B12", "B60", "B120", "B240", "composite"), function(id) {
  variants <- if (id == "B240") c("main", "init_hc", "chain2", "start_kmeans", "start_mclust") else c("main", "init_hc")
  do.call(rbind, lapply(variants, function(variant) verify_case(id, variant)))
}))
stopifnot(!anyDuplicated(cases[c("condition", "variant")]))
utils::write.csv(cases, file = args[2], row.names = FALSE, na = "")
