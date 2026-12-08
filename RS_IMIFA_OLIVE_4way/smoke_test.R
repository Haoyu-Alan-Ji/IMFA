# Tiny interface checks only. Run in the directory containing the two modified R files.
source("rs_imifa_mcmc.R")
source("rs_imifa.R")

set.seed(991)
X <- matrix(rnorm(36L * 6L), ncol = 6L)
X[1:12, 1:2] <- X[1:12, 1:2] + 2
colnames(X) <- paste0("V", seq_len(ncol(X)))

common <- list(X = X, K = 2L, n_iter = 24L, burn = 8L, thin = 4L,
               init_method = "kmeans", init_projection = FALSE,
               spectral_init = "none", split_merge = FALSE,
               label_moves = FALSE, empty_label_moves = FALSE,
               a_psi = 3, bpsi_shape = 4, bpsi_rate = 2,
               seed = 991L, verbose = FALSE)

finite <- do.call(group_sparse_mifa,
                  c(common, list(G = 3L,
                                 equal_weights = FALSE, mix_alpha = 1)))
stopifnot(identical(finite$settings$mixture, "finite"),
          finite$settings$G == 3L,
          ncol(finite$mix_store) == 3L,
          all(abs(rowSums(finite$mix_store) - 1) < 1e-8),
          all(finite$z_hat %in% seq_len(3L)),
          is.null(finite$pyp))

infinite <- do.call(group_sparse_imifa,
                    c(common, list(mixture = "PYP", G_init = 3L,
                                   G_max = 15L, learn_alpha = FALSE,
                                   learn_discount = FALSE)))
stopifnot(identical(infinite$settings$mixture, "PYP"),
          length(infinite$G_store) == 4L,
          !is.null(infinite$pyp),
          all(infinite$z_hat %in% seq_len(15L)))

cat("RS-MIFA and RS-IMIFA interface smoke tests passed.\n")
