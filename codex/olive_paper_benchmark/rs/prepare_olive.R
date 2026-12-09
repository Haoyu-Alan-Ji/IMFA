# Build the original standardized input and allocation from the version-matched source.
# This script does not run MCMC. Rscript prepare_olive.R <IMIFA 2.1.0 library> <archive RDA> <output RDS>
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
suppressPackageStartupMessages(library(IMIFA))
suppressPackageStartupMessages(library(mclust))
stopifnot(as.character(packageVersion("IMIFA")) == "2.1.0")
data("olive", package = "IMIFA")
e <- new.env(parent = baseenv())
load(args[2L], envir = e)
h <- e$resIMIFA
M <- as.matrix(olive[, vapply(olive, is.numeric, logical(1)), drop = FALSE])
column_sd <- getFromNamespace(".col_vars", "IMIFA")(M, std = TRUE)
X <- getFromNamespace(".scale2", "IMIFA")(M, center = TRUE, scale = column_sd)
stopifnot(identical(dim(X), c(572L, 8L)), max(abs(X - scale(M))) < 1e-10)
x_archive <- attr(h, "Dataset")
archive_x_error <- if (is.matrix(x_archive) && identical(dim(x_archive),dim(X))) max(abs(X - x_archive)) else NA_real_
if (!is.na(archive_x_error)) stopifnot(archive_x_error < 1e-10)
G0 <- 25L
Z0 <- mclust::hc(X, minclus = G0, modelName = "VVV", use = "VARS")
z_start <- as.integer(mclust::hclass(Z0, G = G0))
stopifnot(identical(sort(unique(z_start)), seq_len(G0)), length(z_start) == nrow(X))
# Reduced archive stores metadata under nested structures in some releases.
display <- list(attributes = setdiff(names(attributes(h)), "names"), components = names(h),
                initial_partition_metadata = if (is.null(h$Clust)) NULL else names(h$Clust))
print(display)
cat("Historical vs base scale max abs", max(abs(X-scale(M))), "archive", archive_x_error, "\n")
cat("Historical HC initial sizes", tabulate(z_start), "\n")
cat("Encoded input digest", digest::digest(X,algo="sha256",serializeVersion=2L), "\n")
cat("Initial labels digest", digest::digest(z_start,algo="sha256",serializeVersion=2L), "\n")
# Native source calls rgamma for the starting concentration after bnpControl's prior draws.
# Recover seed-700 scalar initial values using just the archived function's standardization
# and hyperparameter initialization. Stop before the original HC and before every Gibbs call.
fit_entry <- IMIFA::mcmc_IMIFA
expressions <- as.list(body(fit_entry))
is_start <- function(expr) is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
     identical(expr[[2L]], as.name("init.start"))
cut <- which(vapply(expressions, is_start, logical(1L)))
stopifnot(length(cut) == 1L)
body(fit_entry) <- as.call(c(expressions[seq_len(cut - 1L)], list(quote(
    list(X=dat, alpha=alpha, discount=discount, mu_variance=sigma.mu, G_init=G.init, cap=trunc.G)
))))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(700L)
invisible(Rfast::matrnorm(0L,1L,seed=700L))
initial <- fit_entry(olive, method="IMIFA", n.iters=50000, verbose=FALSE, score.switch=FALSE)
stopifnot(max(abs(X-initial$X)) == 0, initial$G_init == 25L, initial$cap == 50L,
    all(abs(initial$mu_variance - 100) < 1e-9))
cat("Exact native setup for this seeded run: alpha",format(initial$alpha,digits=17),"discount",
     format(initial$discount,digits=17),"mu variance",max(initial$mu_variance),"\n")
ans <- list(X = X, z_start = z_start, initial_alpha = initial$alpha, initial_discount = initial$discount, area = olive$area, region = olive$region,
     prep = list(IMIFA = as.character(packageVersion("IMIFA")), mclust = as.character(packageVersion("mclust")),
                 G_init = G0, code = "mclust::hclass(mclust::hc(X,minclus=25,modelName='VVV',use='VARS'),G=25)",
                 archive_X_max_abs_error = archive_x_error,
                 input_sha256 = digest::digest(X,algo="sha256",serializeVersion=2L),
                 init_sha256 = digest::digest(z_start,algo="sha256",serializeVersion=2L)))
saveRDS(ans, args[3L])


