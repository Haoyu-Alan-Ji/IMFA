# Rscript --vanilla historical_fit.R <isolated IMIFA 2.1.0 library> <output directory>
args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages(library(IMIFA))
stopifnot(as.character(packageVersion("IMIFA")) == "2.1.0")
out <- normalizePath(args[2],mustWork=TRUE)
raw_file <- file.path(out, "native_210_raw.rds")
if (file.exists(raw_file)) stop("Raw chain already exists")
data(olive, package="IMIFA")
# The author did not publish an RNG state. Use the predeclared project seed for both native versions.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(700)
invisible(Rfast::matrnorm(0L,1L,seed=700L))
print(sessionInfo())
cat("Starting original Olive call, 50000 iterations\n")
t0 <- proc.time()[["elapsed"]]
raw <- IMIFA::mcmc_IMIFA(olive, method="IMIFA", n.iters=50000, verbose=FALSE,score.switch=FALSE)
runtime <- proc.time()[["elapsed"]]-t0
saveRDS(list(raw=raw,seconds=runtime),paste0(raw_file,".part"),compress=FALSE)
stopifnot(file.rename(paste0(raw_file,".part"),raw_file))
cat("Completed original native chain in",runtime,"seconds\n")
