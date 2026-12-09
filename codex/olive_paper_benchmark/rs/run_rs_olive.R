# One unchanged RS-IMIFA fit. Rscript run_rs_olive.R <repository> <olive_start.rds> <output dir> [working K=3 or 6]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
K_working <- if(length(args)==4L) as.integer(args[4L]) else 3L
stopifnot(K_working %in% c(3L,6L))
repo <- normalizePath(args[1L])
design <- readRDS(args[2L])
out <- normalizePath(args[3L])
dest <- file.path(out, "rs_paper_fit.rds")
if (file.exists(dest)) stop("Saved fit already present: ", dest)
source(file.path(repo, "R/rs_imifa_mcmc.R"), encoding = "UTF-8")
source(file.path(repo, "R/rs_imifa.R"), encoding = "UTF-8")
X <- design$X
stopifnot(identical(dim(X), c(572L,8L)), length(unique(design$z_start)) == 25L,
          identical(as.numeric(c(design$initial_alpha,design$initial_discount)), c(1,0)))
controls <- list(mixture="PYP", K=K_working, n_iter=10000L, burn=2000L, thin=2L,
    G_init=25L, G_max=50L, z_init=design$z_start, init_method="hc", init_projection=TRUE,
    spectral_init="pooled", pyp_concentration=design$initial_alpha, pyp_discount=design$initial_discount,
    learn_alpha=TRUE, alpha_hyper=c(2,4), learn_discount=TRUE, d_hyper=c(1,1), kappa=.5,
    slice_rho=.75, mu_sd=10, nu1=3, nu2=2, alpha1=2.1, beta1=1, alpha2=3.1, beta2=1,
    rho1=3, rho2=2, omega1=3, omega2=2, a_psi=20, bpsi_shape=38, bpsi_rate=2,
    threshold_mean=1.28, threshold_sd=.5, rank_abs=1.5, rank_prop=.99, pip_cut=.5,
    split_merge=TRUE, label_moves=TRUE, empty_label_moves=TRUE,
    seed=700L, verbose=TRUE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(700L)
warnings_seen <- character()
observe <- function(expr) withCallingHandlers(expr,warning=function(w){
    warnings_seen <<- unique(c(warnings_seen,conditionMessage(w)))
})
source_files <- c("R/rs_imifa.R", "R/rs_imifa_mcmc.R", "test/olive_four_models.qmd")
source_md5 <- setNames(unname(tools::md5sum(file.path(repo,source_files))),source_files)
t0 <- proc.time()[["elapsed"]]
fit <- observe(do.call(group_sparse_imifa, c(list(X=X,truth=NULL,mcmc_backend=rs_imifa_mcmc_current), controls)))
runtime <- proc.time()[["elapsed"]] - t0
checkpoint <- list(fit=fit, runtime_seconds=runtime, prep=design$prep, warnings=warnings_seen,
        R=R.version.string, RNGkind=RNGkind(), mclust=as.character(packageVersion("mclust")),
        clue=as.character(packageVersion("clue")), source_md5=source_md5)
saveRDS(checkpoint, paste0(dest,".part"))
stopifnot(file.rename(paste0(dest,".part"),dest))
stopifnot(identical(fit$data_info$initial_partition,design$z_start),is.null(fit$truth_info),
    identical(dim(fit$z_store),c(4000L,572L)),length(fit$G_store)==4000L,
    isTRUE(fit$settings$split_merge),fit$settings$G_max == 50L)
cat("Done. RS-IMIFA", runtime, "seconds, modal G", fit$data_info$posterior_mode_G, "\n")


