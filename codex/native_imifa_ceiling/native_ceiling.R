args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]
repo <- normalizePath(args[2], mustWork=TRUE)
out <- normalizePath(args[3], mustWork=TRUE)
data_seed <- as.integer(args[4])
p <- as.integer(args[5])
fit_seed <- if (length(args)>=6L) as.integer(args[6]) else NA_integer_
RNGkind("Mersenne-Twister","Inversion","Rejection")
file_data <- file.path(out,sprintf("data_d%d_p%d.rds",data_seed,p))
if (mode=="prepare") {
  source(file.path(repo,"R","simfun.R"))
  m <- simfun_study(n=50,p=240,q=c(2,3,4),active=5,loadings=c(2,4,6),
                    psi=1,equal_energy=FALSE,seed=data_seed)
  cols <- seq_len(p)
  X <- m$X[,cols,drop=FALSE]
  V <- lapply(m$Sigma,function(a) a[cols,cols,drop=FALSE])
  L <- lapply(m$Lambda,function(a) a[cols,,drop=FALSE])
  ss <- seq_len(5L)
  scores <- sapply(V,function(a) {
    ch <- chol(a[ss,ss,drop=FALSE])
    -sum(log(diag(ch)))-.5*colSums(backsolve(ch,t(X[,ss,drop=FALSE]),transpose=TRUE)^2)
  })
  oracle <- max.col(scores,ties.method="first")
  info <- list(X=X,truth=m$z_true,z_true=m$z_true,oracle=oracle,Sigma=V,Lambda=L,
               gamma_true=m$gamma_true[cols,,drop=FALSE],p=p,data_seed=data_seed,
               sha256=digest::digest(X,algo="sha256",serializeVersion=2L))
  saveRDS(info,file_data,version=2)
  cat(info$sha256,mclust::adjustedRandIndex(info$truth,oracle),"\n")
}
if (mode=="fit") {
  d <- readRDS(file_data)
  stopifnot(digest::digest(d$X,algo="sha256",serializeVersion=2L)==d$sha256)
  stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("clue",quietly=TRUE))
  set.seed(fit_seed)
  invisible(Rfast::matrnorm(0L,1L,seed=fit_seed))
  fit_args <- list(d$X,method="IMIFA",range.G=5L,range.Q=min(8L,p-1L),alpha=.5,
                   n.iters=1200L,burnin=400L,thinning=4L,centering=FALSE,scaling="none",
                   z.init="hc",learn.alpha=TRUE,discount=.1,learn.d=TRUE,kappa=0,
                   alpha.hyper=c(2,4),d.hyper=c(1,1),load.switch=TRUE,psi.switch=TRUE,
                   mu.switch=TRUE,score.switch=FALSE,pi.switch=TRUE,
                   truncated=TRUE,trunc.G=80L,verbose=FALSE)
  warn <- messages <- character(0)
  start <- proc.time()[["elapsed"]]
  observe <- function(expr) withCallingHandlers(expr,warning=function(w) {
    warn <<- c(warn,conditionMessage(w))
  },message=function(m) {
    messages <<- c(messages,conditionMessage(m))
  })
  raw <- observe(do.call(IMIFA::mcmc_IMIFA,fit_args))
  results <- observe(IMIFA::get_IMIFA_results(raw,error.metrics=FALSE))
  zhat <- if (results$GQ.results$G==1L) rep(1L,nrow(d$X)) else as.integer(results$Clust$MAP)
  chain <- raw[[1L]][[1L]]
  Z <- as.matrix(chain$z.store)
  g <- as.integer(chain$G.store)
  stopifnot(identical(dim(Z),c(200L,nrow(d$X))),length(g)==nrow(Z),
            all(g==apply(Z,1L,function(z) length(unique(z)))))
  answer <- list(raw=raw,results=results,z_hat=zhat,Z=Z,G_trace=g,timing=proc.time()[["elapsed"]]-start,
                 warnings=warn,messages=messages,dataset_hash=d$sha256,controls=fit_args[-1],
                 versions=sapply(c("IMIFA","Rfast","mclust"),function(pk) as.character(packageVersion(pk))),
                 R=R.version.string, seed=fit_seed,p=p,data_seed=data_seed)
  dest <- file.path(out,sprintf("fit_d%d_p%d_s%d.rds",data_seed,p,fit_seed))
  tmp <- tempfile(pattern="native-",tmpdir=out)
  saveRDS(answer,tmp)
  stopifnot(file.rename(tmp,dest))
  cat("DONE",data_seed,p,fit_seed,mclust::adjustedRandIndex(d$truth,zhat),table(zhat),dest,"\n")
}