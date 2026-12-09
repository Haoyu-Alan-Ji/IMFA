# Rscript --vanilla recover_draws.R <unpacked prior experiment> <outdir> <data seed> <fit seed>
args <- commandArgs(TRUE)
base <- args[1]; out <- args[2]; ds <- as.integer(args[3]); fs <- as.integer(args[4])
file <- file.path(out,sprintf("draws_p60_d%d_s%d.rds",ds,fs))
if(file.exists(file)) stop("Saved draws already exist")
d <- readRDS(file.path(base,"data",sprintf("B_p60_d%d.rds",ds)))
f <- readRDS(file.path(base,"native",sprintf("native_p60_d%d_s%d.rds",ds,fs)))
stopifnot(identical(d$hash,f$hash),f$settings$method=="IMIFA",f$settings$range.Q==5L)
stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("clue",quietly=TRUE))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(fs)
invisible(Rfast::matrnorm(0L,1L,seed=fs))
raw <- do.call(IMIFA::mcmc_IMIFA,c(list(d$X),f$settings))
ch <- raw[[1L]][[1L]]
stopifnot(identical(as.matrix(ch$z.store),f$Z),identical(as.integer(ch$G.store),f$G_trace))
P <- ncol(d$X); G <- f$G_mode; ref <- f$partition
load <- as.array(ch$load)
saved <- lapply(f$mode_draws,function(b) {
  labs <- sort(unique(f$Z[b,]))
  tab <- table(factor(f$Z[b,],levels=labs),factor(ref,levels=seq_len(G)))
  order_ref <- order(as.integer(clue::solve_LSAP(tab,maximum=TRUE)))
  labs <- labs[order_ref]
  w <- ch$pi.prop[labs,b]
  LL <- lapply(labs,function(k) {
    q <- ch$Q.store[k,b]
    matrix(load[,seq_len(q),k,b,drop=FALSE],P,q)
  })
  list(L=LL,mu=matrix(ch$mu[,labs,b],P,G),psi=matrix(ch$psi[,labs,b],P,G),
       w=as.numeric(w/sum(w)),b=b)
})
mean_items <- function(items) Reduce("+",items)/length(items)
maxerr <- max(abs(mean_items(lapply(saved,"[[","mu"))-f$mu),
              abs(mean_items(lapply(saved,"[[","psi"))-f$psi),
              abs(mean_items(lapply(saved,"[[","w"))-f$weights))
for(g in seq_len(G)) {
  sig <- mean_items(lapply(saved,function(a) tcrossprod(a$L[[g]])+diag(a$psi[,g],P)))
  maxerr <- max(maxerr,abs(sig-f$Sigma[[g]]))
}
stopifnot(maxerr<1e-9)
saveRDS(list(draws=saved,hash=f$hash,data_seed=ds,fit_seed=fs,maxerr=maxerr,
             z_trace_identical=TRUE,G_trace_identical=TRUE),file,version=2)
cat("matched",ds,fs,length(saved),"modal draws, max parameter difference",maxerr,"\n")
