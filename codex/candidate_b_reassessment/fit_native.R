# Native IMIFA, frozen controls for the N=150 panel with the recorded range.Q.
# Usage: Rscript fit_native.R path/to/B_p12_d3101.rds native_dir 700 Q
args <- commandArgs(trailingOnly=TRUE)
input <- normalizePath(args[1],mustWork=TRUE)
out <- normalizePath(args[2],mustWork=TRUE)
fit_seed <- as.integer(args[3])
stopifnot(length(args)==4L)
Q <- as.integer(args[4])
d <- readRDS(input)
X <- d$X
N <- nrow(X)
P <- ncol(X)
stopifnot(N==150L,all(table(d$z_true)==50L),min(ceiling(log(P)),ceiling(log(N)))<=Q)
path <- file.path(out,sprintf("native_p%d_d%d_s%d.rds",P,d$data_seed,fit_seed))
if(file.exists(path)) stop("This compact fit already exists: ",path)
RNGkind("Mersenne-Twister","Inversion","Rejection")
stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("clue",quietly=TRUE))
set.seed(fit_seed)
invisible(Rfast::matrnorm(0L,1L,seed=fit_seed))
settings <- list(method="IMIFA",range.G=5L,range.Q=Q,alpha=.5,discount=.1,
    learn.alpha=TRUE,learn.d=TRUE,kappa=0,alpha.hyper=c(2,4),d.hyper=c(1,1),
    n.iters=1200L,burnin=400L,thinning=4L,centering=FALSE,scaling="none",z.init="hc",
    load.switch=TRUE,psi.switch=TRUE,mu.switch=TRUE,score.switch=FALSE,pi.switch=TRUE,
    truncated=TRUE,trunc.G=80L,verbose=FALSE)
warn <- messages <- character(0)
observe <- function(x) withCallingHandlers(x,warning=function(w) {
  warn <<- c(warn,conditionMessage(w))
},message=function(m) {
  messages <<- c(messages,conditionMessage(m))
})
t0 <- proc.time()[["elapsed"]]
raw <- observe(do.call(IMIFA::mcmc_IMIFA,c(list(X),settings)))
res <- observe(IMIFA::get_IMIFA_results(raw,error.metrics=FALSE))
elapsed <- proc.time()[["elapsed"]]-t0
ch <- raw[[1L]][[1L]]
Z <- as.matrix(ch$z.store)
Gdraw <- as.integer(ch$G.store)
G <- as.integer(names(which.max(table(Gdraw))))
stopifnot(identical(dim(Z),c(200L,N)), all(Gdraw==apply(Z,1,function(z) length(unique(z)))),
          attr(raw,"Method")=="IMIFA",attr(raw,"Factors")==Q,attr(raw,"G.init")==5L,
          all(attr(raw,"Uni.Meth")=="unconstrained"),isTRUE(as.logical(attr(raw,"Adapt"))))
s_raw <- if (res$GQ.results$G==1L) rep(1L,N) else as.integer(res$Clust$MAP)
s <- match(s_raw,sort(unique(s_raw)))
stopifnot(length(s)==N,max(s)<=G)
bix <- which(Gdraw==G)
# Save only compressed parameters. Accumulating scatter once per
# component keeps memory bounded without expanding the sparse 4-D loading array.
L <- ch$load
is_sparse <- inherits(L,"simple_sparse_array")
ldim <- if(is_sparse) L$dim else dim(L)
stopifnot(ldim[1L]==P,ldim[4L]==nrow(Z))
K <- ldim[2L]
if(is_sparse) bydraw <- split(seq_along(L$v),factor(L$i[,4L],levels=seq_len(nrow(Z))))
stack <- replicate(G,matrix(0,P,K*length(bix)),simplify=FALSE)
means <- psi <- matrix(0,P,G)
w_mean <- numeric(G)
aligned_q <- matrix(0L,length(bix),G)
for (ii in seq_along(bix)) {
  b <- bix[ii]
  lab <- sort(unique(Z[b,]))
  cont <- table(factor(Z[b,],levels=lab),factor(s,levels=seq_len(G)))
  perm <- if(G==1L) 1L else as.integer(clue::solve_LSAP(cont,maximum=TRUE))
  w <- ch$pi.prop[lab,b]
  stopifnot(sum(w)>0)
  w <- w/sum(w)
  if(is_sparse) entries <- bydraw[[b]]
  for(j in seq_along(lab)) {
    k <- lab[j]
    g <- perm[j]
    q <- ch$Q.store[k,b]
    stopifnot(q<=K)
    cols <- (ii-1L)*K+seq_len(q)
    if(is_sparse) {
      v <- entries[L$i[entries,3L]==k]
      if(length(v)) {
        ii_factor <- L$i[v,2L]
        stopifnot(all(ii_factor<=q))
        pos <- cbind(L$i[v,1L], (ii-1L)*K+ii_factor)
        stack[[g]][pos] <- L$v[v]
      }
    } else if(q) {
      stack[[g]][,cols] <- matrix(L[,seq_len(q),k,b],P,q)
    }
    aligned_q[ii,g] <- q
    means[,g] <- means[,g]+ch$mu[,k,b]
    psi[,g] <- psi[,g]+ch$psi[,k,b]
    w_mean[g] <- w_mean[g]+w[j]
  }
}
means <- means/length(bix)
psi <- psi/length(bix)
w_mean <- w_mean/length(bix)
S <- lapply(seq_len(G),function(g) tcrossprod(stack[[g]])/length(bix)+diag(psi[,g],P))
q_mode <- vapply(seq_len(G),function(g) as.integer(names(which.max(table(aligned_q[,g])))),integer(1))
stopifnot(abs(sum(w_mean)-1)<1e-10,all(is.finite(means)))
answer <- list(method="native",p=P,data_seed=d$data_seed,fit_seed=fit_seed,
    hash=digest::digest(X,algo="sha256",serializeVersion=2L),partition=s,reference=s,
    raw_MAP_labels=s_raw,G_trace=Gdraw,Z=Z,mu=means,Sigma=S,weights=w_mean,q=q_mode,
    q_package=as.integer(res$GQ.results$Q),q_draws=aligned_q,psi=psi,
    G_mode=G,mode_draws=bix,G_package=res$GQ.results$G,
    init=as.integer(attr(raw[[1L]],"Z.init")),slice=as.integer(ch$act.store),
    warnings=warn,messages=messages,settings=settings,package_uni=attr(raw,"Uni.Meth"),
    runtime_sec=elapsed,package_version=as.character(packageVersion("IMIFA")),
    R=R.version.string)
tmp <- tempfile(pattern="native_",tmpdir=out)
saveRDS(answer,tmp)
stopifnot(file.rename(tmp,path))
cat("COMPLETE p",P,"data",d$data_seed,"fit",fit_seed,"ARI",mclust::adjustedRandIndex(d$z_true,s),
    "G",G,"sizes",as.integer(table(s)),"q",q_mode,"P(Gtrue)",mean(Gdraw==3),"elapsed",elapsed,"\n")
