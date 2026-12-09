# Fit a native IMIFA simulation calibration case without exposing truth to the sampler.
# Usage: Rscript native_calibration.R INPUT.rds OUTPUT_DIRECTORY FIT_SEED
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
input <- normalizePath(args[1], mustWork=TRUE)
out <- normalizePath(args[2], mustWork=TRUE)
fit_seed <- as.integer(args[3])
d <- readRDS(input)
X <- as.matrix(d$X)
P <- ncol(X)
N <- nrow(X)
stopifnot(length(d$z_true)==N, length(d$Sigma)==3L, all(is.finite(X)),
          min(ceiling(log(P)), ceiling(log(N)))<=3L)
tag <- sprintf("%s_d%d_s%d", gsub("[^[:alnum:]_-]","_",as.character(d$family)), d$data_seed, fit_seed)
to <- function(suffix) file.path(out, paste0(tag,suffix))
RNGkind("Mersenne-Twister","Inversion","Rejection")
stopifnot(requireNamespace("IMIFA",quietly=TRUE),requireNamespace("clue",quietly=TRUE))
set.seed(fit_seed)
invisible(Rfast::matrnorm(0L,1L,seed=fit_seed))
model_args <- list(X, method="IMIFA",range.G=5L,range.Q=3L,alpha=.5,discount=.1,
    learn.alpha=TRUE,learn.d=TRUE,kappa=0,alpha.hyper=c(2,4),d.hyper=c(1,1),
    n.iters=1200L,burnin=400L,thinning=4L,centering=FALSE,scaling="none",z.init="hc",
    load.switch=TRUE,psi.switch=TRUE,mu.switch=TRUE,score.switch=FALSE,pi.switch=TRUE,
    truncated=TRUE,trunc.G=80L,verbose=FALSE)
warnings_seen <- character()
observe <- function(x) withCallingHandlers(x, warning=function(w) {
  warnings_seen <<- c(warnings_seen,conditionMessage(w))
})
start <- proc.time()[["elapsed"]]
raw <- observe(do.call(IMIFA::mcmc_IMIFA,model_args))
res <- observe(IMIFA::get_IMIFA_results(raw,error.metrics=FALSE))
runtime <- proc.time()[["elapsed"]]-start
s <- if (res$GQ.results$G==1L) rep(1L,N) else as.integer(res$Clust$MAP)
q_pkg <- as.integer(res$GQ.results$Q)
chain <- raw[[1L]][[1L]]
Z <- as.matrix(chain$z.store)
g_draw <- as.integer(chain$G.store)
stopifnot(identical(dim(Z),c(200L,N)), all(g_draw==apply(Z,1,function(z) length(unique(z)))),
          attr(raw,"Method")=="IMIFA",attr(raw,"Init.Z")=="hc",attr(raw,"Factors")==3,
          attr(raw,"G.init")==5, isTRUE(as.logical(attr(raw,"Adapt"))))
ari <- mclust::adjustedRandIndex
mode_g <- as.integer(names(which.max(table(g_draw))))
draws <- which(g_draw==mode_g)
reference <- s
psm <- function(Z) {
  Reduce("+", lapply(seq_len(nrow(Z)),function(i) outer(Z[i,], Z[i,], "==")))/nrow(Z)
}
full_psm <- psm(Z)
cond_psm <- psm(Z[draws,,drop=FALSE])
loss <- vapply(draws,function(i) sum((outer(Z[i,],Z[i,],"==")-cond_psm)^2),numeric(1))
z_dahl <- as.integer(Z[draws[which.min(loss)],])
if (length(unique(s))!=mode_g) reference <- z_dahl
ref_labels <- sort(unique(reference))
reference <- match(reference,ref_labels)
loads <- as.array(chain$load)
stopifnot(length(dim(loads))==4L,dim(loads)[1L]==P,dim(loads)[4L]==nrow(Z))
S <- replicate(mode_g,matrix(0,P,P),simplify=FALSE)
aligned_q <- matrix(0L,nrow=length(draws),ncol=mode_g)
for (ii in seq_along(draws)) {
  b <- draws[ii]
  occupied <- sort(unique(Z[b,]))
  conf <- table(factor(Z[b,],levels=occupied),factor(reference,levels=seq_len(mode_g)))
  perm <- as.integer(clue::solve_LSAP(conf,maximum=TRUE))
  for (ll in seq_along(occupied)) {
    k <- occupied[ll]
    r <- perm[ll]
    q <- chain$Q.store[k,b]
    stopifnot(q<=dim(loads)[2L])
    A <- matrix(loads[,,k,b],P,dim(loads)[2L])
    S[[r]] <- S[[r]] + tcrossprod(A) + diag(chain$psi[,k,b],P,P)
    aligned_q[ii,r] <- q
  }
}
S <- lapply(S, "/", length(draws))
truth <- as.integer(d$z_true)
truth_labels <- sort(unique(truth))
G_true <- length(truth_labels)
tab <- table(factor(truth,levels=truth_labels),factor(reference,levels=seq_len(mode_g)))
cost <- matrix(0,max(dim(tab)),max(dim(tab)))
cost[seq_len(G_true),seq_len(mode_g)] <- tab
matching <- as.integer(clue::solve_LSAP(cost,maximum=TRUE))[seq_len(G_true)]
matched <- matching<=mode_g
matched[matched] <- tab[cbind(which(matched), matching[matched])]>0
rel <- function(a,b) sqrt(sum((a-b)^2)/sum(b^2))
errors <- vapply(seq_len(mode_g),function(k) vapply(seq_len(G_true),function(g) rel(S[[k]],d$Sigma[[g]]),numeric(1)),numeric(G_true))
errors <- matrix(errors,G_true,mode_g)
err_matched <- rep(NA_real_,G_true)
err_matched[matched] <- errors[cbind(which(matched),matching[matched])]
q_ref <- apply(aligned_q,2,function(x) as.integer(names(which.max(table(x)))))
fmt <- function(v) paste(v,collapse="/")
matched_groups <- data.frame(family=d$family,data_seed=d$data_seed,fit_seed=fit_seed,
    true_g=truth_labels,matched_est_g=ifelse(matched,ref_labels[pmin(matching,mode_g)],NA_integer_),
    true_q=rep_len(d$q_true,G_true),est_q_mode=ifelse(matched,q_ref[pmin(matching,mode_g)],NA_integer_),
    Sigma_relative_F=err_matched, matched_overlap=ifelse(matched,tab[cbind(seq_len(G_true),pmin(matching,mode_g))],0L))
metric <- data.frame(family=d$family,data_seed=d$data_seed,fit_seed=fit_seed,p=P,N=N,
    MAP_ARI=ari(truth,s),Dahl_ARI=ari(truth,z_dahl),G_MAP=length(unique(s)),G_mode=mode_g,
    P_G3=mean(g_draw==3),P_Gmode=mean(g_draw==mode_g),
    G_counts=paste(paste0(names(table(g_draw)),"=",as.integer(table(g_draw))),collapse=";"),
    sizes=fmt(as.integer(table(s))),largest_prop=max(table(s))/N,giant_gt80=max(table(s))/N>.80,
    q_package_MAP=fmt(q_pkg),q_modal_aligned=fmt(q_ref),
    Sigma_mean_relative_F=if(mode_g==G_true && all(matched)) mean(err_matched) else NA_real_,
    Sigma_alloc_weighted_relative_F=sum(tab*errors)/N,
    init_ARI=ari(truth,as.integer(attr(raw[[1L]],"Z.init"))),
    init_sizes=fmt(as.integer(table(attr(raw[[1L]],"Z.init")))),
    active_slice_max=max(chain$act.store),n_at_slice_cap=sum(chain$act.store>=80L),
    Q_request=attr(raw,"Factors"),Q_exceeded_warning=any(grepl("exceeded initial",warnings_seen)),
    conditional_draws=length(draws),elapsed_sec=runtime,
    x_sha256=digest::digest(X,algo="sha256",serializeVersion=2L))
answer <- list(raw=raw,results=res,z_hat=s,z_dahl=z_dahl,Z=Z,G_trace=g_draw,
    Sigma=S,q_draws_aligned=aligned_q,covariance_reference=reference,
    matched_groups=matched_groups, full_PSM=full_psm,metrics=metric,x_sha256=metric$x_sha256,
    warnings=warnings_seen,settings=model_args[-1],
    versions=sapply(c("IMIFA","mclust","Rfast","clue"),function(k) as.character(packageVersion(k))),
    R=R.version.string)
saveRDS(answer,to("_native.rds"))
write.csv(metric,to("_metrics.csv"),row.names=FALSE)
write.csv(matched_groups,to("_covariance.csv"),row.names=FALSE)
write.csv(data.frame(i=seq_len(N),truth=truth,MAP=s,Dahl=z_dahl),to("_partitions.csv"),row.names=FALSE)
print(metric,row.names=FALSE)
