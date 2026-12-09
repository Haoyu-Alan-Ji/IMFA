# 50,000-sweep Olive benchmark under CRAN IMIFA 2.2.0.
# Run: Rscript --vanilla run_current_native.R OUTPUT_DIRECTORY
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- normalizePath(args[1],mustWork=TRUE)
stopifnot(packageVersion("IMIFA")=="2.2.0")
fitfile <- file.path(out,"native_220_draws.rds")
if(file.exists(fitfile)) stop("A checkpoint already exists. Use the summary script.")
data("olive",package="IMIFA",envir=environment())
X <- as.matrix(olive[,vapply(olive,is.numeric,logical(1)),drop=FALSE])
stopifnot(identical(dim(X),c(572L,8L)),identical(colnames(X),names(olive)[3:10]))
Xscaled <- scale(X)
psi_beta <- unname(1.5/diag(solve(cov(Xscaled))))
stopifnot(max(abs(IMIFA::psi_hyper(shape=2.5,dat=Xscaled,type="unconstrained")-psi_beta))<1e-10)
controls <- list(method="IMIFA",n.iters=50000L,burnin=10000L,thinning=2L,
    range.G=25L,range.Q=6L,trunc.G=50L,z.init="hc",centering=TRUE,scaling="unit",
    prec.mu=.01,psi.alpha=2.5,uni.type="unconstrained",uni.prior="unconstrained",
    alpha.d1=2.1,beta.d1=1,alpha.d2=3.1,beta.d2=1,phi.hyper=c(3,2),
    sigma.hyper=c(3,2),adapt=TRUE,cluster.shrink=TRUE,truncated=FALSE,
    prop=.7,eps=.1,b0=.1,b1=5e-5,
    learn.alpha=TRUE,alpha.hyper=c(2,4),learn.d=TRUE,d.hyper=c(1,1),kappa=.5,
    ind.slice=TRUE,rho=.75,IM.lab.sw=TRUE,score.switch=FALSE,verbose=FALSE)
# Specifying beta0 in psi_hyper explicitly switches to its ridge branch.
# Its published fallback value is 3. For Olive the direct precision is available.
# Let alpha and d initialise through the two package defaults, independent of the reported posterior means.
warnings_seen <- messages_seen <- character()
observe <- function(x) withCallingHandlers(x,
   warning=function(w){warnings_seen<<-c(warnings_seen,conditionMessage(w))},
   message=function(m){messages_seen<<-c(messages_seen,conditionMessage(m))})
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(700L)
invisible(Rfast::matrnorm(0L,1L,seed=700L))
start <- proc.time()[["elapsed"]]
raw <- observe(do.call(IMIFA::mcmc_IMIFA,c(list(dat=X),controls)))
runtime <- proc.time()[["elapsed"]]-start
saveRDS(raw,file.path(out,"native_220_raw.rds"),compress="gzip")
stopifnot(attr(raw,"Method")=="IMIFA", attr(raw,"Factors")==6L,attr(raw,"G.init")==25L,
    isTRUE(attr(raw,"Center")),attr(raw,"Scaling")=="unit",all(attr(raw,"Uni.Meth")=="unconstrained"),
    as.logical(attr(raw,"Adapt")),!as.logical(attr(raw,"Truncate")))
# Native z.store uses raw sampler labels, so keep it along with the package MAP.
chain<-raw[[1L]][[1L]]
Z<-as.matrix(chain$z.store); G<-as.integer(chain$G.store)
stopifnot(identical(dim(Z),c(20000L,572L)),length(G)==20000L,all(G==apply(Z,1L,function(x) length(unique(x)))))
prep<-list(raw_x_sha256=digest::digest(X,algo="sha256",serializeVersion=2L),
    scaled_x_sha256=digest::digest(Xscaled,algo="sha256",serializeVersion=2L),
    actual_beta=psi_beta,columns=colnames(X),initial_z=as.integer(attr(raw[[1L]],"Z.init")),
    attrs=attributes(raw)[intersect(names(attributes(raw)),c("Adapt","Alph.step","C.Shrink","Center","Clusters","Disc.step",
       "Equal.Pi","Exchange","Factors","ForceQg","G.init","IM.labsw","Ind.Slice","Init.Z","Kappa0","Label.Switch",
       "Method","Obs","Pitman","Rho","Scale","Scaling","Store","Switch","Thresh","Truncate","TuneZeta","Uni.Meth","Vars"))])
# This checkpoint allows extraction even when optional postprocessing cannot run.
compact<-list(G=G,Z=Z,Q=as.matrix(chain$Q.store),alpha=as.numeric(chain$alpha),
    discount=as.numeric(as.matrix(chain$discount)),slice=as.integer(chain$act.store),psi_beta=psi_beta,
    area=olive$area,region=olive$region,prep=prep,controls=controls,runtime=runtime,
    warnings=warnings_seen,messages=messages_seen,versions=sapply(c("IMIFA","Rfast","clue","mclust","matrixStats","slam"),
       function(p) as.character(packageVersion(p))),R=R.version.string,seed=700L)
saveRDS(compact,fitfile)
post_t<-proc.time()[["elapsed"]]
res<-observe(IMIFA::get_IMIFA_results(raw,z.avgsim=TRUE,error.metrics=FALSE))
post_sec<-proc.time()[["elapsed"]]-post_t
compact_post<-list(G=res$GQ.results$G,Q=res$GQ.results$Q,MAP=as.integer(res$Clust$MAP),
             GQ=res$GQ.results,clust_fields=names(res$Clust),runtime=post_sec,
             warnings=warnings_seen,messages=messages_seen)
# Preserve the package's own raw posterior clustering summary in addition to the sampled arrays.
if(is.null(compact_post$MAP) || length(compact_post$MAP)!=nrow(X)) stop("Package MAP unavailable")
saveRDS(compact_post,file.path(out,"native_220_summary.rds"))
cat("IMIFA 2.2.0 50k retained",length(G),"mode",compact_post$G,"Q",as.integer(compact_post$Q),
  "Area ARI",mclust::adjustedRandIndex(olive$area,compact_post$MAP),
  "alpha",mean(compact$alpha),"discount",mean(compact$discount),"runtime",runtime,"post",post_sec,"\n")
