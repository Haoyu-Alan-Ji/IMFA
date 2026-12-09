# Replay initialization and intercept the Gibbs entry before its first sweep.
# Rscript --vanilla capture_initial.R OUTPUT_DIRECTORY
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
work <- normalizePath(args[1])
expr <- parse(file=file.path(work,"run_current_native.R"))
head_is <- function(x,s) is.call(x) && identical(x[[1]],as.name(s))
assigned <- function(x,name) head_is(x,"<-") && identical(x[[2]],as.name(name))
end <- which(vapply(expr,assigned,logical(1),"start"))
for(i in seq_len(end-1L)) {
 x<-expr[[i]]
 # The fit script blocks overwrites. This script only enters initialization.
 if(!head_is(x,"if")) eval(x,envir=.GlobalEnv)
}
ns <- asNamespace("IMIFA")
rec <- new.env()
trace(".gibbs_IMIFA",where=ns,print=FALSE,tracer=quote({
 rec$x <- data.frame(alpha=cluster$pi.alpha,discount=discount,G=G,Q=Q,trunc_G=trunc.G,
     rho=rho,prop=prop,epsilon=epsilon,b0=b0,b1=b1,psi_alpha=psi.alpha,kappa=kappa,
     learn_alpha=learn.alpha,learn_d=learn.d,force_Qg=forceQg)
 rec$beta <- as.numeric(psi.beta)
 stop("init_checked_no_sweeps",call.=FALSE)
}))
tryCatch(do.call(IMIFA::mcmc_IMIFA,c(list(dat=X),controls)),error=function(e) {
 if(!identical(conditionMessage(e),"init_checked_no_sweeps")) stop(e)
})
stopifnot(exists("x",rec,inherits=FALSE),rec$x$alpha==1,rec$x$discount==0,
          all.equal(rec$beta,psi_beta,tolerance=1e-10))
write.csv(rec$x,file.path(work,"current_initial_controls.csv"),row.names=FALSE)
write.csv(data.frame(variable=colnames(X),psi_beta=rec$beta),file.path(work,"current_psi_beta.csv"),row.names=FALSE)
print(rec$x)

