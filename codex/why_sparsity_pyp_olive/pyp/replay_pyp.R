# Usage: Rscript replay_pyp.R REPO OUTPUT_DIR fit|summary
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,args[3]%in%c("fit","summary"))
repo<-normalizePath(args[1],mustWork=TRUE)
scripts<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out<-normalizePath(args[2],mustWork=TRUE)
dir.create(file.path(out,"fits"),showWarnings=FALSE)
bin<-file.path(R.home("bin"),"Rscript")
call<-function(file,...) {
 args<-c(file.path(scripts,file),as.character(c(...)))
 status<-system2(bin,vapply(args,shQuote,character(1)))
 if(status!=0L) stop("Failed: ",file)
}
call("pyp_prior.R",out)
call("prepare_inputs.R",repo,file.path(out,"base"))
if(args[3]=="fit") for (p in c(60,240)) for(ds in c(3101,3102)) for(a in c(.25,.5)) for(d in c(0,.1)) {
 file<-file.path(out,"fits",sprintf("a%03d_d%03d_p%d_d%d_s700.rds",round(100*a),round(100*d),p,ds))
 if(!file.exists(file)) call("fit_fixed_pyp.R",repo,file.path(out,"base","data"),file.path(out,"fits"),p,ds,a,d)
}
call("summarize_pyp.R",repo,out)

call("verify_pyp.R",repo,out)
call("write_pyp_section.R",out)
