# Rscript --vanilla reproduce_olive.R <repo> <output-directory>
# Complete already-built outputs are reused; a new output directory performs the reproduction ab initio.
a<-commandArgs(TRUE);stopifnot(length(a)==2L)
repo<-normalizePath(a[1]);if(!dir.exists(a[2])) dir.create(a[2],recursive=TRUE);out<-normalizePath(a[2])
where<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);scripts<-dirname(normalizePath(where))
rscript<-file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe"else"Rscript")
run<-function(script,...) {
   args<-vapply(c(file.path(scripts,script),...),shQuote,character(1))
   rc<-system2(rscript,c("--vanilla",args));if(rc!=0L)stop("Failed: ",script)
}
getfit<-function(tag){
    target<-file.path(out,paste0(tag,".rds"))
    if(!file.exists(target))run("fit_olive.R",repo,out,tag)
    m<-readRDS(target);stopifnot(identical(m$tag,tag));m
}
# Replay the ten settings documented in this report; geographic metrics do not select a run.
tags<-c("native_IMIFA","RS_IMIFA","native_MIFA9","RS_MIFA9",
        "fixed_025_0","fixed_05_0","fixed_025_01","fixed_05_01","native_MIFA3","RS_MIFA3")
invisible(lapply(tags,getfit))
run("summarise_olive.R",out)
run("plot_olive.R",out)


