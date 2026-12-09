# Rscript --vanilla replay.R <repository> <empty working directory>
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
repo <- normalizePath(args[1],mustWork=TRUE)
src <- file.path(repo,"codex","candidate_b_reassessment")
work <- args[2L]
dir.create(work,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(work),length(list.files(work,all.files=TRUE,no..=TRUE))==0L)
work <- normalizePath(work)
utils::unzip(file.path(src,"inputs_and_fits.zip"),exdir=work)
out <- file.path(work,"results")
dir.create(out)
run <- function(name,...) {
  x <- c("--vanilla",shQuote(file.path(src,name)),shQuote(c(...)))
  if(system2(file.path(R.home("bin"),"Rscript"),x)!=0L) stop("Failed: ",name)
}
p_all <- c(12L,20L,60L,150L,240L)
truth <- file.path(work,"truth_check")
for(p in p_all) {
  run("make_data.R",repo,truth,as.character(p))
  for(ds in c(3101L,3102L)) {
    file <- file.path("data",sprintf("B_p%d_d%d.rds",p,ds))
    stopifnot(identical(readRDS(file.path(work,file)),readRDS(file.path(truth,file))))
  }
}
oracle <- do.call(rbind,lapply(p_all,function(p)
  read.csv(file.path(truth,"data",sprintf("oracle_p%d.csv",p)))))
write.csv(oracle,file.path(out,"oracle_and_checksums.csv"),row.names=FALSE)
native_files <- list.files(file.path(work,"native"),"^native_p[0-9]+_d[0-9]+_s[0-9]+[.]rds$")
dims <- sort(unique(as.integer(sub("^native_p([0-9]+)_.*","\\1",native_files))))
run("compare_fits.R",work,out,paste(dims,collapse=","))
run("block_scores.R",repo,work,out)
run("known_z_clean.R",repo,work,out)
run("initialization_check.R",work,out)
run("scenario_tables.R",out)
# Diagnostic at p=12 only. Keep it separate from the calibrated comparison.
alt <- file.path(work,"q6_clean"); altout <- file.path(out,"q6_clean")
dir.create(altout)
dir.create(file.path(alt,"data"));dir.create(file.path(alt,"rs"))
for(ds in c(3101L,3102L)) {
  f <- sprintf("B_p12_d%d.rds",ds)
  stopifnot(file.copy(file.path(work,"data",f),file.path(alt,"data",f)))
}
rs12 <- list.files(file.path(work,"rs"),"^rs_p12_.*[.]rds$",full.names=TRUE)
stopifnot(length(rs12)==3L,all(file.copy(rs12,file.path(alt,"rs"))))
run("compare_fits.R",alt,altout,"clean");run("block_scores.R",repo,alt,altout)
cat("Recomputed from stored fits in",out,"\n")
