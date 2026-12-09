# Recompute the published tables from the saved fits. This never calls a fitting routine.
# Rscript --vanilla replay.R <E:/positron/IMFA> <empty working directory>
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
repo <- normalizePath(args[1], mustWork=TRUE)
source_dir <- file.path(repo,"codex","simfun_design")
work <- args[2]
dir.create(work,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(work),length(list.files(work,all.files=TRUE,no..=TRUE))==0L)
work <- normalizePath(work)
out <- file.path(work,"results")
data_dir <- file.path(work,"data")
dir.create(out); dir.create(data_dir)
native <- file.path(work,"native"); rs <- file.path(work,"rs")
utils::unzip(file.path(source_dir,"calibration_fits.zip"),exdir=work)
run <- function(name,...) {
  command <- file.path(R.home("bin"),"Rscript")
  argv <- c("--vanilla",shQuote(file.path(source_dir,name)),shQuote(c(...)))
  if(system2(command,argv)!=0L) stop("Failed to replay ",name)
}
run("historical_geometry.R", repo,out)
run("calibrate_oracle.R",source_dir,data_dir)
run("oracle_marginals.R",source_dir,data_dir)
run("summarize_calibration.R",native)
run("native_parameters.R",native)
keys <- list.files(native,"_native[.]rds$")
stopifnot(length(keys)==5L)
partitions <- list()
for (f in keys) {
  a <- readRDS(file.path(native,f))
  m <- a$metrics
  rds <- file.path(data_dir,sprintf("candidate_%s_%d.rds",m$family,m$data_seed))
  run("rs_calibration.R","score",repo,rds,as.character(m$fit_seed),rs)
  id <- sub("_native[.]rds$","",f)
  b <- readRDS(file.path(rs,paste0("rs_",id,"_fit.rds")))
  dat <- readRDS(rds)
  stopifnot(identical(m$x_sha256,b$info$data_sha256),length(a$z_hat)==length(b$z))
  partitions[[id]] <- data.frame(family=m$family,data_seed=m$data_seed,fit_seed=m$fit_seed,
    observation=seq_len(nrow(dat$X)),truth=dat$z_true,native_MAP=a$z_hat,native_Dahl=a$z_dahl,RS_Dahl=b$z)
}
write.csv(do.call(rbind,partitions),file.path(out,"partitions.csv"),row.names=FALSE)
run("rs_pairs.R",rs,native)
run("compare_models.R",source_dir,native,rs,out)
for(suffix in c("rows","components","summary")) {
  files <- list.files(rs,paste0("^rs_[ABC]_.*_",suffix,"[.]csv$"),full.names=TRUE)
  stopifnot(length(files)==length(keys))
  dt <- do.call(rbind,lapply(files,read.csv,check.names=FALSE))
  write.csv(dt,file.path(out,paste0("rs_",suffix,".csv")),row.names=FALSE)
}
copy_tables <- function(folder,names) {
  stopifnot(all(file.copy(file.path(folder,names),out,overwrite=TRUE)))
}
copy_tables(data_dir,c("oracle.csv","pairwise.csv","oracle_marginals.csv"))
copy_tables(native,c("native_summary.csv","native_covariance.csv","native_cross_chain.csv",
                     "native_q_covariance_check.csv"))
copy_tables(rs,c("rs_paired_results.csv","rs_support_by_cluster.csv","rs_between_seeds.csv"))
cat("Recomputed tables in",out,"\n")
