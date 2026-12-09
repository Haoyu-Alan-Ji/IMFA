# Rscript verify_author_archive.R [output_directory] [CRAN_2.1.0_tarball]
# No package installation or MCMC. Only base R is required.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else getwd()
dir.create(out, showWarnings = FALSE, recursive = TRUE)
pkg <- if (length(args) > 1L) args[2L] else file.path(out, "IMIFA_2.1.0.tar.gz")
if (!file.exists(pkg)) download.file("https://cran.r-project.org/src/contrib/Archive/IMIFA/IMIFA_2.1.0.tar.gz", pkg, mode = "wb")
rd <- "IMIFA/vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda"
dat <- "IMIFA/data/olive.rda"
src <- tempfile("paper-evidence-")
dir.create(src)
untar(pkg, files=c(rd,dat), exdir=src, tar="internal")
load(file.path(src, rd))
load(file.path(src, dat))
stopifnot(identical(names(resIMIFA),c("Clust","Error","GQ.results","Means","Loadings","Uniquenesses")), identical(attr(resIMIFA,"Method"),"IMIFA"), identical(unname(tools::md5sum(file.path(src,rd))),"18359c2794e0f395cf2b3fdd1c06faad"))
z <- as.integer(resIMIFA$Clust$MAP)
area <- olive$area
region <- olive$region
geo4 <- ifelse(as.character(area) == "Northern Italy", ifelse(as.character(region) == "West Liguria", "West Liguria", "East Liguria and Umbria"), as.character(area))
stopifnot(length(z)==572L, sum(geo4=="West Liguria")==51L, sum(area=="Sardinia")==98L)
ari <- function(x,y) {
  tab <- table(x,y)
  pairs <- function(n) sum(n*(n-1)/2)
  a <- pairs(tab)
  b <- pairs(rowSums(tab))
  c <- pairs(colSums(tab))
  expected <- b*c/choose(length(y),2)
  (a-expected)/((b+c)/2-expected)
}
out_csv <- function(tab, name) write.csv(tab,file.path(out,paste0(name,".csv")),row.names=FALSE)
out_csv(data.frame(id=rownames(olive),area,region,four_geographies=geo4,archive_MAP=z),"author_map")
for (lev in c("area","region","geo4")) {
  mat <- table(get(lev),z)
  out_csv(data.frame(geography=rownames(mat),as.data.frame.matrix(mat),check.names=FALSE),paste0("author_confusion_",lev))
}
gc <- resIMIFA$GQ.results$G.Counts
out_csv(data.frame(G=names(gc),count=as.integer(gc),prob=as.numeric(gc)/sum(gc)),"author_G")
qc <- resIMIFA$GQ.results$Q.Counts
rows <- lapply(seq_along(qc),function(g) {
  x <- qc[[g]]
  data.frame(g=g,q=as.numeric(names(x)),count=as.integer(x),prob_given_G4=as.numeric(x)/sum(x))
})
out_csv(do.call(rbind,rows),"author_Q")
a <- resIMIFA$Clust$Alpha
d <- resIMIFA$Clust$Discount
metrics <- c(G_mode=resIMIFA$GQ.results$G,G_p4=as.numeric(gc["4"])/sum(gc),G_CI_lower=unname(resIMIFA$GQ.results$G.CI[1]),G_CI_upper=unname(resIMIFA$GQ.results$G.CI[2]),area_ARI=ari(area,z),region_ARI=ari(region,z),geo4_ARI=ari(geo4,z),alpha_mean=a$post.alpha,d_mean=d$post.disc,posterior_delta0=d$post.kappa,median_PPRE=unname(resIMIFA$Error$Median["PPRE"]),G_initial=attr(resIMIFA,"range.G"),Q_initial=attr(resIMIFA,"range.Q"),posterior_draws=sum(gc))
out_csv(data.frame(measure=names(metrics),value=as.numeric(metrics)),"author_benchmark")
print(metrics,digits=10)
print(table(area,z)); print(table(region,z)); print(table(geo4,z))
print(resIMIFA$GQ.results$Q); print(attr(resIMIFA,"Call")); print(attr(resIMIFA,"Uni.Meth"))


x <- as.matrix(olive[vapply(olive,is.numeric,logical(1))])
standardized <- scale(x)
covX <- cov(standardized)
n <- nrow(x)
p <- ncol(x)
paper_beta <- 1.5/diag(solve(covX))
forced_ridge_beta <- 1.5/diag((3+n/2)*solve(diag(3,p)+crossprod(standardized)/2))
out_csv(data.frame(acid=colnames(x),mean=colMeans(x),sample_sd=apply(x,2,sd),beta_direct=paper_beta,beta_explicit_ridge=forced_ridge_beta),"author_psi_scale")

