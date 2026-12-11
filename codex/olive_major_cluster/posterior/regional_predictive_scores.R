# Rscript regional_predictive_scores.R <local saved fit directory> <benchmark directory> <output directory>
# After training, compare the local models on each region's held-out oils. Equal posterior draw counts per chain.
a <- commandArgs(TRUE)
loc <- a[1]; bench <- a[2]; out <- a[3]
input <- readRDS(file.path(loc,"blind_input.rds"))
geo <- read.csv(file.path(bench,"evidence","author_map.csv"))
fit <- function(i,g,ch) readRDS(file.path(loc,sprintf("f%d_g%d_c%d.rds",i,g,ch)))
mix_log <- function(x) { m <- apply(x,1L,max); m + log(rowMeans(exp(x-m))) }
part <- lapply(1:4,function(i){
  chain <- lapply(1:2,function(g) lapply(1:2,function(ch) fit(i,g,ch)))
  ix <- which(input$fold==i); ids <- input$ids[ix]
  lp <- lapply(chain,function(by_chain){
    stopifnot(all(vapply(by_chain,function(x) identical(x$held,ids),logical(1))))
    mix_log(sapply(by_chain,function(x) x$score[ix]))
  })
  data.frame(id=ids,fold=i,region=geo$region[ids],M1=lp[[1]],M2=lp[[2]],gain=lp[[2]]-lp[[1]])
})
points <- do.call(rbind,part)
stopifnot(all.equal(sort(points$id),sort(input$ids)),abs(sum(points$gain)+72.46001)<1e-4)
groups <- as.list(sort(unique(points$region)))
names(groups) <- unlist(groups, use.names=FALSE)
groups[["Sicily + North Apulia"]] <- c("Sicily","North Apulia")
groups[["All parent"]] <- unique(points$region)
result <- do.call(rbind,lapply(names(groups),function(s) {
    g <- points$gain[points$region %in% groups[[s]]]
    data.frame(region=s,n=length(g),improved=sum(g>0),mean=mean(g),median=median(g),sum=sum(g),min=min(g),max=max(g))
}))
write.csv(result,file.path(out,"heldout_gain_by_region.csv"),row.names=FALSE)
print(result[,c("region","n","improved","mean","sum")],row.names=FALSE)
