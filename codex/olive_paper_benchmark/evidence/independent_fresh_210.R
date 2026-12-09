# Independent postprocessing of one saved 2.1.0 native chain; no sampler call.
# Rscript independent_fresh_210.R <refit_compact.rds or raw RDS> <CRAN 2.1.0 source tar.gz> <out>
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
raw <- readRDS(args[1])
if (is.null(raw[["raw",exact=TRUE]])) {
  stopifnot(!is.null(raw$Z), !is.null(raw$Q), length(raw$G)==20000L)
  ch <- list(z.store=raw$Z, Q.store=raw$Q, G.store=raw$G, alpha=raw$alpha,
             discount=list(v=raw$discount[raw$discount!=0]))
  raw$seconds <- raw$metrics$runtime_fit_seconds
} else {
  ch <- raw$raw[[1]][[1]]
}
dir.create(args[3],showWarnings=FALSE,recursive=TRUE)
archive <- tempfile()
dir.create(archive)
files <- c("IMIFA/data/olive.rda","IMIFA/vignettes/res_olive_IMIFA__Edited-Vignette-only-Version.rda")
untar(args[2], files=files, exdir=archive, tar="internal")
for (f in files) load(file.path(archive,f))
paper <- as.integer(resIMIFA$Clust$MAP)
area <- olive$area
region <- olive$region
geo4 <- ifelse(area=="Northern Italy", ifelse(olive$region=="West Liguria","West Liguria","East Liguria and Umbria"),as.character(area))
ari <- function(x,y) {
  t <- table(x,y)
  pairs <- function(z) sum(z*(z-1)/2)
  a <- pairs(rowSums(t)); b <- pairs(colSums(t)); exp <- a*b/choose(sum(t),2)
  (pairs(t)-exp)/((a+b)/2-exp)
}
write_table <- function(x, name) write.csv(x,file.path(args[3],paste0("fresh_210_",name,".csv")),row.names=FALSE)
gtable <- table(ch$G.store)
g <- as.integer(names(which.max(gtable)))
idx <- which(ch$G.store==g)
stopifnot(g==length(unique(paper)), length(ch$G.store)==nrow(ch$z.store), ncol(ch$z.store)==length(paper), all(ch$z.store[idx,]>=1 & ch$z.store[idx,]<=g))
N <- length(paper)
permutations <- function(x) {
  if (length(x)==1L) return(matrix(x,1L,1L))
  do.call(rbind, lapply(x,function(k) cbind(k,permutations(setdiff(x,k)))))
}
P <- permutations(seq_len(g))
cells <- sweep((P-1L)*g,2,seq_len(g),"+")
alignment <- function(z, ref) {
  tab <- tabulate(z+(ref-1L)*g,nbins=g*g)
  scores <- rowSums(matrix(tab[cells], ncol=g))
  P[which.max(scores),]
}
G1 <- ch$z.store[idx[1],]
count <- archive_count <- matrix(0L,nrow=N,ncol=g)
q <- matrix(NA_integer_,nrow=g,ncol=length(idx))
archive_matched_q <- q
for (i in seq_along(idx)) {
  j <- idx[i]
  z <- ch$z.store[j,]
  m <- alignment(z,G1)
  mp <- alignment(z,paper)
  addr <- seq_len(N)+N*(m[z]-1)
  addr_p <- seq_len(N)+N*(mp[z]-1)
  count[addr] <- count[addr]+1L
  archive_count[addr_p] <- archive_count[addr_p]+1L
  q[m,i] <- ch$Q.store[seq_len(g),j]
  archive_matched_q[mp,i] <- ch$Q.store[seq_len(g),j]
}
map <- max.col(count,ties.method="first")
mt <- alignment(map,paper)
aligned <- mt[map]
amap <- max.col(archive_count,ties.method="first")
qm <- vapply(seq_len(g), function(i) as.integer(names(which.max(table(q[which(mt==i),])))),integer(1))
qm2 <- apply(archive_matched_q,1,function(v) as.integer(names(which.max(table(v)))))
modalq <- do.call(rbind,lapply(seq_len(g), function(i) {
  qq<-table(q[which(mt==i),]); data.frame(paper_cluster=i,q=as.integer(names(qq)),count=as.integer(qq),probability=unname(as.numeric(qq)/sum(qq)))
}))
write_table(data.frame(G=as.integer(names(gtable)),count=as.integer(gtable),fraction=as.integer(gtable)/sum(gtable)),"G")
write_table(modalq,"Q")
write_table(data.frame(id=rownames(olive),area=area,region=olive$region,paper=paper,fresh_MAP=aligned,direct_archive_aligned=amap),"partition")
metrics<-c(draws=length(ch$G.store),modal_G=g,Pr_Gmode=mean(ch$G.store==g),G_CI_low=unname(quantile(ch$G.store,.025)),G_CI_high=unname(quantile(ch$G.store,.975)),ARI_paper=ari(paper,aligned),ARI_area=ari(area,aligned),ARI_region=ari(olive$region,aligned),ARI_four=ari(geo4,aligned),agree_paper=sum(aligned==paper),agree_second_template=sum(aligned==amap),alpha=mean(ch$alpha),discount=sum(ch$discount$v)/length(ch$G.store),d_zero=sum(ch$discount$v==0)/length(ch$G.store)+1-length(ch$discount$v)/length(ch$G.store),runtime_seconds=raw$seconds)
write_table(data.frame(metric=names(metrics),value=as.numeric(metrics)),"metrics"); print(metrics,digits=9)
cat("Fresh clusters aligned to author; fresh then archived Q modes\n"); print(qm); print(qm2); print(resIMIFA$GQ.results$Q)
for (what in c("paper","area","region","geo4")) {
  tb<-table(get(what),aligned); print(tb); write_table(data.frame(row=rownames(tb),as.data.frame.matrix(tb),check.names=FALSE),paste0("confusion_",what))
}



