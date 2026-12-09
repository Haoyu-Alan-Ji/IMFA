# Case-level interpretation of a saved Olive RS fit. No fitting.
# Rscript olive_chemistry.R olive_start.rds rs_paper_fit.rds author_map.csv out_dir
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
design <- readRDS(args[1]); f <- readRDS(args[2])$fit
paper <- read.csv(args[3])$archive_MAP
out <- args[4]; dir.create(out,showWarnings=FALSE,recursive=TRUE)
ids <- as.integer(f$reported_clusters); z <- f$z_hat
area <- as.character(design$area); region <- as.character(design$region)
X <- design$X; acids <- colnames(X)
gmode <- f$data_info$posterior_mode_G; take <- which(f$G_store==gmode)
stopifnot(length(z)==nrow(X),length(paper)==length(z), length(take)>0,
          identical(unname(rownames(f$row_pip)),unname(colnames(X))), length(unique(paper))==4L)
write <- function(x, name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE)
comp <- function(x) paste(names(sort(table(x),decreasing=TRUE)),sort(table(x),decreasing=TRUE),sep="=",collapse=" | ")
cs <- lapply(seq_along(ids),function(i) {
  g <- ids[i]; m <- which(z==g)
  data.frame(cluster=g,n=length(m),paper=comp(paper[m]),area=comp(area[m]),region=comp(region[m]),
    Jaccard=mean(vapply(take,function(j) {
      zv<-f$z_store[j,]==g; sum(zv[m])/(length(m)+sum(zv)-sum(zv[m]))
    },numeric(1))),selected=sum(f$row_pip[,i]>=.5))
})
write(do.call(rbind,cs),"group_context")
pair_rows <- acid_rows <- corr_rows <- list()
pairs <- combn(seq_along(ids),2)
for (h in seq_len(ncol(pairs))) {
  i <- pairs[1,h]; j <- pairs[2,h]; a <- ids[i]; b <- ids[j]
  S1 <- f$Sigma[[i]]; S2 <- f$Sigma[[j]]; pooled <- (S1+S2)/2
  d <- f$mu_mean[,i]-f$mu_mean[,j]
  ld <- function(S) as.numeric(determinant(S,logarithm=TRUE)$modulus)
  bm <- drop(crossprod(d,solve(pooled,d)))/8
  bc <- (ld(pooled)-(ld(S1)+ld(S2))/2)/2
  between <- mean(f$psm[z==a,z==b])
  refA <- f$row_pip[,i]>=.5; refB <- f$row_pip[,j]>=.5
  pair_rows[[h]] <- data.frame(g1=a,g2=b,n1=sum(z==a),n2=sum(z==b),
    B_mean=bm,B_cov=bc,B_total=bm+bc,mean_fraction=bm/(bm+bc),
    mean_distance=sqrt(sum(d^2)),Mahalanobis=sqrt(bm*8),
    rel_cov_F=norm(S1-S2,"F")/((norm(S1,"F")+norm(S2,"F"))/2),
    between_PSM=between,selected_difference=sum(refA!=refB),
    mean_abs_PIP_difference=mean(abs(f$row_pip[,i]-f$row_pip[,j])))
  draw_delta <- f$mu_store[,a,take]-f$mu_store[,b,take]
  bands <- t(apply(draw_delta,1,quantile,probs=c(.025,.975)))
  delta_obs <- colMeans(X[z==a,,drop=FALSE])-colMeans(X[z==b,,drop=FALSE])
  acid_rows[[h]] <- data.frame(g1=a,g2=b,acid=acids,estimated_mu_diff=d,
        lower=bands[,1],upper=bands[,2],observed_diff=delta_obs,PIP1=f$row_pip[,i],PIP2=f$row_pip[,j])
  av <- cov2cor(S1); bv <- cov2cor(S2)
  jj <- which(upper.tri(S1),arr.ind=TRUE)
  corr_rows[[h]] <- data.frame(g1=a,g2=b,acid1=acids[jj[,1]],acid2=acids[jj[,2]],
      corr_from_Sigma1=av[jj],corr_from_Sigma2=bv[jj],delta_corr=av[jj]-bv[jj],
      cov1=S1[jj],cov2=S2[jj],delta_cov=S1[jj]-S2[jj])
}
write(do.call(rbind,pair_rows),"pair_separation")
write(do.call(rbind,acid_rows),"pair_fatty_acids")
write(do.call(rbind,corr_rows),"pair_correlations")
small <- do.call(rbind,lapply(ids,function(g) {
  member<-which(z==g); if(length(member)>4L) return(NULL)
  do.call(rbind,lapply(member,function(s) {
    comp <- which(region==region[s] & z!=g)
    if(!length(comp)) return(NULL)
    pct <- vapply(seq_len(ncol(X)), function(j) mean(X[comp,j]<X[s,j])+.5*mean(X[comp,j]==X[s,j]),numeric(1))
    data.frame(g=g,row=s,region=region[s],ref_n=length(comp),acid=acids,standardized_value=X[s,],reference_mid_percentile=pct)
  }))
}))
if(!is.null(small)) write(small,"small_cluster_observations")

# Pair co-assignment of the members in reference groups, independent of draw labels.
# The within-group denominator counts distinct unordered pairs.
F <- f$z_store
maxlab <- max(F)
count_one <- function(m) {
  vapply(seq_len(nrow(F)), function(i) tabulate(F[i,m],nbins=maxlab),integer(maxlab))
}
H <- lapply(ids,function(g) count_one(z==g))
subsets <- list(all=seq_len(nrow(F)),half1=seq_len(nrow(F)%/%2),half2=(nrow(F)%/%2+1L):nrow(F), modal=take)
rows<-list()
for(i in seq_along(ids)) for(j in i:length(ids)) {
  ni<-sum(z==ids[i]);nj<-sum(z==ids[j])
  y<-if(i==j && ni>1) colSums(H[[i]]*(H[[i]]-1))/(ni*(ni-1)) else if(i!=j) colSums(H[[i]]*H[[j]])/(ni*nj) else rep(NA_real_,nrow(F))
  s<-vapply(subsets,function(ix)mean(y[ix]),numeric(1))
  rows[[length(rows)+1L]] <- data.frame(g1=ids[i],g2=ids[j],all=unname(s["all"]),half1=unname(s["half1"]),half2=unname(s["half2"]),modal=unname(s["modal"]))
}
write(do.call(rbind,rows),"coassignment_by_period")

