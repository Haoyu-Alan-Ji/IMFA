# Rscript diagnose_draws.R <olive_paper_benchmark> <output dir>
# The samples, representative fit and candidate alternative means/covariances are fixed.
# Region labels are read only for retrospective summaries, never used in clustering.
args <- commandArgs(TRUE)
bench <- normalizePath(args[1]); out <- normalizePath(args[2])
f <- readRDS(file.path(bench,"rs_k6","rs_paper_compact.rds"))$fit
X <- readRDS(file.path(bench,"rs","olive_start.rds"))$X
geo <- read.csv(file.path(bench,"evidence","author_map.csv"),stringsAsFactors=FALSE)
stopifnot(identical(geo$id,seq_len(nrow(X))),length(f$z_hat)==nrow(X))
z <- f$z_hat
major <- as.integer(names(which(table(z)>5)))
selected <- which(z %in% major)
tab <- table(factor(geo$region[selected]),factor(z[selected],levels=major))
region_owner <- major[apply(tab,1,which.max)]
g <- as.integer(names(which.max(table(region_owner))))
members <- which(z==g)
R <- geo$region
families <- names(sort(table(R[members]),decreasing=TRUE))
n <- nrow(f$z_store)
period <- list(all=seq_len(n),early=seq_len(n%/%2),late=(n%/%2+1L):n,
               modal=which(f$G_store==f$data_info$posterior_mode_G))
emit <- function(x,file) write.csv(x,file.path(out,paste0(file,".csv")),row.names=FALSE,na="")
piece <- list()
# Count unordered within-region pairs and cross-region pairs sharing any draw label.
Z <- f$z_store[,members,drop=FALSE]
labs <- sort(unique(as.integer(Z)))
counts <- lapply(families,function(aa) {
  ix <- which(R[members]==aa)
  vapply(labs,function(k)rowSums(Z[,ix,drop=FALSE]==k),numeric(n))
})
for (a in seq_along(families)) for(b in a:length(families)) {
  within <- a==b
  na <- sum(R[members]==families[a]); nb <- sum(R[members]==families[b])
  pairs <- if(within) choose(na,2) else na*nb
  together <- if(within) rowSums(counts[[a]]*(counts[[a]]-1)/2) else rowSums(counts[[a]]*counts[[b]])
  frac <- together/pairs
  # Do both regions have different modal draw-specific labels? Ignore ties and account for them.
  modes <- function(mat) ifelse(rowSums(mat==apply(mat,1,max))==1L,max.col(mat,ties.method="first"),NA_integer_)
  ma <- modes(counts[[a]]); mb <- modes(counts[[b]])
  for(p in names(period)){
    j <- period[[p]]
    piece[[length(piece)+1]] <- data.frame(region_a=families[a],region_b=families[b],n_a=na,n_b=nb,
        draws=length(j),period=p,coassigned_mean=mean(frac[j]),q025=unname(quantile(frac[j],.025)),
        q975=unname(quantile(frac[j],.975)),majority_different=mean(ma[j]!=mb[j],na.rm=TRUE),
        majority_tie=mean(is.na(ma[j])|is.na(mb[j])))
  }
}
emit(do.call(rbind,piece),"parent_draw_coassignment")
# Scores compare existing major components only. Covariances are posterior means.
ld <- vapply(major,function(h) {
    L <- chol(f$Sigma[[h]])
    y <- forwardsolve(t(L),t(sweep(X[members,,drop=FALSE],2,f$mu_mean[,h])))
    -.5*(ncol(X)*log(2*pi)+2*sum(log(diag(L)))+colSums(y^2))
},numeric(length(members)))
altern <- which(major!=g)
best <- altern[max.col(ld[,altern,drop=FALSE],ties.method="first")]
margin <- ld[,which(major==g)]-ld[cbind(seq_along(members),best)]
w <- lapply(families,function(s) {
    ix <- which(R[members]==s)
    data.frame(region=s,n=length(ix),parent=g,best_parent_count=sum(margin[ix]>0),
      margin_mean=mean(margin[ix]),margin_median=median(margin[ix]),margin_min=min(margin[ix]),
      most_frequent_alternative=as.integer(names(which.max(table(major[best[ix]])))))
})
emit(do.call(rbind,w),"parent_component_density_margins")
chem <- lapply(major,function(h) {
  id <- which(z==h)
  pip <- f$row_pip[,h]; mu <- f$mu_mean[,h]; S <- f$Sigma[[h]]
  tri <- which(upper.tri(S),arr.ind=TRUE); C <- cov2cor(S)
  ij <- tri[which.max(abs(C[tri])),]
  region_names <- sort(table(R[id]),decreasing=TRUE)
  data.frame(component=h,size=length(id),region_counts=paste(names(region_names),region_names,sep="=",collapse="/"),
     q_mode=f$q_hat[h],selected=paste(rownames(f$row_pip)[pip>=.5],collapse="/"),
     top_high_acid=colnames(X)[which.max(mu)],top_high_standardized_mu=max(mu),
     top_low_acid=colnames(X)[which.min(mu)],top_low_standardized_mu=min(mu),
     strongest_cor_acids=paste(colnames(X)[ij],collapse="/"),cor=C[ij[1],ij[2]])
})
emit(do.call(rbind,chem),"seven_major_profiles")
