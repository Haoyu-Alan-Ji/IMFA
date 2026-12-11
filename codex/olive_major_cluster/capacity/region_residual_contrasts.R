# Rscript region_residual_contrasts.R <capacity output directory>
a<-commandArgs(TRUE);p<-normalizePath(a[1]);rd<-function(name)read.csv(file.path(p,name))
M<-rd("capacity_covariance_matrices.csv");means<-rd("capacity_means_and_PIP.csv")
groups<-rd("parent_geographic_decomposition.csv"); g<-groups$parent[1L]
major<-M[M$cluster==g,,drop=FALSE]; acids<-unique(means$acid)
mat<-function(sub,which) {
  x<-major[major$subset==sub & major$matrix==which,];S<-matrix(0,length(acids),length(acids),dimnames=list(acids,acids))
  ij<-cbind(match(x$acid1,acids),match(x$acid2,acids));S[ij]<-x$value;S[ij[,2:1]]<-x$value;S
}
cf<-mat("parent_all","fitted")
within<-mat("parent_all","within_region_contribution");between<-mat("parent_all","between_region_means_contribution")
emp<-mat("parent_all","empirical")
Aout<-data.frame(acid=acids,sample_variance=diag(emp),pooled_within_contribution=diag(within),
   between_means_contribution=diag(between),between_fraction=diag(between)/diag(emp))
write.csv(Aout,file.path(p,"parent_decomposition_by_acid.csv"),row.names=FALSE)
pairs<-combn(groups$region,2,simplify=FALSE)
r<-lapply(pairs,function(pair){
  A<-pair[1L];B<-pair[2L]
  mA<-means[means$cluster==g & means$subset==A,]
  mB<-means[means$cluster==g & means$subset==B,];stopifnot(identical(mA$acid,mB$acid))
  delta<-mA$sample_mean-mB$sample_mean
  S1<-mat(A,"empirical");S2<-mat(B,"empirical");D<-S1-S2
  pool<-((mA$n[1]-1)*S1+(mB$n[1]-1)*S2)/(mA$n[1]+mB$n[1]-2)
  diag_ii<-which.max(abs(diag(D)));abs_off<-abs(D);abs_off[!upper.tri(D)] <- -Inf
  off<-arrayInd(which.max(abs_off),dim(D));ne<-which.max(abs(delta))
  data.frame(first=A,second=B,n_first=mA$n[1],n_second=mB$n[1],
     mean_euclidean=sqrt(sum(delta^2)),largest_mean_acid=acids[ne],signed_largest_mean_delta=delta[ne],
     pooled_mahalanobis=sqrt(drop(crossprod(delta,solve(pool,delta)))),
     parent_metric_mean_distance=sqrt(drop(crossprod(delta,solve(cf,delta)))),
     covariance_frobenius=sqrt(sum(D^2)),max_variance_acid=acids[diag_ii],max_variance_delta=diag(D)[diag_ii],
     max_covariance_pair=paste(acids[off],collapse="/"),max_covariance_delta=D[off])
})
write.csv(do.call(rbind,r),file.path(p,"parent_region_pairs.csv"),row.names=FALSE)
print(do.call(rbind,r)[,c("first","second","mean_euclidean","pooled_mahalanobis","covariance_frobenius")])
