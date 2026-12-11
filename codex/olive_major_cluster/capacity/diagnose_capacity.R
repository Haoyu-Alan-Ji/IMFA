# Rscript diagnose_capacity.R <olive_start.rds> <K6 RS compact checkpoint> <output directory>
a<-commandArgs(TRUE);stopifnot(length(a)==3)
s<-readRDS(a[1]);f<-readRDS(a[2])$fit;o<-normalizePath(a[3])
X<-s$X; region<-s$region; z<-f$z_hat
stopifnot(identical(dim(X),c(572L,8L)),length(unique(z))==9L)
ids<-as.integer(f$reported_clusters)
# Fixed baseline evaluation set: the seven main components of the existing representative partition.
major<-ids[as.integer(table(factor(z,levels=ids)))>2L]
stopifnot(length(major)==7L,sum(z %in% major)==569L)
tab<-table(region=factor(region,levels=unique(region)),cluster=factor(z,levels=major))
sec<-apply(tab,2,function(y)sort(y,decreasing=TRUE)[2])
parent<-major[which.max(sec)];rank_region<-rownames(tab)[order(tab[,as.character(parent)],decreasing=TRUE)]
emit<-function(df,name)write.csv(df,file.path(o,name),row.names=FALSE,na="")
frob<-function(S)sqrt(sum(S^2))
long<-function(S,name,id,subgroup) {
 k<-which(upper.tri(S,diag=TRUE),arr.ind=TRUE)
 data.frame(cluster=id,subset=subgroup,matrix=name,acid1=colnames(X)[k[,1]],acid2=colnames(X)[k[,2]],value=S[k])
}
ei<-function(S)eigen(S,symmetric=TRUE,only.values=TRUE)$values
rows<-mats<-eigs<-offsets<-list()
for (g in major) {
    i<-match(g,ids); members<-which(z==g); cf<-f$Sigma[[i]]
    psi<-diag(f$psi_mean[,i]);signal<-cf-psi
    n<-length(members); emp<-cov(X[members,,drop=FALSE])
    if(g==parent){
      ix_region<-lapply(rank_region[tab[rank_region,as.character(g)]>0],function(reg) members[as.character(region[members])==reg])
      names(ix_region)<-rank_region[tab[rank_region,as.character(g)]>0]
    } else ix_region<-list()
    sets<-c(list(parent_all=members),ix_region)
    for (sub in names(sets)) {
      idx<-sets[[sub]]; l<-length(idx); e<-cov(X[idx,,drop=FALSE]); dm<-colMeans(X[idx,,drop=FALSE])-f$mu_mean[,i]
      residual<-e-cf; D<-diag(1/sqrt(diag(cf))); U<-chol(cf)
      ww<-backsolve(U,diag(ncol(X))); Swhite<-t(ww)%*%e%*%ww
      cut<-upper.tri(residual); pos<-which.max(abs(residual[cut])); pair<-which(cut,arr.ind=TRUE)[pos,]
      benchmark<-sqrt((sum(diag(cf))^2+sum(cf^2))/(l-1))
      id<-paste(g,sub)
      rows[[id]]<-data.frame(cluster=g,subset=sub,n=l,q=f$q_hat[i],selected_rows=sum(f$row_pip[,i]>=.5),
         empirical_trace=sum(diag(e)),fitted_trace=sum(diag(cf)),factor_trace=sum(diag(signal)),
         uniqueness_trace=sum(diag(psi)),factor_fraction=sum(diag(signal))/sum(diag(cf)),
         frobenius_empirical=frob(e),frobenius_fit=frob(cf),residual_frobenius=frob(residual),
         residual_rel_empirical=frob(residual)/frob(e),residual_rel_fit=frob(residual)/frob(cf),
         gaussian_reference_rms=benchmark,residual_over_gaussian_rms=frob(residual)/benchmark,
         residual_frobenius_offdiag=sqrt(2*sum(residual[cut]^2)), max_abs_offdiag=abs(residual[pair[1],pair[2]]),
         max_offdiag_signed=residual[pair[1],pair[2]],max_offdiag_pair=paste(colnames(X)[pair],collapse="/"),
         generalized_eigen_min=min(ei(Swhite)),generalized_eigen_max=max(ei(Swhite)),
         relative_mean_shift=sqrt(drop(crossprod(dm,solve(cf,dm)))))
      cenX<-sweep(X[idx,,drop=FALSE],2,f$mu_mean[,i],"-"); stdres<-D%*%residual%*%D
      matrices<-list(empirical=e,fitted=cf,factor=signal,uniqueness=psi,empirical_minus_fitted=residual,
              residual_scaled_by_fitted_sds=stdres,parent_mean_centered_second_moment_minus_fitted=crossprod(cenX)/l-cf)
      mats[[id]]<-do.call(rbind,lapply(names(matrices),function(k)long(matrices[[k]],k,g,sub)))
      eigs[[id]]<-data.frame(cluster=g,subset=sub,index=seq_len(ncol(X)),empirical=ei(e),
               fitted=ei(cf),factor=ei(signal),empirical_minus_fitted=ei(residual),
               generalized_empirical_relative_to_fit=ei(Swhite))
      offsets[[id]]<-data.frame(cluster=g,subset=sub,n=l,acid=colnames(X),sample_mean=colMeans(X[idx,,drop=FALSE]),
                       posterior_parent_mean=f$mu_mean[,i],difference=dm,posterior_parent_PIP=f$row_pip[,i])
    }
    if(g==parent){
       mn<-colMeans(X[members,,drop=FALSE])
       within<-Reduce("+",lapply(ix_region,function(idx)(length(idx)-1)*cov(X[idx,,drop=FALSE])))/(n-1)
       between<-Reduce("+",lapply(ix_region,function(idx)length(idx)*tcrossprod(colMeans(X[idx,,drop=FALSE])-mn)))/(n-1)
       stopifnot(max(abs(emp-within-between))<1e-10)
       mats[[paste0(g,"_decomp")]]<-rbind(long(within,"within_region_contribution",g,"parent_all"),
                   long(between,"between_region_means_contribution",g,"parent_all"))
       emit(data.frame(parent=g,n=n,region=names(ix_region),individuals=lengths(ix_region),
              parent_trace=sum(diag(emp)),within_region_trace=sum(diag(within)),
              between_region_trace=sum(diag(between)),between_region_fraction=sum(diag(between))/sum(diag(emp))),
              "parent_geographic_decomposition.csv")
    }
}
emit(do.call(rbind,rows),"capacity_covariance_diagnostics.csv")
emit(do.call(rbind,mats),"capacity_covariance_matrices.csv")
emit(do.call(rbind,eigs),"capacity_covariance_eigenvalues.csv")
emit(do.call(rbind,offsets),"capacity_means_and_PIP.csv")
emit(f$spectrum[f$spectrum$cluster%in%major,],"capacity_posterior_spectrum.csv")
emit(as.data.frame(tab),"seven_major_region_counts.csv")
gidx<-match(parent,ids); m<-which(f$G_store==f$data_info$posterior_mode_G)
qdist<-table(factor(f$q_store[m,parent],levels=0:f$settings$K))
emit(data.frame(parent=parent,q=0:f$settings$K,count=as.integer(qdist),prob=as.numeric(prop.table(qdist))),
     "parent_effective_rank.csv")
cat("parent",parent,"major rows",sum(z%in%major),"modal draws",length(m),"\n")
print(tab[,as.character(parent)]);print(do.call(rbind,rows)[sapply(rows,function(x)x$cluster)==parent,
      c("subset","n","residual_frobenius","residual_rel_empirical","residual_over_gaussian_rms",
        "max_offdiag_pair","max_offdiag_signed","relative_mean_shift")])
