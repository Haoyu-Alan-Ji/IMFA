# Analyse the summaries recovered by recover.R; no model fitting occurs here.
args <- commandArgs(TRUE)
folder <- normalizePath(args[1])
obs <- readRDS(file.path(folder,"observations.rds"))
X <- obs$X; N <- nrow(X); P <- ncol(X); J <- choose(N,2)
models <- list(RS_MIFA="rs.rds",native_MIFA="native.rds")
geo <- list(Area3=obs$area,Region9=obs$region)
collection <- list()
collect <- function(key,x) { collection[[key]] <<- rbind(collection[[key]],x) }
paircount <- function(x) x*(x-1)/2
normF <- function(A) sqrt(sum(A^2))
for (model in names(models)) {
    obj <- readRDS(file.path(folder,models[[model]]))
    z <- obj$labels; g <- sort(unique(z)); G <- length(g); n <- tabulate(z)
    stopifnot(identical(g,seq_len(G)),ncol(obj$pip)==G,length(obj$Sigma)==G)
    if(model=="RS_MIFA") {
        stopifnot(identical(as.integer(n),c(91L,28L,4L,85L,30L,180L,98L,56L)),
          round(mclust::adjustedRandIndex(z,obs$area),4)==.4920,
          round(mclust::adjustedRandIndex(z,obs$region),4)==.6787)
    } else {
        stopifnot(round(mclust::adjustedRandIndex(z,obs$area),4)==.3870,
          round(mclust::adjustedRandIndex(z,obs$region),4)==.6158)
        if(length(args)>=2L) stopifnot(identical(z,readRDS(args[2])$MIFA$labels))
    }
    recorded <- obj$zdraw
    stopifnot(ncol(recorded)==N,nrow(recorded)==1000L)
    Gdraw <- apply(recorded,1,function(v)length(unique(v)))
    for(k in sort(unique(Gdraw))) collect("occupancy",data.frame(model=model,G=k,
      draws=sum(Gdraw==k),prob=mean(Gdraw==k)))
    matched_size <- vapply(seq_len(nrow(recorded)),function(b){
        v<-recorded[b,]; t<-table(z,v); m<-max(nrow(t),ncol(t))
        square<-matrix(0,m,m);square[seq_len(nrow(t)),seq_len(ncol(t))]<-t
        hit<-as.integer(clue::solve_LSAP(square,maximum=TRUE))[seq_len(G)]
        tot<-colSums(square);ifelse(square[cbind(seq_len(G),hit)]>0,tot[hit],0)
    },numeric(G))
    threshold <- if(model=="RS_MIFA") .5 else .9
    keep <- obj$pip>=threshold
    dimnames(keep)<-list(colnames(X),g)
    out <- data.frame(model=model,component=g,n=n,matched_occupied=rowMeans(matched_size>0),
      post_mean_matched_size=rowMeans(matched_size),effective_q=as.integer(obj$q),
      selected_n=colSums(keep),selected_acids=apply(keep,2,function(v)paste(colnames(X)[v],collapse=",")),
      largest_pip=apply(obj$pip,2,max),trace=NA_real_,offdiag_frob_frac=NA_real_,
      covariance_effective_rank=NA_real_,common_variance_frac=NA_real_,dominant_factor_frac=NA_real_)
    for(j in g) {
        S<-obj$Sigma[[j]]; ev<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
        out$trace[j]<-sum(diag(S));out$offdiag_frob_frac[j]<-normF(S-diag(diag(S)))/normF(S)
        out$covariance_effective_rank[j]<-sum(ev)^2/sum(ev^2)
        F<-S-diag(obj$psi[,j],P)
        out$common_variance_frac[j]<-sum(diag(F))/sum(diag(S))
        out$dominant_factor_frac[j]<-if(sum(diag(F))>0)max(eigen(F,symmetric=TRUE,only.values=TRUE)$values)/sum(diag(F)) else NA_real_
        collect("features",data.frame(model=model,component=j,feature=colnames(X),mean=obj$mu[,j],
            probability=obj$pip[,j],selected=keep[,j],uniqueness=obj$psi[,j],common_variance=diag(F)))
    }
    pairs <- do.call(rbind,lapply(combn(g,2,simplify=FALSE),function(ab){
        a<-ab[1];b<-ab[2]; d<-obj$mu[,a]-obj$mu[,b]; A<-obj$Sigma[[a]]; B<-obj$Sigma[[b]]
        maha<-sqrt(drop(crossprod(d,solve((A+B)/2,d))))
        j<-which.max(abs(d))
        k<-which.max(abs(obj$pip[,a]-obj$pip[,b]))
        data.frame(model=model,a=a,b=b,n_a=n[a],n_b=n[b],mean_L2=sqrt(sum(d^2)),mahalanobis=maha,
           rel_cov_frob=normF(A-B)/sqrt(normF(A)*normF(B)),support_delta=sum(keep[,a]!=keep[,b]),
           top_mean_feature=colnames(X)[j],top_mean_diff=d[j],top_probability_feature=colnames(X)[k],
           top_probability_delta=obj$pip[k,a]-obj$pip[k,b])
    }))
    collect("component_pairs",pairs)
    for(j in g) {
        subset<-pairs[pairs$a==j|pairs$b==j,]; r<-subset[which.min(subset$mahalanobis),]
        out$nearest[j]<-if(r$a==j)r$b else r$a; out$nearest_mahal[j]<-r$mahalanobis
        out$nearest_mean_L2[j]<-r$mean_L2; out$nearest_rel_cov[j]<-r$rel_cov_frob
        out$nearest_support_delta[j]<-r$support_delta;out$nearest_mean_feature[j]<-r$top_mean_feature
    }
    for(s in names(geo)) {
        y<-geo[[s]]; counts<-table(y,z)
        S<-sum(paircount(rowSums(counts))); C<-sum(paircount(n))
        true_pairs<-sum(paircount(counts)); expected<-S*C/J; denominator<-(S+C)/2-expected
        ari<-(true_pairs-expected)/denominator
        agreement_pairs<-colSums(paircount(counts)); contribution<-(agreement_pairs-S/J*paircount(n))/denominator
        stopifnot(abs(ari-sum(contribution))<1e-12,abs(ari-mclust::adjustedRandIndex(y,z))<1e-12)
        out[[paste0(s,"_majority")]]<-rownames(counts)[apply(counts,2,which.max)]
        out[[paste0(s,"_purity")]]<-apply(counts,2,max)/n
        out[[paste0(s,"_ARI_contribution")]]<-contribution
        out[[paste0(s,"_merged_pairs")]]<-paircount(n)-agreement_pairs
        # Clone a geographic category's pair accounting, not a latent truth assertion.
        for(k in seq_len(nrow(counts))) {
            cc<-counts[k,]; H<-sum(cc); near<-sum(paircount(cc)); nlarge<-max(cc)
            collect("geo_fragmentation",data.frame(model=model,level=s,geography=rownames(counts)[k],
              n=H,occupied_by=sum(cc>0),dominant_n=nlarge,dominant_share=nlarge/H,
              split_pairs=paircount(H)-near,splitting_frac=(paircount(H)-near)/paircount(H),
              distribution=paste0(which(cc>0),"=",cc[cc>0],collapse=" ")))
        }
        collect("geo_metrics",data.frame(model=model,level=s,N=N,G=G,ARI=ari,
          same_geo_same_fit=true_pairs,same_geo_diff_fit=S-true_pairs,diff_geo_same_fit=C-true_pairs,
          diff_geo_diff_fit=J-S-C+true_pairs,purity=sum(apply(counts,2,max))/N))
        frame <- as.data.frame(counts,stringsAsFactors=FALSE)
        names(frame)<-c("geography","component","n")
        collect("contingency",cbind(model=model,level=s,frame))
    }
    collect("cluster_geometry",out)
    # Descriptive coarsening only: greedy increases in fitted pooled Gaussian -2 log-likelihood.
    # Every candidate and every edge is fitted without geographic labels. K is externally specified.
    groups<-as.list(g)
    mu<-lapply(g,function(j)as.numeric(obj$mu[,j])); cov<-obj$Sigma; sizes<-as.numeric(n)
    ld<-function(S)as.numeric(determinant(S,logarithm=TRUE)$modulus)
    for(step in seq_len(G-1L)) {
        edges<-combn(seq_along(groups),2,simplify=FALSE)
        proposals<-lapply(edges,function(edge){
            a<-edge[1]; b<-edge[2]; mass<-sizes[a]+sizes[b]; w<-sizes[a]/mass
            d<-mu[[a]]-mu[[b]]
            A<-w*cov[[a]]+(1-w)*cov[[b]]+w*(1-w)*tcrossprod(d)
            list(score=mass*ld(A)-sizes[a]*ld(cov[[a]])-sizes[b]*ld(cov[[b]]),
                 mu=w*mu[[a]]+(1-w)*mu[[b]],Sigma=A)
        })
        best<-which.min(vapply(proposals,"[[",numeric(1),"score"));prop<-proposals[[best]]
        a<-edges[[best]][1]; b<-edges[[best]][2]
        groups[[a]]<-sort(c(groups[[a]],groups[[b]]));groups<-groups[-b]
        mu[[a]]<-prop$mu;mu<-mu[-b];cov[[a]]<-prop$Sigma;cov<-cov[-b]
        sizes[a]<-sizes[a]+sizes[b];sizes<-sizes[-b]
        newz<-integer(length(z));for(j in seq_along(groups))newz[z %in% groups[[j]]]<-j
        collect("coarsening",data.frame(model=model,K=length(groups),loss=prop$score,
         groups=paste(vapply(groups,function(v)paste(v,collapse="+"),character(1)),collapse=" / "),
         area_ARI=mclust::adjustedRandIndex(newz,obs$area),
         region_ARI=mclust::adjustedRandIndex(newz,obs$region)))
    }
}
for (key in names(collection)) write.csv(collection[[key]],file.path(folder,paste0(key,".csv")),row.names=FALSE)
