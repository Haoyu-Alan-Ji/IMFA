# Rscript summarize_rs_olive.R <olive_start.rds> <rs_paper_fit.rds> <output dir>
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
design <- readRDS(args[1L])
saved <- readRDS(args[2L])
f <- saved$fit
script_path <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
source(file.path(dirname(normalizePath(script_path)), "spectra_rs_olive.R"),encoding="UTF-8")
out <- normalizePath(args[3L])
emit <- function(x, stem) write.csv(x, file.path(out,paste0("rs_",stem,".csv")), row.names=FALSE,na="")
z <- as.integer(f$z_hat)
G <- f$data_info$posterior_mode_G
ids <- as.integer(f$reported_clusters)
Z <- f$z_store
Gdraw <- as.integer(f$G_store)
B <- nrow(Z)
n <- ncol(Z)
p <- nrow(f$row_pip)
g_infer <- which(Gdraw == G)
early <- intersect(g_infer, seq_len(floor(B/2)))
late <- setdiff(g_infer, early)
group <- function(v) factor(v, levels=ids)
area <- design$area
region <- design$region
stopifnot(identical(ids,sort(unique(z))), G==length(ids),length(Gdraw)==B,n==length(area))
ct <- function(geog) as.data.frame.matrix(table(geog,group(z)))
emit(cbind(area=rownames(ct(area)),ct(area)),"area")
emit(cbind(region=rownames(ct(region)),ct(region)),"region")
ari <- function(x,y) mclust::adjustedRandIndex(as.integer(factor(x)),as.integer(factor(y)))
is_pyp <- !is.null(f$pyp)
alpha_trace <- if(is_pyp) f$pyp$alpha_store else rep(NA_real_,B)
discount_trace <- if(is_pyp) f$pyp$discount_store else rep(NA_real_,B)
cap_probability <- if(is_pyp) f$pyp$slice_summary$cap_hit_probability else NA_real_
mean_tail <- if(is_pyp) f$pyp$slice_summary$mean_tail_mass else NA_real_
name <- if(is_pyp) "RS-IMIFA" else "Controlled finite RS-MIFA G=3"
summary <- data.frame(model=name, draws=B, G_mode=G, G_mode_mass=length(g_infer)/B,
    modalG_draws_half1=length(early),modalG_draws_half2=length(late),
    q_effective=paste(f$q_hat,collapse="/"),G_sizes=paste(tabulate(z)[ids],collapse="/"),
    area_ARI=ari(z,area), region_ARI=ari(z,region), seconds=saved$runtime_seconds,
    alpha_mean=mean(alpha_trace),discount_mean=mean(discount_trace),
    discount_zero=mean(discount_trace==0), slice_ceiling=f$settings$G_max,
    cap_hit_probability=cap_probability, max_slice=max(f$slice_store),
    mean_tail_mass=mean_tail)
emit(summary,"summary")
emit(rs_spectrum(f),"spectrum")
emit(data.frame(G=as.integer(names(table(Gdraw))),draws=as.integer(table(Gdraw)),
    probability=as.numeric(prop.table(table(Gdraw))),
    draws_half1=as.integer(table(factor(head(Gdraw,B%/%2),levels=as.integer(names(table(Gdraw)))))),
    draws_half2=as.integer(table(factor(tail(Gdraw,B-B%/%2),levels=as.integer(names(table(Gdraw))))))),"G")
emit(data.frame(draw=seq_len(B),G=Gdraw,alpha=alpha_trace,discount=discount_trace,
    threshold=f$threshold_store,omega=f$omega_store,slice=f$slice_store,tail_mass=f$tail_mass_store),"traces")
qrows <- clusterrows <- piprows <- list()
half_pip <- function(id, idx){
    if (!length(idx)) return(rep(NA_real_,p))
    rowMeans(matrix(f$row_store[,id,idx,drop=FALSE],p,length(idx)))
}
mean_omit <- function(v) if(length(v)) mean(v) else NA_real_
for (k in seq_along(ids)) {
    id <- ids[k]
    idx <- which(z==id)
    sizes <- f$size_store[,id]
    q <- f$q_store[g_infer,id]
    qrows[[k]] <- data.frame(cluster=id,q_eff=as.integer(names(table(q))),n=as.integer(table(q)),
            probability=as.numeric(prop.table(table(q))))
    pip <- f$row_pip[,k]
    lo <- half_pip(id,early)
    hi <- half_pip(id,late)
    stopifnot(max(abs(half_pip(id,g_infer)-pip))<1e-10)
    piprows[[k]] <- data.frame(cluster=id,fatty_acid=rownames(f$row_pip),PIP=pip,
            selected=pip>=.5,PIP_half1=lo,PIP_half2=hi,mean_loading_row_norm=f$row_norm[,k],
            mean_uniqueness=f$psi_mean[,k],mean_mu=f$mu_mean[,k])
    # Z rows already matched to the representative draw, even outside modal G.
    count_matched <- rowSums(Z[,idx,drop=FALSE]==id)
    member_jaccard <- count_matched/(sizes+length(idx)-count_matched)
    within <- f$psm[idx,idx,drop=FALSE]
    comp <- ct(area)[,as.character(id)]
    cf <- f$Sigma[[k]]
    signal_cov <- cf-diag(f$psi_mean[,k],p)
    clusterrows[[k]] <- data.frame(cluster=id,n_reference=length(idx),
       dominant_area=rownames(ct(area))[which.max(comp)], area_purity=max(comp)/length(idx),
       P_occupied_all=mean(sizes>0), size_mean_all=mean(sizes), size_mean_modal=mean(sizes[g_infer]),
       size_025_modal=unname(quantile(sizes[g_infer],.025)),size_975_modal=unname(quantile(sizes[g_infer],.975)),
       member_Jaccard_mean_all=mean(member_jaccard),member_Jaccard_mean_modal=mean(member_jaccard[g_infer]),
       member_Jaccard_half1=mean_omit(member_jaccard[early]),member_Jaccard_half2=mean_omit(member_jaccard[late]),
       member_PSM_mean_modal=mean_omit(within[upper.tri(within)]),
       q_eff=f$q_hat[k],Pr_q_working_K_modal=mean(q==f$settings$K),
       Pr_q_working_K_half1=mean_omit(f$q_store[early,id]==f$settings$K),
       Pr_q_working_K_half2=mean_omit(f$q_store[late,id]==f$settings$K),selected=paste(names(pip)[pip>=.5],collapse=" / "),
       half_support_disagreements=if(all(is.finite(c(lo,hi)))) sum((lo>=.5)!=(hi>=.5)) else NA_integer_,
       max_half_PIP_change=if(all(is.finite(c(lo,hi)))) max(abs(lo-hi)) else NA_real_,
       mean_abs_offdiag=mean(abs(cf[upper.tri(cf)])),mean_abs_corr=mean(abs(cov2cor(cf)[upper.tri(cf)])),
       mean_diagonal=mean(diag(cf)),factor_trace_share=sum(diag(signal_cov))/sum(diag(cf)))
}
emit(do.call(rbind,piprows),"PIP")
emit(do.call(rbind,clusterrows),"clusters")
emit(do.call(rbind,qrows),"q")
crows <- lapply(seq_along(ids), function(k) {
    ij <- which(upper.tri(f$Sigma[[k]],diag=TRUE),arr.ind=TRUE)
    data.frame(cluster=ids[k],fatty_acid_1=rownames(f$row_pip)[ij[,1]],fatty_acid_2=rownames(f$row_pip)[ij[,2]],
       posterior_covariance=f$Sigma[[k]][ij])
})
emit(do.call(rbind,crows),"covariance")
if (G>=2) {
    pair <- combn(seq_len(G),2,simplify=FALSE)
    measures <- lapply(pair,function(v){
        i <- v[1]; j <- v[2]; A <- f$Sigma[[i]]; D <- f$Sigma[[j]]
        delta <- f$mu_mean[,i]-f$mu_mean[,j]
        active_i <- f$row_pip[,i]>=.5; active_j <- f$row_pip[,j]>=.5
        data.frame(cluster1=ids[i],cluster2=ids[j],
           mean_distance=sqrt(sum(delta^2)),
           Mahalanobis_pooled=sqrt(drop(crossprod(delta,solve((A+D)/2,delta)))),
           covariance_Frobenius=sqrt(sum((A-D)^2)),
           relative_covariance_Frobenius=sqrt(sum((A-D)^2))/(.5*(sqrt(sum(A^2))+sqrt(sum(D^2)))),
           selected_symmetric_difference=sum(active_i!=active_j),
           between_PSM_mean_modal=mean(f$psm[z==ids[i],z==ids[j],drop=FALSE]))
    })
    emit(do.call(rbind,measures),"cluster_pairs")
}
png(file.path(out,"rs_PIP.png"),width=1400,height=max(650,170+G*85),res=150)
par(mar=c(5,5,1,2)); m <- f$row_pip
image(seq_len(p),seq_len(G),m[,rev(seq_len(G)),drop=FALSE],xlab="",ylab="",
      axes=FALSE,zlim=c(0,1),col=hcl.colors(100,"Blues",rev=TRUE))
axis(1,seq_len(p),rownames(m),las=2,cex.axis=.8)
axis(2,seq_len(G),paste("Cluster",rev(ids)),las=2)
for(k in seq_len(G)) text(seq_len(p),G+1-k,sprintf("%.2f",m[,k]),col=ifelse(m[,k]>.65,"white","black"),cex=.8)
dev.off()
print(summary)




