# Use only oracle- and native-eligible datasets named for this calibration.
# Fit: Rscript --vanilla rs_calibration.R fit <repo> <dataset.rds> <fit-seed> <outdir>
# Recompute tables: Rscript --vanilla rs_calibration.R score <repo> <dataset.rds> <fit-seed> <outdir>
args <- commandArgs(TRUE)
mode <- match.arg(args[1], c("fit","score"))
repo <- normalizePath(args[2]); infile <- normalizePath(args[3]); outdir <- normalizePath(args[5])
seed <- as.integer(args[4])
dat <- readRDS(infile); X <- as.matrix(dat$X)
id <- data.frame(family=as.character(dat$family),data_seed=as.integer(dat$data_seed),fit_seed=seed)
stopifnot(nrow(id)==1L,!anyNA(id),ncol(X)>=3L)
key <- sprintf("%s_d%d_s%d",id$family,id$data_seed,id$fit_seed)
path <- function(suffix)file.path(outdir,paste0("rs_",key,"_",suffix))
hash_X <- digest::digest(X,algo="sha256",serializeVersion=2L)
if (mode=="fit") {
    if(file.exists(path("fit.rds")))stop("Saved fit already exists; use score mode to evaluate.")
    source(file.path(repo,"R","rs_imifa_mcmc.R"),encoding="UTF-8")
    source(file.path(repo,"R","rs_imifa.R"),encoding="UTF-8")
    ctrl <- list(K=min(8L,ncol(X)-1L),G_init=5L,G_max=80L,mixture="PYP",
       n_iter=1200L,burn=400L,thin=4L,init_method="hc",init_projection=TRUE,
       spectral_init="pooled",pyp_concentration=.5,pyp_discount=.1,slice_rho=.75,
       learn_alpha=TRUE,alpha_hyper=c(2,4),learn_discount=TRUE,d_hyper=c(1,1),kappa=0,
       split_merge=FALSE,label_moves=TRUE,empty_label_moves=TRUE,
       a_psi=20,bpsi_shape=38,bpsi_rate=2,pip_cut=.5,seed=seed,verbose=FALSE)
    elapsed0 <- proc.time()[["elapsed"]]
    notes <- character()
    f <- tryCatch(withCallingHandlers(do.call(group_sparse_imifa,c(list(X=X,truth=NULL,mcmc_backend=rs_imifa_mcmc_current),ctrl)),warning=function(w){
       notes<<-c(notes,conditionMessage(w));invokeRestart("muffleWarning")
    }),error=function(e){
       writeLines(c(conditionMessage(e),notes),path("error.txt"));stop(e)
    })
    info <- list(elapsed=proc.time()[["elapsed"]]-elapsed0,warnings=notes,data_sha256=hash_X,
        source_md5=tools::md5sum(file.path(repo,"R",c("rs_imifa.R","rs_imifa_mcmc.R"))),
        R=R.version.string,base_settings=ctrl,model_settings=f$settings,session=sessionInfo())
    stopifnot(identical(f$settings$mixture,"PYP"),!is.null(f$pyp),is.null(f$finite_mixture),
              is.null(f$truth_info),nrow(f$z_store)==200L)
    saveRDS(list(info=info,z=f$z_hat,Z=f$z_store,G_trace=f$G_store,
        reported=f$reported_clusters,q=f$q_hat,pip=f$row_pip,selected=f$selected,
        Sigma=f$Sigma,mu=f$mu_mean,psi=f$psi_mean,psm=f$psm,cap=f$pyp$slice_summary,
        initial_z=f$data_info$initial_partition),path("fit.rds"))
}
h <- readRDS(path("fit.rds"))
stopifnot(identical(hash_X,h$info$data_sha256))
truth <- as.integer(dat$z_true); truth_groups <- sort(unique(truth)); p <- ncol(X)
truth_mask <- as.matrix(dat$gamma_true)!=0
T <- length(truth_groups); g <- h$reported; G <- length(g)
stopifnot(identical(truth_groups,seq_len(T)),all(dim(truth_mask)==c(p,T)),length(dat$Sigma)==T,
    isTRUE(all.equal(as.matrix(h$selected),h$pip>=.5)),all(sort(unique(h$z))==g))
counts <- table(factor(truth,levels=truth_groups),factor(h$z,levels=g))
square <- matrix(0,max(T,G),max(T,G));square[truth_groups,seq_len(G)] <- counts
assign <- as.integer(clue::solve_LSAP(square,maximum=TRUE))[truth_groups]
map_truth <- rep(NA_integer_,G)
for(t in truth_groups){
    if(assign[t]<=G && counts[t,assign[t]]>0)map_truth[assign[t]]<-t
}
missing_true <- setdiff(truth_groups,na.omit(map_truth))
NArow <- function(n)rep(NA,n)
fraction <- function(k,n) if(n==0) NA_real_ else k/n
withid <- function(x)cbind(id[rep(1,nrow(x)),,drop=FALSE],x)
rows <- comps <- list()
for(j in seq_len(G)){
    t <- map_truth[j]; hit <- !is.na(t)
    actual <- if(hit)truth_mask[,t] else NArow(p)
    select <- h$pip[,j]>=.5
    tp<-sum(select & actual); fp<-sum(select & !actual); fn<-sum(!select & actual);tn<-sum(!select & !actual)
    if(!hit)tp<-fp<-fn<-tn<-NA_integer_
    active_count <- rowSums(truth_mask)
    typ <- if(hit) ifelse(actual,ifelse(active_count==T,"shared_all",ifelse(active_count==1,"private","shared_subset")),
       ifelse(active_count>0,"active_other_group","global_null")) else rep("unmatched",p)
    rows[[j]] <- data.frame(component=g[j],matched_truth=t,row=seq_len(p),feature=if(is.null(colnames(X)))paste0("V",seq_len(p))else colnames(X),
        row_type=typ,true_active=actual,pip=as.numeric(h$pip[,j]),selected=select)
    A <- h$Sigma[[j]]; ref <- if(hit) dat$Sigma[[t]] else matrix(NA,p,p)
    err <- A-ref; off <- row(A)!=col(A)
    comp <- data.frame(component=g[j],matched_truth=t,match_state=if(hit)"matched" else "extra_inferred",
        n=sum(counts[,j]),matched_overlap=if(hit)counts[t,j] else NA_integer_,
        purity=max(counts[,j])/sum(counts[,j]),truth_counts=paste(counts[,j],collapse="/"),
        q=as.integer(h$q[j]),true_q=if(hit)rep_len(dat$q_true,T)[t] else NA_integer_,
        TP=tp,FP=fp,FN=fn,TN=tn,TPR=if(hit)fraction(tp,tp+fn) else NA,
        FPR=if(hit)fraction(fp,fp+tn) else NA,F1=if(hit)fraction(2*tp,2*tp+fp+fn) else NA,
        chosen=sum(select),true_active=if(hit)sum(actual) else NA,
        cov_rel_frob=sqrt(sum(err^2)/sum(ref^2)),cov_rms=sqrt(mean(err^2)),
        offdiag_cov_rms=sqrt(mean(err[off]^2)))
    comps[[j]]<-comp
}
cc<-do.call(rbind,comps); rr<-do.call(rbind,rows)
if(length(missing_true)){
    for(t in missing_true){
        row<-cc[1,,drop=FALSE];row[1,]<-NA
        row$matched_truth<-t; row$match_state<-"missing_truth"; row$true_active<-sum(truth_mask[,t])
        row$true_q<-rep_len(dat$q_true,T)[t];cc<-rbind(cc,row)
        absent<-rr[seq_len(p),,drop=FALSE];absent$component<-NA_integer_;absent$matched_truth<-t
        absent$row_type<-"missing_truth";absent$true_active<-truth_mask[,t];absent$pip<-NA_real_;absent$selected<-NA
        rr<-rbind(rr,absent)
    }
}
paired<-cc$match_state=="matched"
tp<-sum(cc$TP[paired]);fp<-sum(cc$FP[paired]);fn<-sum(cc$FN[paired]);tn<-sum(cc$TN[paired])
extra_fp<-sum(cc$chosen[cc$match_state=="extra_inferred"])
missing_fn<-sum(cc$true_active[cc$match_state=="missing_truth"])
trace<-h$G_trace; g_mode<-as.integer(names(which.max(table(trace))));stopifnot(g_mode==G)
tab<-table(trace)
overall<-data.frame(N=nrow(X),p=p,G=G,G_mode_prob=mean(trace==G),size=paste(colSums(counts),collapse="/"),
    max_cluster_prop=max(colSums(counts))/length(truth),ARI=mclust::adjustedRandIndex(truth,h$z),
    G_freq=paste(paste(names(tab),as.integer(tab),sep="="),collapse="/"),median_draw_ARI=median(apply(h$Z,1,mclust::adjustedRandIndex,y=truth)),
    n_matched=sum(paired),missing_truth=paste(missing_true,collapse="/"),
    extra_fit=paste(g[is.na(map_truth)],collapse="/"),paired_TPR=fraction(tp,tp+fn),paired_FPR=fraction(fp,fp+tn),
    paired_F1=fraction(2*tp,2*tp+fp+fn),F1_with_unmatched=fraction(2*tp,2*tp+fp+extra_fp+fn+missing_fn),
    shared_TPR=fraction(sum(rr$selected[rr$row_type=="shared_all"]),sum(rr$row_type=="shared_all")),
    private_TPR=fraction(sum(rr$selected[rr$row_type=="private"]),sum(rr$row_type=="private")),
    other_active_FPR=fraction(sum(rr$selected[rr$row_type=="active_other_group"]),sum(rr$row_type=="active_other_group")),
    matched_exact_support=sum((cc$FP[paired]+cc$FN[paired])==0),
    mean_matched_cov_rel=mean(cc$cov_rel_frob[paired]),cap_hit=h$cap$cap_hit_probability,
    runtime_sec=h$info$elapsed,sha256_X=hash_X,warnings=paste(h$info$warnings,collapse=" | "))
write.csv(withid(cc),path("components.csv"),row.names=FALSE)
write.csv(withid(rr),path("rows.csv"),row.names=FALSE)
write.csv(withid(overall),path("summary.csv"),row.names=FALSE)
write.csv(withid(data.frame(index=seq_along(truth),truth=truth,fit=h$z)),path("partition.csv"),row.names=FALSE)
print(overall,digits=4,row.names=FALSE)


