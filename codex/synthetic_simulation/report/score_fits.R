# Rscript score_fits.R <study dir> [partial]
# Match using training membership only. Support rankings use average precision at tied scores.
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
out <- file.path(root,"tables"); dir.create(out,showWarnings=FALSE)
files <- unlist(lapply(c("native","rs"),function(m) list.files(file.path(root,m,"fits"),pattern="[.]rds$",full.names=TRUE)))
stopifnot(length(files)>0)
rows <- new.env()
add <- function(key,context,df) {
  if (!exists(key,rows,inherits=FALSE)) rows[[key]] <- list()
  rows[[key]][[length(rows[[key]])+1L]] <- cbind(context[rep(1,nrow(df)),,drop=FALSE],df)
}
ratio <- function(a,b) ifelse(b>0,a/b,NA_real_)
fro <- function(x) sqrt(sum(x*x))
pair <- function(x) sum(x*(x-1)/2)
ari <- function(a,b) {
  t <- table(a,b); n <- sum(t); A <- pair(rowSums(t)); B <- pair(colSums(t)); C <- pair(t)
  expect <- A*B/choose(n,2); den <- (A+B)/2-expect
  if(den==0) return(as.numeric(C==A && C==B))
  (C-expect)/den
}
match3 <- function(t) {
  # Three truth groups; a zero column means the group is unrepresented.
  n <- ncol(t); extended <- cbind(t,matrix(0,3,3))
  opts <- lapply(1:3,function(i)c(which(t[i,]>0),n+i))
  best <- -1; sel <- rep(NA_integer_,3)
  for(j in opts[[1]]) for(k in setdiff(opts[[2]],j)) {
    last <- setdiff(opts[[3]],c(j,k)); h <- last[which.max(extended[3,last])]
    w <- extended[1,j]+extended[2,k]+extended[3,h]
    if(w>best){best<-w;sel<-c(j,k,h)}
  }
  sel[sel>n]<-NA_integer_;sel
}
f1 <- function(y,v) {
  tp<-sum(y & v); fp<-sum(!y & v); fn<-sum(y & !v)
  ratio(2*tp,2*tp+fp+fn)
}
rank_stats <- function(y,s) {
  y<-as.logical(y);s<-as.numeric(s); pos<-sum(y); neg<-sum(!y)
  if(!pos || !neg) return(c(AUROC=NA,AUPRC=NA))
  auc<-(sum(rank(s,ties.method="average")[y])-pos*(pos+1)/2)/(pos*neg)
  ix<-order(s,decreasing=TRUE); tail<-cumsum(rle(s[ix])$lengths)
  tp<-cumsum(y[ix])[tail]
  c(AUROC=auc,AUPRC=sum(diff(c(0,tp))*tp/tail)/pos)
}
data_cache <- new.env()
records <- list()
for(file in files) {
  f<-readRDS(file); id<-as.character(f$condition)
  if(!exists(id,data_cache,inherits=FALSE)) data_cache[[id]]<-readRDS(file.path(root,"data",paste0(id,".rds")))
  d<-data_cache[[id]]; p<-ncol(d$X); truth<-as.integer(d$z[d$train]); test<-as.integer(d$z[d$test])
  z<-as.integer(f$zhat); labels<-as.integer(f$g_labels); G<-length(labels); slots<-match(z,labels)
  truthS<-as.matrix(d$support)!=0
  stopifnot(length(z)==120L,length(f$test_logpred)==30L,length(f$test_z)==30L,all(is.finite(f$test_logpred)),
            !anyNA(slots),length(unique(z))<=G,ncol(truthS)==3L,nrow(truthS)==p)
  t<-table(factor(truth,levels=1:3),factor(z,levels=labels)); counts<-colSums(t)
  matched<-match3(t); seen<-which(!is.na(matched))
  true_n<-as.numeric(rowSums(t)); wt<-true_n/sum(true_n)
  union<-rowSums(truthS)>0; common<-rowSums(truthS)==3; private<-rowSums(truthS)==1
  isrs<-tolower(as.character(f$model))=="rs"
  context<-data.frame(condition=id,model=if(isrs)"RS" else "Native",variant=as.character(f$variant),seed=as.integer(f$seed))
  if (isrs) {
    P<-as.matrix(f$pip);stopifnot(identical(dim(P),c(p,as.integer(G))),all(P>=0 & P<=1))
  }
  M<-matrix(0,p,3)
  if(isrs)for(g in seen) M[,g]<-P[,matched[g]]
  sel<-M>=.5
  S<-which(union); U<-which(!union); bygroup<-list()
  diaglist<-if(is.matrix(f$common_diag))lapply(seq_len(ncol(f$common_diag)),function(i) f$common_diag[,i]) else f$common_diag
  stopifnot(length(diaglist)==G,all(vapply(diaglist,length,integer(1))==p),length(f$Sigma)==G)
  for(g in 1:3){
    j<-matched[g]; tar<-d$Sigma[[g]]; L<-d$L[[g]]; Qt<-ncol(L)
    ng<-true_n[g]; ok<-!is.na(j); b<-rep(NA_real_,13)
    names(b)<-c("full_cov_error","signal_cov_error","null_cov_error","cross_relative","cross_scaled","cross_RMS","common_gram_error","energy_total","energy_private","energy_inactive_frac","energy_true_total","rank95","participation_rank")
    b["energy_true_total"]<-sum(L^2)
    if(ok){
      pred<-f$Sigma[[j]]; E<-pred-tar; trL<-tcrossprod(L)
      v<-as.numeric(diaglist[[j]]); stopifnot(all(is.finite(v)),min(v)>-1e-5)
      gram<-pred;diag(gram)<-v
      ev<-pmax(eigen(gram,symmetric=TRUE,only.values=TRUE)$values,0)
      if(sum(ev)>1e-12){b["rank95"]<-which(cumsum(ev)>=.95*sum(ev))[1]; b["participation_rank"]<-sum(ev)^2/sum(ev^2)}
      b["full_cov_error"]<-fro(E)/fro(tar)
      b["signal_cov_error"]<-fro(E[S,S,drop=FALSE])/fro(tar[S,S,drop=FALSE])
      if(length(U)){
        e<-E[S,U,drop=FALSE]
        b["null_cov_error"]<-fro(E[U,U,drop=FALSE])/fro(tar[U,U,drop=FALSE])
        b["cross_relative"]<-ratio(fro(e),fro(tar[S,U,drop=FALSE]))
        b["cross_scaled"]<-fro(e)/sqrt(fro(tar[S,S,drop=FALSE])*fro(tar[U,U,drop=FALSE]))
        b["cross_RMS"]<-sqrt(mean(e^2))
      }
      b["common_gram_error"]<-fro(gram-trL)/fro(trL)
      b["energy_total"]<-sum(v); b["energy_private"]<-sum(v[private & truthS[,g]])
      b["energy_inactive_frac"]<-ratio(sum(v[!truthS[,g]]),sum(v))
    }
    bygroup[[g]]<-cbind(data.frame(truth_g=g,weight=wt[g],train_n=ng,matched=ok,estimated_label=if(ok)labels[j] else NA,
        matched_n=if(ok)counts[j] else 0,overlap=if(ok)t[g,j] else 0,truth_q=Qt,qhat=if(ok)as.numeric(f$qhat[j]) else NA,
        F1=if(isrs)f1(truthS[,g],sel[,g]) else NA,group_binary_ARI=if(ok)ari(truth==g,slots==j) else 0),
        as.data.frame(as.list(b)))
  }
  groups<-do.call(rbind,bygroup);add("matched_components",context,groups)
  weighted<-function(key) {x<-groups[[key]]; good<-is.finite(x); if(any(good))weighted.mean(x[good],wt[good])else NA_real_}
  coverage<-sum(wt[seen]); small<-which.min(true_n)
  noiseE<-sum(counts*vapply(diaglist,function(x)sum(x[!union]),numeric(1)))
  totalE<-sum(counts*vapply(diaglist,sum,numeric(1)))
  score<-data.frame(p=p,noise=length(U),Ntrain=length(truth),Ntest=length(test),
    train_ARI=ari(truth,z),test_ARI=ari(test,f$test_z),init_ARI=ari(truth,f$zinit),
    init_final_ARI=ari(f$zinit,z),test_logpred_total=sum(f$test_logpred),test_logpred_mean=mean(f$test_logpred),
    G_mode=as.integer(names(which.max(table(f$traces$G)))),G_reported=sum(counts>0),
    sizes=paste(as.integer(counts),collapse="/"),q=paste(ifelse(is.na(groups$qhat),"NA",groups$qhat),collapse="/"),
    rank95=paste(ifelse(is.na(groups$rank95),"NA",groups$rank95),collapse="/"),participation_rank=weighted("participation_rank"),modal_G_mass=mean(f$traces$G==as.integer(names(which.max(table(f$traces$G))))),test_groups=length(unique(f$test_z)),coverage=coverage,full_cov_error=weighted("full_cov_error"),signal_cov_error=weighted("signal_cov_error"),
    null_cov_error=weighted("null_cov_error"),cross_relative=weighted("cross_relative"),cross_scaled=weighted("cross_scaled"),
    cross_RMS=weighted("cross_RMS"),common_gram_error=weighted("common_gram_error"),
    nuisance_energy=if(length(U))ratio(noiseE,totalE) else 0,total_energy=totalE/sum(counts),
    private_energy=weighted("energy_private"),inactive_energy_fraction=weighted("energy_inactive_frac"),
    signal_fraction=sum(wt*vapply(d$L,function(l)sum(l^2),numeric(1)))/sum(wt*vapply(d$Sigma,function(s)sum(diag(s)),numeric(1))),
    small_binary_ARI=if(length(unique(true_n))>1)groups$group_binary_ARI[small] else NA_real_,
    small_F1=if(isrs && length(unique(true_n))>1) groups$F1[small] else NA_real_)
  selection<-c(F1=NA,matched_grid_F1=NA,macro_penalized_F1=NA,TPR=NA,FPR=NA,Brier=NA,relative_Brier=NA,AUROC=NA,AUPRC=NA,
                common_F1=NA,private_F1=NA,null_FPR=NA,posterior_fraction=NA,prevalence=mean(truthS))
  if(isrs){
    extras<-setdiff(which(counts>0),matched[seen]); tp<-sum(truthS & sel); fp<-sum(!truthS & sel); fn<-sum(truthS & !sel)
    extraFP<-if(length(extras))sum(P[,extras,drop=FALSE]>=.5) else 0
    selection["F1"]<-ratio(2*tp,2*tp+fp+fn+extraFP)
    selection["matched_grid_F1"]<-f1(truthS,sel)
    selection["macro_penalized_F1"]<-sum(groups$F1)/(3+length(extras))
    selection["TPR"]<-ratio(tp,sum(truthS));selection["FPR"]<-ratio(fp,sum(!truthS))
    selection["Brier"]<-mean((M-truthS)^2);pi0<-mean(truthS)
    selection["relative_Brier"]<-ratio(selection["Brier"],pi0*(1-pi0))
    selection[c("AUROC","AUPRC")]<-rank_stats(truthS,M)
    if(any(common))selection["common_F1"]<-f1(common,rowSums(sel)==3)
    if(any(private))selection["private_F1"]<-f1(truthS & private,sel & (rowSums(sel)==1))
    if(length(U))selection["null_FPR"]<-mean(sel[U,,drop=FALSE])
    selection["posterior_fraction"]<-weighted.mean(colMeans(P),counts)
    add("pip_cells",context,data.frame(truth_group=rep(1:3,each=p),variable=rep(seq_len(p),3),truth=as.integer(truthS),PIP=as.numeric(M),
      matched=rep(!is.na(matched),each=p)))
  }
  score<-cbind(score,as.data.frame(as.list(selection)))
  add("fit_summary",context,score)
  add("train_contingency",context,data.frame(truth=rep(1:3,G),estimated=rep(labels,each=3),n=as.numeric(t)))
  add("heldout_scores",context,data.frame(row=d$test,truth=test,predicted=f$test_z,logpred=f$test_logpred))
  records[[length(records)+1L]]<-list(ctx=context,z=z,psm=f$psm,M=if(isrs)sel else NULL,score=score)
}
compare<-list()
for(rec in records){
 cx<-rec$ctx
 if(cx$variant=="main") next
 main<-Filter(function(x)identical(as.character(x$ctx$condition),as.character(cx$condition)) &&
     identical(as.character(x$ctx$model),as.character(cx$model)) && x$ctx$variant=="main",records)
 if(length(main)!=1)next
 ref<-main[[1]]; idx<-upper.tri(rec$psm)
 jac<-if(is.null(rec$M)) NA_real_ else ratio(sum(ref$M & rec$M),sum(ref$M | rec$M))
 add("vs_main",cx,data.frame(final_partition_ARI=ari(ref$z,rec$z),PSM_RMS=sqrt(mean((rec$psm[idx]-ref$psm[idx])^2)),
    support_Jaccard=jac,delta_train_ARI=rec$score$train_ARI-ref$score$train_ARI,
    delta_test_logscore=rec$score$test_logpred_mean-ref$score$test_logpred_mean))
}
for(name in ls(rows)) write.csv(do.call(rbind,rows[[name]]),file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
cat("Scored",length(records),"model fits\n")

