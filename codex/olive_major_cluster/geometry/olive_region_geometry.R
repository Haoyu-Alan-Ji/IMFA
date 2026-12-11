# Rscript olive_region_geometry.R <codex/olive_paper_benchmark> <output directory>
# Statistics and label-based validation only. No mixture fitting.
argv<-commandArgs(TRUE)
stopifnot(length(argv)==2L)
repo<-argv[1]; out<-argv[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
script_path<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
source(file.path(dirname(normalizePath(script_path)),"lda_region.R"),encoding="UTF-8")
read_input<-function(stem) read.csv(file.path(repo,stem),stringsAsFactors=FALSE,check.names=FALSE)
save_csv<-function(x,stem) write.csv(x,file.path(out,paste0(stem,".csv")),row.names=FALSE,na="")
input<-readRDS(file.path(repo,"rs","olive_start.rds"))
fit<-readRDS(file.path(repo,"rs_k6","rs_paper_compact.rds"))$fit
z<-as.integer(fit$z_hat)
X<-input$X; acids<-colnames(X)
reg<-as.character(input$region);regs<-levels(factor(input$region))
stopifnot(length(reg)==nrow(X),length(z)==nrow(X),length(regs)==9L,ncol(X)==8)
ix_all<-seq_along(z); sz<-table(z)
maj<-as.integer(names(sz)[sz>5L])
keep<-which(z %in% maj)
stopifnot(length(maj)==7L, length(keep)==569L, identical(sort(as.integer(sz[sz<=5L])),1:2))
ct<-table(factor(reg[keep],levels=regs),factor(z[keep],levels=maj))
stopifnot(all(apply(ct,1,function(v)sum(v==max(v)))==1L))
winner<-maj[max.col(unclass(ct),ties.method="first")]
pop<-tabulate(match(winner,maj),nbins=length(maj))
stopifnot(sum(pop==max(pop))==1)
pg<-maj[which.max(pop)]
ixp<-which(z==pg)
parents<-which(maj==pg)
members<-which(winner==pg)
ordering<-members[order(ct[members,parents],decreasing=TRUE)]
stopifnot(length(ordering)==3L)
roles<-rep("other",length(regs)); roles[ordering]<-c("owner","swallowed A","swallowed B")
target<-regs[ordering]
arch<-read_input("evidence/author_map.csv"); refit<-read_input("historical/refit_partition.csv")
stopifnot(identical(as.character(arch$region),reg),all(arch$archive_MAP==refit$aligned_to_author))
ctd<-data.frame(region=regs,full_n=as.integer(table(factor(reg,levels=regs))),
   major_n=rowSums(ct),excluded_micro=as.integer(table(factor(reg,levels=regs)))-rowSums(ct),as.data.frame.matrix(ct),check.names=FALSE)
save_csv(ctd,"region_by_seven_majors")
summ<-data.frame(region=regs,assigned_major=winner,
  modal_major_count=apply(ct,1,max),modal_share_of_present=apply(ct,1,max)/rowSums(ct),
  n_in_parent=as.integer(ct[,parents]),share_of_parent=as.numeric(ct[,parents])/length(ixp),
  within_region_share_parent=as.numeric(ct[,parents])/ctd$full_n,role=roles,
  parent=pg,number_of_region_majorities=pop[parents])
save_csv(summ,"parent_detection")
save_csv(data.frame(region=regs,as.data.frame.matrix(table(factor(reg,levels=regs),arch$archive_MAP)),check.names=FALSE),"native_region_contingency")
hp<-read_input("evidence/author_psi_scale.csv")
hp<-hp[match(acids,hp$acid),];stopifnot(all(hp$acid==acids))
original_unrounded<-sweep(sweep(X,2,hp$sample_sd,"*"),2,hp$mean,"+")
stopifnot(max(abs(original_unrounded-round(original_unrounded)))<1e-8)
raw<-round(original_unrounded); colnames(raw)<-acids
stopifnot(max(abs(scale(raw)-X))<1e-10)
eig_info<-function(S) {
  ev<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
  r<-sum(ev>max(ev)*1e-9)
  c(rank=r,kappa=if(r==length(ev))max(ev)/min(ev)else Inf,min_ev=min(ev),max_ev=max(ev))
}
distance <- function(S1,S2,md,n1,n2,lambda){
  p<-length(md); S<-(S1*(n1-1)+S2*(n2-1))/(n1+n2-2)
  modify<-function(A) A+diag(lambda,nrow(A))
  mh<-if(lambda>0 || eig_info(S)["rank"]==p)sqrt(drop(crossprod(md,solve(modify(S),md))))else NA_real_
  ok<-lambda>0 || (eig_info(S1)["rank"]==p && eig_info(S2)["rank"]==p)
  sk<-NA_real_
  if(ok){
    A<-modify(S1);B<-modify(S2)
    sk<-(sum(diag(solve(A,B)))+sum(diag(solve(B,A)))-2*p+drop(crossprod(md,solve(A,md)+solve(B,md))))/2
  }
  c(mahal=unname(mh),skl=unname(sk))
}
stats_rows<-cov_rows<-pair_rows<-reg_rows<-acid_rows<-cv_rows<-pred_rows<-cvrep_rows<-list()
scopes<-list(major569=keep,full572=ix_all,parent123=ixp)
for(scope in names(scopes)) {
   ids<-scopes[[scope]];rs<-regs[regs %in% reg[ids]]
   R<-reg[ids]; xx<-X[ids,,drop=FALSE]; xr<-raw[ids,,drop=FALSE]
   pp<-combn(rs,2)
   for(a in rs){
     sub<-R==a;u<-xx[sub,,drop=FALSE];v<-xr[sub,,drop=FALSE]; S<-cov(u);Sr<-cov(v); h<-eig_info(S)
     stats_rows[[length(stats_rows)+1L]]<-data.frame(scope=scope,region=a,n=sum(sub),acid=acids,raw_mean=colMeans(v),
        raw_var=diag(Sr),mean_standardized=colMeans(u),var_standardized=diag(S),rank_cov_z=unname(h["rank"]),condition_cov_z=unname(h["kappa"]))
     ij<-which(upper.tri(S,diag=TRUE),arr.ind=TRUE)
     cov_rows[[length(cov_rows)+1L]]<-data.frame(scope=scope,region=a,n=sum(sub),acid1=acids[ij[,1]],acid2=acids[ij[,2]],cov_raw=Sr[ij],cov_std=S[ij])
   }
   for(j in seq_len(ncol(pp))){
     a<-pp[1,j];b<-pp[2,j];u<-xx[R==a,,drop=FALSE];v<-xx[R==b,,drop=FALSE]
     ur<-xr[R==a,,drop=FALSE];vr<-xr[R==b,,drop=FALSE]
     n1<-nrow(u);n2<-nrow(v);S1<-cov(u);S2<-cov(v);Sr1<-cov(ur);Sr2<-cov(vr)
     md<-colMeans(u)-colMeans(v);mraw<-colMeans(ur)-colMeans(vr)
     Sp<-((n1-1)*S1+(n2-1)*S2)/(n1+n2-2); base<-data.frame(scope=scope,a=a,b=b)
     lam<-c(0,1e-4,1e-3,1e-2)
     dist<-vapply(lam,function(L) distance(S1,S2,md,n1,n2,L),numeric(2))
     pair_rows[[length(pair_rows)+1L]]<-data.frame(base,n_a=n1,n_b=n2,
        mean_raw_norm=sqrt(sum(mraw^2)),mean_std_norm=sqrt(sum(md^2)),cov_raw_F=norm(Sr1-Sr2,"F"),cov_std_F=norm(S1-S2,"F"),
        rel_cov_F=2*norm(S1-S2,"F")/(norm(S1,"F")+norm(S2,"F")),
        rank_cov_a=unname(eig_info(S1)["rank"]),rank_cov_b=unname(eig_info(S2)["rank"]),
        rank_pooled=unname(eig_info(Sp)["rank"]),pooled_kappa=unname(eig_info(Sp)["kappa"]),
        Mahal_empirical=dist[1,1],SKL_empirical=dist[2,1],Mahal_ridge=dist[1,2],SKL_ridge=dist[2,2])
     reg_rows[[length(reg_rows)+1L]]<-data.frame(base,lambda=lam,Mahalanobis=as.numeric(dist[1,]),SKL=as.numeric(dist[2,]))
     acid_rows[[length(acid_rows)+1L]]<-data.frame(base,acid=acids,delta_std=md,delta_raw=mraw,
           marginal_var_ratio_a_over_b=ifelse(diag(S2)>0,diag(S1)/diag(S2),NA_real_))
     ans<-classify_pair(xr,R,a,b,seed=20261209L+as.integer(match(a,regs)*20+match(b,regs)))
     cv_rows[[length(cv_rows)+1L]]<-data.frame(base,ans$stats)
     pr<-ans$prediction; pr$row_olive<-ids[pr$relative_index];pr$relative_index<-NULL
     pred_rows[[length(pred_rows)+1L]]<-data.frame(base,pr)
     cvrep_rows[[length(cvrep_rows)+1L]]<-data.frame(base,ans$repeats)
   }
}
geom<-do.call(rbind,pair_rows);regu<-do.call(rbind,reg_rows);cv<-do.call(rbind,cv_rows)
for(i in names(scopes)){
  w<-geom$scope==i; v<-cv$scope==i
  for(nm in c("mean_std_norm","cov_std_F","rel_cov_F","Mahal_ridge","SKL_ridge")){
    rn<-paste0("rank_",nm)
    if(is.null(geom[[rn]]))geom[[rn]]<-NA_real_
    geom[w,rn]<-rank(geom[w,nm],ties.method="min")
  }
  cv[v,"rank_BA_ascending"]<-rank(cv[v,"balanced_LOO"],ties.method="min")
  for(lam in unique(regu$lambda)){
     w<-regu$scope==i & regu$lambda==lam
     for(nm in c("SKL","Mahalanobis")){
       rn<-paste0("rank_",nm)
       if(is.null(regu[[rn]]))regu[[rn]]<-NA_real_
       regu[w,rn]<-rank(regu[w,nm],ties.method="min",na.last="keep")
     }
  }
}
save_csv(do.call(rbind,stats_rows),"region_moments")
save_csv(do.call(rbind,cov_rows),"region_covariance")
save_csv(do.call(rbind,acid_rows),"region_pair_acid_contrasts")
save_csv(geom,"region_pair_distances")
save_csv(regu,"region_pair_regularization")
save_csv(cv,"region_pair_lda")
save_csv(do.call(rbind,pred_rows),"region_pair_lda_holdouts")
save_csv(do.call(rbind,cvrep_rows),"region_pair_lda_5fold_repeats")
main<-merge(geom,cv,by=c("scope","a","b","n_a","n_b"),sort=FALSE)
target_rows<-main[(main$a %in% target & main$b %in% target),]
save_csv(target_rows,"three_dyads")
for(col in c("Mahal_ridge","SKL_ridge","mean_std_norm","cov_std_F","balanced_LOO")){
 mat<-matrix(NA_real_,length(regs),length(regs),dimnames=list(regs,regs)); tab<-main[main$scope=="major569",]
 at<-cbind(match(tab$a,regs),match(tab$b,regs))
 mat[at]<-mat[at[,2:1]]<-tab[[col]];diag(mat)<-if(col=="balanced_LOO")NA_real_ else 0
 save_csv(data.frame(region=regs,as.data.frame(mat),check.names=FALSE),paste0("major_matrix_",col))
}
cat("Parent",pg,"size",length(ixp)," | owner / swallowed A / swallowed B:",paste(target,collapse=" / "),"\n")
print(target_rows[,c("scope","a","b","n_a","n_b","Mahal_ridge","rank_Mahal_ridge","SKL_ridge","rank_SKL_ridge","balanced_LOO","rank_BA_ascending","fivefold_BA_mean")],row.names=FALSE)

