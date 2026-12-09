# Rscript pip_sensitivity.R <olive_paper_benchmark directory> <output directory>
# Reads only the fitted RS objects. No geography or data are loaded.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
write_out <- function(x,stem) write.csv(x,file.path(out,paste0(stem,".csv")),row.names=FALSE,na="")
cutoffs <- c(.5,.6,.7,.8,.9)
Kvalues <- c(6L,3L)
all_rows <- all_acid <- all_cluster <- all_pairs <- all_parent <- list()
list_names <- function(a) paste(a,collapse=" | ")
mean_eligible <- function(x) if(length(x) && any(is.finite(x))) mean(x,na.rm=TRUE) else NA_real_
predictive <- function(f,u,v){
  A <- f$Sigma[[u]]; D <- f$Sigma[[v]]
  P <- (A+D)/2
  delta <- f$mu_mean[,u]-f$mu_mean[,v]
  ld <- function(x) as.numeric(determinant(x,logarithm=TRUE)$modulus)
  bm <- drop(crossprod(delta,solve(P,delta)))/8
  bc <- (ld(P)-(ld(A)+ld(D))/2)/2
  c(B_mean=bm,B_cov=bc,B_total=bm+bc,rel_cov_F=norm(D-A,"F")/((norm(A,"F")+norm(D,"F"))/2))
}

for (K in Kvalues) {
  stem <- if (K==6L) "rs_k6" else "rs"
  f <- readRDS(file.path(args[1],stem,"rs_paper_compact.rds"))$fit
  z <- as.integer(f$z_hat); ids <- as.integer(f$reported_clusters)
  n <- setNames(vapply(ids,function(g) sum(z==g),integer(1)),ids)
  Z <- f$z_store; B <- nrow(Z)
  m <- which(f$G_store==f$data_info$posterior_mode_G)
  first <- seq_len(B%/%2); last <- setdiff(seq_len(B),first)
  e <- intersect(first,m); l <- intersect(last,m)
  acids <- rownames(f$row_pip); p <- length(acids)
  gate <- function(g,idx) rowMeans(matrix(f$row_store[,g,idx,drop=FALSE],nrow=p))
  measures <- list();pips <- list()
  for (j in seq_along(ids)) {
    g<-ids[j]; members<-which(z==g); counts<-f$size_store[,g]
    assigned <- rowSums(Z[,members,drop=FALSE]==g)
    jac <- assigned/(counts+n[j]-assigned)
    probs <- cbind(total=gate(g,m),half1=gate(g,e),half2=gate(g,l))
    stopifnot(max(abs(probs[,1]-f$row_pip[,j])) < 1e-9, all(counts[m]>0))
    pips[[j]]<-probs
    ps <- f$psm[members,members,drop=FALSE]
    st <- data.frame(K=K,cluster=g,n_reference=as.integer(n[j]),q_eff=as.integer(f$q_hat[j]),
      G_mode=f$data_info$posterior_mode_G,modal_draws=length(m),modal_half1=length(e),modal_half2=length(l),
      occupied_all=mean(counts>0),occupied_all_half1=mean(counts[first]>0),occupied_all_half2=mean(counts[last]>0),
      mean_size_all=mean(counts),modal_size_q025=unname(quantile(counts[m],.025)),modal_size_q975=unname(quantile(counts[m],.975)),
      Jaccard_all=mean(jac),Jaccard_all_half1=mean(jac[first]),Jaccard_all_half2=mean(jac[last]),
      Jaccard_modal=mean(jac[m]),Jaccard_modal_half1=mean(jac[e]),Jaccard_modal_half2=mean(jac[l]),
      within_ref_PSM_modal=mean_eligible(ps[upper.tri(ps)]),
      probability_q0_modal=mean(f$q_store[m,g]==0),probability_q_le1_modal=mean(f$q_store[m,g]<=1))
    measures[[j]]<-st
    all_cluster[[length(all_cluster)+1L]]<-st
    all_acid[[length(all_acid)+1L]]<-data.frame(K=K,cluster=g,acid=acids,PIP=probs[,1],half1=probs[,2],half2=probs[,3])
    for (t in cutoffs) {
      sel <- probs[,1]>=t; e1<-probs[,2]>=t; e2<-probs[,3]>=t
      joint<-e1&e2; either<-e1|e2; eq<-all(e1==e2)
      all_rows[[length(all_rows)+1L]]<-data.frame(st,threshold=t,selected_count=sum(sel),
        selected_fatty_acids=list_names(acids[sel]),n_half1=sum(e1),n_half2=sum(e2),
        support_half1=list_names(acids[e1]),support_half2=list_names(acids[e2]),
        n_shared_in_both_halves=sum(joint),acids_in_both_halves=list_names(acids[joint]),
        n_changed=sum(xor(e1,e2)),acids_changed=list_names(acids[xor(e1,e2)]),
        max_abs_half_PIP_diff=max(abs(probs[,2]-probs[,3])),mean_abs_half_PIP_diff=mean(abs(probs[,2]-probs[,3])),
        raw_row_agreement=mean(e1==e2),exact_half_agreement=eq,
        agree_empty=eq&&!any(either),agree_nonempty=eq&&any(joint),
        Jaccard_nonempty_union=if(any(either)) sum(joint)/sum(either) else NA_real_,
        Jaccard_counting_empty_pair_as_agreement=if(any(either)) sum(joint)/sum(either) else 1)
    }
  }
  # Compare all n<=5 components to every larger n>5 group. Tables also retain
  # posterior membership persistence; candidates/parents are not selected by labels.
  for (u in which(n<=5)) for(v in which(n>5)) {
    dist <- predictive(f,u,v)
    Bcov <- unname(dist["B_cov"]); Bmu <- unname(dist["B_mean"])

    between<-mean(f$psm[z==ids[u],z==ids[v],drop=FALSE])
    fixed<-data.frame(K=K,cluster=ids[u],parent=ids[v],n=as.integer(n[u]),parent_n=as.integer(n[v]),q_eff=f$q_hat[u],
        self_Jaccard_all=measures[[u]]$Jaccard_all,parent_Jaccard_all=measures[[v]]$Jaccard_all,
        between_ref_PSM_modal=between,mean_abs_PIP_distance=mean(abs(pips[[u]][,1]-pips[[v]][,1])),
        relative_covariance_F=unname(dist["rel_cov_F"]),
        B_cov=Bcov,B_mu=Bmu,B_total=Bcov+Bmu)
    all_parent[[length(all_parent)+1L]]<-fixed
    for(t in cutoffs){
      U<-pips[[u]][,1]>=t;V<-pips[[v]][,1]>=t
      all_pairs[[length(all_pairs)+1L]]<-data.frame(fixed,threshold=t,selected_micro=sum(U),selected_parent=sum(V),
          support_overlap=sum(U&V),support_symmetric_difference=sum(xor(U,V)),
          support_Jaccard=if(any(U|V))sum(U&V)/sum(U|V) else NA_real_)
    }
  }
}
rows<-do.call(rbind,all_rows); rownames(rows)<-NULL
write_out(rows,"PIP_cluster_by_threshold")
write_out(do.call(rbind,all_acid),"PIP_by_acid")
write_out(do.call(rbind,all_cluster),"persistence_by_cluster")
ps<-do.call(rbind,all_pairs)
write_out(ps,"small_to_larger_support_covariance")
write_out(do.call(rbind,all_parent),"small_to_larger_gaussian_distance")
summary<-do.call(rbind,lapply(split(rows,list(rows$K,rows$threshold),drop=TRUE),function(x){
  main<-x$n_reference>5
  data.frame(K=x$K[1],threshold=x$threshold[1],G_mode=x$G_mode[1],
       supported_nonempty=sum(x$selected_count>0),stable_exact_nonempty=sum(x$agree_nonempty),
       stable_exact_nonempty_n_gt5=sum(x$agree_nonempty&main),
       ids_exact_nonempty=list_names(x$cluster[x$agree_nonempty]),
       agree_empty=sum(x$agree_empty),ids_agree_empty=list_names(x$cluster[x$agree_empty]),
       support_nonempty_both_halves=sum(x$n_shared_in_both_halves>0),
       ids_support_present_both=list_names(x$cluster[x$n_shared_in_both_halves>0]),
       exact_agreement_any=sum(x$exact_half_agreement),mean_all8_row_agreement=mean(x$raw_row_agreement),
       total_selected_rows=sum(x$selected_count),total_supported_in_both=sum(x$n_shared_in_both_halves))
}))
summary<-summary[order(-summary$K,summary$threshold),]
write_out(summary,"PIP_threshold_totals")
print(summary[,c("K","threshold","supported_nonempty","stable_exact_nonempty","stable_exact_nonempty_n_gt5","agree_empty","support_nonempty_both_halves","total_selected_rows")],row.names=FALSE)

# General, label-blind distance of every representative group to other groups
# bigger than five. This does not choose parents for coarsening.
general <- list()
for(K in Kvalues){
  path<-file.path(args[1],if(K==6L)"rs_k6" else "rs","rs_paper_compact.rds")
  f<-readRDS(path)$fit
  ids<-f$reported_clusters
  counts<-as.integer(table(factor(f$z_hat,levels=ids)))
  for(i in seq_along(ids)) for(j in which(counts>5 & ids!=ids[i])){
    di <- predictive(f,i,j)
    general[[length(general)+1L]]<-data.frame(K=K,cluster=ids[i],n=counts[i],comparison=ids[j],comparison_n=counts[j],
      B_mean=unname(di["B_mean"]),B_cov=unname(di["B_cov"]),B_total=unname(di["B_total"]),rel_cov_F=unname(di["rel_cov_F"]))

  }
}
general<-do.call(rbind,general)
write_out(general,"all_component_gaussian_distances")
screen<-rows[rows$threshold==.5,c("K","cluster","n_reference","q_eff","selected_count","n_changed","Jaccard_all","within_ref_PSM_modal")]
screen$small_n1_to5<-screen$n_reference<=5L
screen$low_rank_q0_or1<-screen$q_eff<=1L
screen$type_A_at_default<-screen$small_n1_to5&screen$selected_count==0
screen$type_B_lowrank_and_switch_at_default<-screen$small_n1_to5&screen$low_rank_q0_or1&screen$n_changed>0
screen$type_C_supported_by_all_criteria<-ifelse(screen$small_n1_to5,FALSE,NA)
screen$first_threshold_zero_full<-NA_real_
screen$cov_nearest_component<-screen$total_nearest_component<-NA_integer_
screen$min_rel_cov_F<-screen$min_B_total<-NA_real_
screen$interpretation<-"outside the n=1..5 micro range"
for(i in seq_len(nrow(screen))){
    one<-screen[i,]
    v<-rows[rows$K==one$K&rows$cluster==one$cluster,]
    if(any(v$selected_count==0)) screen$first_threshold_zero_full[i]<-min(v$threshold[v$selected_count==0])
    q<-general[general$K==one$K&general$cluster==one$cluster,]
    ii<-which.min(q$B_total); jj<-which.min(q$rel_cov_F)
    screen$total_nearest_component[i]<-q$comparison[ii]
    screen$min_B_total[i]<-q$B_total[ii]
    screen$cov_nearest_component[i]<-q$comparison[jj]
    screen$min_rel_cov_F[i]<-q$rel_cov_F[jj]
    if(one$K==6 && one$cluster %in% c(8L,9L)) screen$interpretation[i]<-"A at all thresholds; low rank and no supported rows in either half; primary predictive review"
    if(one$K==3 && one$cluster==10L) screen$interpretation[i]<-"B at .5; A at .8/.9; 2 members co-cluster each draw; K3 context only"
    if(one$K==3 && one$cluster==11L) screen$interpretation[i]<-"q=2; high membership persistence; eicosenoic survives both halves at .8/.9; no type C; K3 context only"
    if(one$K==3 && one$cluster==12L) screen$interpretation[i]<-"n=9 with weak membership persistence; outside the micro range"
}
write_out(screen,"candidate_screen_all_components")


