# Rscript --vanilla evaluate_coarsenings.R BENCHMARK_DIR PARENT_CHOICES_CSV OUTPUT_DIRECTORY
# parent_choices.csv is chosen without geography. Columns: micro,parent,accepted.
# Q and support use the original aligned draws conditional on pre-merge G=9.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
bench <- normalizePath(args[1]); out <- normalizePath(args[3])
freeze <- read.csv(args[2],stringsAsFactors=FALSE)
freeze <- freeze[order(freeze$micro),,drop=FALSE]
stopifnot(identical(as.integer(freeze$micro),8:9),all(freeze$parent %in% 1:7))
# Keep every single-child alternative. The primary labels micro8 and micro9
# refer to the blind predictive choices. Other parents remain counterfactual.
alts <- data.frame(micro=rep(8:9,each=7L),parent=rep(1:7,2L))
is_choice <- vapply(seq_len(nrow(alts)),function(i) any(freeze$micro==alts$micro[i] & freeze$parent==alts$parent[i]),logical(1))
alternatives <- rbind(freeze[c("micro","parent")],alts[!is_choice,])
key <- list(raw=integer(0),micro8=1L,micro9=2L,both=1:2)
for(i in 3:nrow(alternatives)){
  key[[paste0("micro",alternatives$micro[i],"_to_",alternatives$parent[i])]]<-i
}
stopifnot(nrow(alternatives)==14L,length(key)==16L)

fit <- readRDS(file.path(bench,"rs_k6","rs_paper_compact.rds"))$fit
ref <- as.integer(fit$z_hat); ref_size <- tabulate(ref)
Z <- fit$z_store; D <- nrow(Z); N <- ncol(Z)
slots <- ncol(fit$size_store); old <- fit$data_info$posterior_mode_G
orig <- as.integer(fit$G_store); modal <- which(orig==old)
period <- list(full=seq_len(D),modal=modal,early=modal[modal<=D/2],late=modal[modal>D/2])
stopifnot(identical(ref_size,c(48L,64L,34L,52L,198L,123L,50L,2L,1L)),old==9L,N==572L,
          length(period$early)==934L,length(period$late)==2000L,
          all(fit$size_store[modal,1:9]>0),all(fit$size_store[modal,10:slots]==0))
# Geography becomes available only after statistical parent assignments are fixed.
author <- read.csv(file.path(bench,"evidence","author_map.csv"),stringsAsFactors=FALSE)
orig_table <- read.csv(file.path(bench,"rs_k6","rs_partition.csv"),stringsAsFactors=FALSE)
stopifnot(identical(author$id,seq_len(N)),identical(ref,as.integer(orig_table$RS_Dahl)),
          identical(orig_table$area,author$area),identical(orig_table$region,author$region))
geo <- list(Area=factor(author$area),Region=factor(author$region),Group4=factor(author$four_geographies))
if(!requireNamespace("clue",quietly=TRUE)) stop("Install package clue for rectangular assignment.")
thresholds <- c(.5,.6,.7,.8,.9)
acid <- rownames(fit$row_pip); P<-length(acid); K<-fit$settings$K
pair_count <- function(x) sum(x*(x-1))/2
ari_matrix <- function(tab) {
  a<-pair_count(rowSums(tab)); b<-pair_count(colSums(tab))
  expected<-a*b/choose(sum(tab),2)
  (pair_count(tab)-expected)/((a+b)/2-expected)
}
ari <- function(z,y){
  k<-max(z); l<-max(y)
  ari_matrix(matrix(tabulate(z+k*(y-1L),nbins=k*l),nrow=k))
}
rows <- list(); add <- function(name,x) rows[[name]] <<- c(rows[[name]],list(x))
emit <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
part <- data.frame(id=author$id,area=author$area,region=author$region,Group4=author$four_geographies,author_MAP=author$archive_MAP)
maps <- list()
for(s in names(key)) {
  rr<-key[[s]]; map<-seq_len(slots)
  if(length(rr)) map[alternatives$micro[rr]]<-alternatives$parent[rr]
  maps[[s]]<-map
  z<-map[ref]; ids<-sort(unique(z)); Ng<-length(ids); part[[s]]<-z
  zr<-matrix(map[Z],nrow=D,ncol=N)
  gpost<-orig
  if(length(rr)) {
    # With both micros sharing one parent, occupied reductions must be counted per union.
    for(h in unique(alternatives$parent[rr])) {
      source_ids<-which(map==h); counts<-fit$size_store[,source_ids,drop=FALSE]
      gpost<-gpost-rowSums(counts>0L)+as.integer(rowSums(counts)>0L)
    }
  }
  for(period_name in c("full","modal","early","late")){
    ix<-period[[period_name]]; ct<-table(gpost[ix])
    add("draw_G",data.frame(scenario=s,period=period_name,G=as.integer(names(ct)),draws=as.integer(ct),probability=as.numeric(prop.table(ct))))
  }
  for(t in names(geo)) {
    y<-geo[[t]]; tab<-table(factor(z,levels=ids),y)
    b<-max(dim(tab)); pad<-matrix(0,b,b); pad[seq_len(nrow(tab)),seq_len(ncol(tab))]<-tab
    assignment<-as.integer(clue::solve_LSAP(pad,maximum=TRUE))
    by_geo<-match(seq_len(ncol(tab)),assignment)
    is_real<-by_geo<=nrow(tab)
    best_pair<-integer(ncol(tab)); best_pair[is_real]<-tab[cbind(by_geo[is_real],which(is_real))]
    add("one_to_one_assignment",data.frame(scenario=s,reference=t,reference_class=colnames(tab),
        assigned_cluster=ifelse(is_real,ids[by_geo],NA_integer_),n_matched=best_pair,
        n_reference=as.integer(colSums(tab)),fraction_matched=as.numeric(best_pair/colSums(tab))))

    matched<-sum(pad[cbind(seq_len(b),assignment)])
    chosen<-max.col(tab,ties.method="first"); best<-tab[cbind(seq_len(Ng),chosen)]
    add("partition_scores",data.frame(scenario=s,reference=t,groups=Ng,ARI=ari_matrix(tab),
        weighted_purity=sum(best)/N,macro_purity=mean(best/rowSums(tab)),
        one_to_one_matched=matched,one_to_one_accuracy=matched/N,largest_cluster=max(rowSums(tab)),
        tiny_at_most_3=sum(rowSums(tab)<=3),tiny_observations=sum(rowSums(tab)[rowSums(tab)<=3])))
    grid<-as.data.frame(tab,stringsAsFactors=FALSE);names(grid)<-c("cluster","reference_class","n")
    grid$cluster<-as.integer(grid$cluster)
    add("geographic_contingency",data.frame(scenario=s,reference=t,grid,
        fraction_of_cluster=grid$n/as.numeric(rowSums(tab)[as.character(grid$cluster)]),
        fraction_of_reference=grid$n/as.numeric(colSums(tab)[grid$reference_class])))
    add("cluster_purity",data.frame(scenario=s,reference=t,cluster=ids,n=as.integer(rowSums(tab)),
        dominant=colnames(tab)[chosen],n_dominant=as.integer(best),purity=as.numeric(best/rowSums(tab))))
    dominant<-apply(tab,2,which.max)
    add("geographic_coverage",data.frame(scenario=s,reference=t,reference_class=colnames(tab),
        n=as.integer(colSums(tab)),largest_cluster=ids[dominant],n_in_largest=as.integer(apply(tab,2,max)),
        coverage=as.numeric(apply(tab,2,max)/colSums(tab)),number_of_nonempty_fragments=as.integer(colSums(tab>0))))
  }
  outcomes<-c(lapply(geo,as.integer),list(coarsened_Dahl=z))
  drawari<-vapply(outcomes,function(y) apply(zr,1L,ari,y=y),numeric(D))
  for(name in colnames(drawari)) for(tp in names(period)){
    x<-drawari[period[[tp]],name]
    add("posterior_ari",data.frame(scenario=s,reference=name,period=tp,n=length(x),mean=mean(x),median=median(x),
        q025=unname(quantile(x,.025)),q975=unname(quantile(x,.975))))
  }
  for(h in ids) {
    kids<-intersect(which(map==h),sort(unique(ref)))
    label<-paste(kids,collapse="+"); members<-which(z==h)
    count<-rowSums(fit$size_store[,kids,drop=FALSE]); inter<-rowSums(zr[,members,drop=FALSE]==h)
    jac<-inter/(length(members)+count-inter)
    for(tp in names(period)){
      ix<-period[[tp]]
      add("membership_stability",data.frame(scenario=s,cluster=h,children=label,period=tp,
           n_reference=length(members),occupied=mean(count[ix]>0),size_mean=mean(count[ix]),
           size_q025=unname(quantile(count[ix],.025)),size_q975=unname(quantile(count[ix],.975)),
           mean_member_Jaccard=mean(jac[ix])))
    }
    # For a random member of this coarse cluster within each modal draw,
    # the child's row gates and rank are selected with n_child/n_coarse.
    share <- sweep(fit$size_store[modal,kids,drop=FALSE],1L,count[modal],"/")
    stopifnot(max(abs(rowSums(share)-1))<1e-12)
    gate <- matrix(0,nrow=P,ncol=length(modal))
    ranks<-matrix(0,nrow=length(modal),ncol=K+1L)
    for(j in seq_along(kids)){
      id<-kids[j]
      gate<-gate+sweep(matrix(fit$row_store[,id,modal,drop=FALSE],P,length(modal)),2L,share[,j],"*")
      ix<-cbind(seq_along(modal),fit$q_store[modal,id]+1L)
      ranks[ix]<-ranks[ix]+share[,j]
    }
    stopifnot(max(abs(rowSums(ranks)-1))<1e-12)
    if(length(kids)==1L) stopifnot(max(abs(rowMeans(gate)-fit$row_pip[,h]))<1e-10)
    lo<-which(modal<=D/2); hi<-which(modal>D/2)
    full<-rowMeans(gate); early<-rowMeans(gate[,lo,drop=FALSE]); late<-rowMeans(gate[,hi,drop=FALSE])
    add("coarse_gate_prevalence",data.frame(scenario=s,cluster=h,children=label,acid=acid,
        full=full,early=early,late=late,abs_change=abs(early-late)))
    for(cut in thresholds){
      a<-early>=cut; b<-late>=cut
      add("support_stability",data.frame(scenario=s,cluster=h,children=label,threshold=cut,
          n_reference=length(members),selected_count=sum(full>=cut),
          selected=paste(acid[full>=cut],collapse="/"),early_count=sum(a),late_count=sum(b),
          half_disagreements=sum(xor(a,b)),
          half_jaccard=if(any(a|b))sum(a&b)/sum(a|b) else NA_real_,both_empty=!any(a|b)))
    }
    for(tp in c("modal","early","late")){
      ix<-match(period[[tp]],modal); pr<-colMeans(ranks[ix,,drop=FALSE])
      add("coarse_rank_distribution",data.frame(scenario=s,cluster=h,children=label,period=tp,
          q=0:K,probability=pr))
    }
    rf<-colMeans(ranks); re<-colMeans(ranks[lo,,drop=FALSE]); rl<-colMeans(ranks[hi,,drop=FALSE])
    # A fixed-weight moment summary on the standardised chemical scale.
    # Remove posterior mean uniqueness, then add between-child mean variation.
    w<-ref_size[kids]/sum(ref_size[kids]); mm<-drop(fit$mu_mean[,kids,drop=FALSE]%*%w)
    signal<-matrix(0,P,P)
    for(j in seq_along(kids)){
      id<-kids[j]; delta<-fit$mu_mean[,id]-mm
      signal<-signal+w[j]*(fit$Sigma[[id]]-diag(fit$psi_mean[,id],P)+tcrossprod(delta))
    }
    uniqueness<-drop(fit$psi_mean[,kids,drop=FALSE]%*%w)
    total_cov<-signal+diag(uniqueness,P)
    between<-matrix(0,P,P)
    for(j in seq_along(kids)){
      delta<-fit$mu_mean[,kids[j]]-mm
      between<-between+w[j]*tcrossprod(delta)
    }
    add("chemical_moments",data.frame(scenario=s,cluster=h,children=label,acid=acid,
        mean_standardised=mm,variance_standardised=diag(total_cov),
        within_child_factor_variance=diag(signal-between),between_child_mean_variance=diag(between),
        mean_uniqueness=uniqueness))
    ij<-which(upper.tri(total_cov,diag=TRUE),arr.ind=TRUE)
    add("chemical_covariances",data.frame(scenario=s,cluster=h,children=label,acid1=acid[ij[,1]],acid2=acid[ij[,2]],
         total_covariance=total_cov[ij],within_child_factor_covariance=(signal-between)[ij],
         between_child_means=between[ij]))

    ev<-eigen((signal+t(signal))/2,symmetric=TRUE,only.values=TRUE)$values
    stopifnot(min(ev)>-1e-7*max(1,max(ev))); ev<-pmax(ev,0)
    add("rank_summary",data.frame(scenario=s,cluster=h,children=label,child_reference_sizes=paste(ref_size[kids],collapse="/"),
        child_q_modes=paste(fit$q_hat[kids],collapse="/"),weighted_child_q_mode=which.max(rf)-1L,
        weighted_child_q_mean=sum((0:K)*rf),rank_TV_between_halves=sum(abs(re-rl))/2,
        moment_signal_trace=sum(ev),moment_signal_participation_rank=if(sum(ev^2)>0) sum(ev)^2/sum(ev^2) else 0))
  }
}
for(nm in names(rows)) emit(do.call(rbind,rows[[nm]]),nm)
emit(part,"partitions")
scenario_index <- do.call(rbind,lapply(names(key),function(s){
 rr<-key[[s]]
 data.frame(scenario=s,transfers=paste(paste(alternatives$micro[rr],alternatives$parent[rr],sep="->"),collapse="/"),
    status=if(s=="raw") "observed_partition" else if(s %in% c("micro8","micro9","both")) "blind_top_parent_counterfactual" else "other_parent_counterfactual")
}))
emit(scenario_index,"scenario_index")

saveRDS(list(maps=maps,original_Z=Z,representatives=part[c("id",names(key))],draws_modal=modal,
             model_reference=ref,original_G=orig),file.path(out,"candidate_partitions.rds"))
scores<-do.call(rbind,rows$partition_scores)
stopifnot(abs(scores$ARI[scores$scenario=="raw" & scores$reference=="Area"]-.526992513159047)<1e-12,
          abs(scores$ARI[scores$scenario=="raw" & scores$reference=="Region"]-.843293132266551)<1e-12)
print(scores[c("scenario","reference","groups","ARI","weighted_purity","one_to_one_matched")],digits=7,row.names=FALSE)

