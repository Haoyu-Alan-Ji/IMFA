# Summarize completed fixed chains and archived learned baselines without fitting.
# Usage: Rscript summarize_pyp.R REPO ANALYSIS_DIR [partial]
args <- commandArgs(TRUE)
repo <- normalizePath(args[1],mustWork=TRUE); root <- normalizePath(args[2],mustWork=TRUE)
partial <- length(args)>2L && args[3]=="partial"
# Reuse the same maximum-overlap assignment/tie handling as the archived report.
src <- parse(file=file.path(repo,"codex","candidate_b_reassessment","compare_fits.R"))
index <- which(vapply(src,function(e) length(e)>=3L && identical(e[[1]],as.name("<-")) &&
                                         identical(e[[2]],as.name("align_three")),logical(1)))
stopifnot(length(index)==1L); eval(src[[index]])
model <- list(); components <- list(); truths <- list(); trace <- list(); partitions <- list()
settings <- c("learned","a025_d000","a050_d000","a025_d010","a050_d010")
hist <- function(x) paste(paste0(names(table(x)),"=",as.integer(table(x))),collapse=";")
ratio <- function(x,y) if(y>0) x/y else NA_real_
jaccard <- function(a,b) {u<-union(a,b); if(!length(u)) NA_real_ else length(intersect(a,b))/length(u)}
for (p in c(60L,240L)) for (ds in c(3101L,3102L)) {
  d <- readRDS(file.path(root,"base","data",sprintf("B_p%d_d%d.rds",p,ds)))
  baseline <- readRDS(file.path(root,"base","rs",sprintf("rs_p%d_d%d_s700.rds",p,ds)))
  hash <- digest::digest(d$X,algo="sha256",serializeVersion=2L)
  stopifnot(hash==baseline$hash)
  t <- d$z_true
  for (key in settings) {
    name <- file.path(root,"fits",sprintf("%s_p%d_d%d_s700.rds",key,p,ds))
    if(key!="learned" && !file.exists(name) && partial) next
    f <- if(key=="learned") baseline else readRDS(name)
    ctrl <- setdiff(names(baseline$controls),c("pyp_concentration","pyp_discount","learn_alpha","learn_discount"))
    stopifnot(f$hash==hash,identical(f$initial_partition,baseline$initial_partition),
      identical(f$controls[ctrl],baseline$controls[ctrl]),identical(unname(f$source_md5),unname(baseline$source_md5)))
    z <- f$partition; Z <- f$Z; id <- as.integer(f$reported); G <- length(id); B <- nrow(Z); N <- ncol(Z)
    tc <- table(factor(t,levels=1:3),factor(z,levels=id)); matched <- align_three(tc)
    sz <- as.integer(colSums(tc)); ssort <- sort(sz,decreasing=TRUE)
    ctx <- data.frame(p=p,data_seed=ds,fit_seed=700L,setting=key,stringsAsFactors=FALSE)
    psm <- Reduce("+",lapply(seq_len(B),function(b) outer(Z[b,],Z[b,],"==")))/B
    private <- lapply(1:3,function(g) setdiff(which(d$gamma_true[,g]>0),1:3))
    selected <- lapply(seq_along(id),function(g) which(f$pip[,g]>=.5))
    cTP <- cFP <- cFN <- 0L; f1 <- numeric()
    extra <- setdiff(seq_along(id),matched[!is.na(matched)])
    extra_d <- list()
    for (j in seq_along(id)) {
      dom <- which.max(tc[,j]); g <- match(j,matched); peer <- matched[dom]
      memes <- which(z==id[j]); focal <- memes[t[memes]==dom]
      cohort <- if(!is.na(peer) && peer!=j) which(z==id[peer] & t==dom) else integer()
      keep <- vapply(seq_len(B),function(b){
        labs <- Z[b,]; lv <- sort(unique(labs)); common <- tabulate(match(labs[memes],lv),nbins=length(lv))
        tot <- tabulate(match(labs,lv),nbins=length(lv))
        max(common/(length(memes)+tot-common))
      },numeric(1))
      sel <- selected[[j]]
      host_equal <- if(!is.na(peer) && peer!=j) setequal(sel,selected[[peer]]) else NA
      host_J <- if(!is.na(peer) && peer!=j) jaccard(sel,selected[[peer]]) else NA_real_
      child_host_same <- if(length(focal)>0 && length(cohort)>0) mean(psm[focal,cohort,drop=FALSE]) else NA_real_
      model_private <- private[[dom]]
      if(is.na(g)) {
        cFP <- cFP+length(sel)
        f1 <- c(f1,0)
      } else {
        supp <- which(d$gamma_true[,g]>0);tp <- length(intersect(supp,sel));fp <- length(setdiff(sel,supp))
        fn <- length(setdiff(supp,sel)); cTP <- cTP+tp;cFP<-cFP+fp;cFN<-cFN+fn
        f1<-c(f1,ratio(2*tp,2*tp+fp+fn))
      }
      if(j%in%extra) extra_d[[length(extra_d)+1L]] <- c(duplicate=isTRUE(host_equal),dup_any=!is.na(host_J) && host_J>=.75,
        private=length(intersect(sel,model_private)), nselected=length(sel))
      components[[length(components)+1L]] <- cbind(ctx,data.frame(component=id[j],size=sz[j],
        n_true1=as.integer(tc[1,j]),n_true2=as.integer(tc[2,j]),n_true3=as.integer(tc[3,j]),matched_truth=g,
        dominant_truth=dom,dominant_n=as.integer(tc[dom,j]),matched_component_for_dominant=if(!is.na(peer)) id[peer] else NA_integer_,
        is_extra=is.na(g),n_selected=length(sel),selected_rows=paste(sel,collapse="/"),
        private_of_dominant_selected=length(intersect(sel,model_private)),nuisance_selected=sum(sel>12),
        exact_same_support_as_parent=host_equal,support_Jaccard_parent=host_J,
        representative_members_Jaccard_mean=mean(keep),P_Jaccard_ge_half=mean(keep>=.5),
        P_Jaccard_ge_075=mean(keep>=.75),child_parent_true_pairs_coassigned=child_host_same))
    }
    private_found <- integer(3); spl <- numeric(3)
    for(g in 1:3) {
      active <- which(d$gamma_true[,g]>0); j <- matched[g]
      if(is.na(j)) {cFN<-cFN+length(active);f1<-c(f1,0)}
      ix <- which(t==g)
      second <- vapply(seq_len(B),function(b) {
        szg <- sort(as.integer(table(Z[b,ix])),decreasing=TRUE)
        if(length(szg)>=2) szg[2] else 0L
      },integer(1))
      mu <- psm[ix,ix,drop=FALSE]
      ns <- if(is.na(j)) integer() else selected[[j]]
      private_found[g] <- length(intersect(ns,private[[g]]))
      spl[g] <- mean(second>=5L)
      truths[[length(truths)+1L]] <- cbind(ctx,data.frame(true_group=g,matched_id=if(is.na(j)) NA_integer_ else id[j],
        matched_n=if(is.na(j)) 0L else sz[j],private_recovered=private_found[g],private_total=length(private[[g]]),
        F1=ratio(2*length(intersect(ns,active)),length(ns)+length(active)),
        second_subgroup_representative=sort(c(as.integer(tc[g,]),0L),decreasing=TRUE)[2],
        second_subgroup_median=median(second),P_second_truth_piece_ge1=mean(second>=1L),
        P_second_truth_piece_ge3=mean(second>=3L),P_second_truth_piece_ge5=spl[g],
        first50_P_second_piece_ge5=mean(head(second,50L)>=5L),last50_P_second_piece_ge5=mean(tail(second,50L)>=5L),
        longest_consecutive_draws_second_piece_ge5={r<-rle(second>=5L);max(c(0L,r$lengths[r$values]))},
        mean_truth_pair_split=1-mean(mu[upper.tri(mu)])))
    }
    draw_counts <- t(vapply(seq_len(B),function(b) {
      h<-sort(as.integer(table(Z[b,])),decreasing=TRUE)
      c(nG=length(h),single=sum(h==1),tiny=sum(h<=3),biggest=h[1],second=if(length(h)>=2L) h[2] else 0L)
    },integer(5)))
    stopifnot(all(draw_counts[,1]==f$G_trace))
    trace[[length(trace)+1L]] <- cbind(ctx[rep(1,B),],data.frame(draw=seq_len(B),draw_counts,slice=f$slice_trace))
    partitions[[length(partitions)+1L]] <- cbind(ctx[rep(1,N),],data.frame(i=seq_len(N),truth=t,z=z))
    extra_mat<-if(length(extra_d)) do.call(rbind,extra_d) else matrix(0,nrow=0,ncol=4,
                                                      dimnames=list(NULL,c("duplicate","dup_any","private","nselected")))
    model[[length(model)+1L]]<-cbind(ctx,data.frame(ARI=mclust::adjustedRandIndex(t,z),
      G=G,P_G3=mean(f$G_trace==3L),G_counts=hist(f$G_trace),sizes=paste(ssort,collapse="/"),
      n_singleton=sum(sz==1),n_tiny_le3=sum(sz<=3),largest=ssort[1],second_largest=ssort[2],
      draws_mean_singleton=mean(draw_counts[,2]),draws_mean_tiny_le3=mean(draw_counts[,3]),
      draws_P_any_singleton=mean(draw_counts[,2]>0),draws_P_any_tiny=mean(draw_counts[,3]>0),
      macro_F1=mean(f1),micro_F1=ratio(2*cTP,2*cTP+cFP+cFN),matched_truth_groups=sum(!is.na(matched)),
      private_recovered=sum(private_found),matched_private_vector=paste(private_found,collapse="/"),
      n_extra=length(extra),n_missing=sum(is.na(matched)),extra_sizes=paste(sz[extra],collapse="/"),
      extra_exact_support_dups=sum(extra_mat[,"duplicate"]),extra_high_support_Jaccard=sum(extra_mat[,"dup_any"]),
      extra_selected_rows=sum(extra_mat[,"nselected"]),max_P_second_piece_ge5=max(spl),
      split_subjects_P_ge5=paste(round(spl,3),collapse="/"),max_slice=max(f$slice_trace),
      cap_hit=f$slice$cap_hit_probability,source_hash=f$hash))
  }
}
for(name in c("model","components","truths","trace","partitions")) {
  obj<-do.call(rbind,get(name))
  write.csv(obj,file.path(root,paste0("pyp_",name,".csv")),row.names=FALSE)
}
print(do.call(rbind,model)[,c("p","data_seed","setting","G","ARI","sizes","micro_F1","n_extra","extra_exact_support_dups","max_P_second_piece_ge5")],row.names=FALSE)
