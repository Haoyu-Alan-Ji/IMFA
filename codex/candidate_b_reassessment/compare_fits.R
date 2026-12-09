# Rscript compare_fits.R <run_root> <output_dir> [clean|all|p_csv] [native_subdir]
# Read completed fits only. No fitting or package dependencies.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) >= 2L, length(args) <= 4L, dir.exists(args[1]))
run_root <- args[1]; out <- args[2]
if (!dir.exists(out)) dir.create(out, recursive=TRUE)
scope <- if (length(args)>=3L) args[3] else "all"
native_subdir <- if(length(args)==4L) args[4] else "native"
dims <- switch(scope, clean=12L, all=c(12L,20L,60L,150L,240L),
               as.integer(strsplit(scope,",",fixed=TRUE)[[1L]]))
stopifnot(!anyNA(dims),all(dims %in% c(12,20,60,150,240)))
seeds <- data.frame(ds=c(3101L,3101L,3102L),fs=c(700L,1700L,700L))
collapse <- function(x) paste(x,collapse="/")
ratio <- function(x,y) if(y==0) NA_real_ else x/y
mode_int <- function(z) as.integer(names(which.max(table(z))))
ari <- function(a,b) {
  t <- table(a,b)
  n0 <- sum(choose(rowSums(t),2)); n1 <- sum(choose(colSums(t),2))
  e <- n0*n1/choose(sum(t),2); denom <- (n0+n1)/2-e
  if(denom==0) return(as.numeric(n0==n1))
  (sum(choose(t,2))-e)/denom
}
psm <- function(Z) {
  n <- ncol(Z); m <- matrix(0,n,n)
  for(i in seq_len(nrow(Z))) m <- m+outer(Z[i,],Z[i,],"==")
  m/nrow(Z)
}
rms_psm <- function(a,b) sqrt(mean((a[upper.tri(a)]-b[upper.tri(b)])^2))
frob <- function(x) sqrt(sum(x^2))
# Exact maximum-total-overlap one-to-one assignment with zero-overlap edges disallowed.
# Each bit represents one of the three truths. Tie-break by number of positive pairs.
align_three <- function(tab) {
  stopifnot(nrow(tab)==3L)
  count <- rep(-Inf,8L); count[1L] <- 0
  matched <- matrix(NA_integer_,8L,3L)
  for (j in seq_len(ncol(tab))) {
    new_count <- count; new_matched <- matched
    for (mask in which(is.finite(count))-1L) for (g in 1:3) {
      bit <- bitwShiftL(1L,g-1L)
      if (bitwAnd(mask,bit)!=0L || !tab[g,j]) next
      next_index <- bitwOr(mask,bit)+1L
      value <- count[mask+1L] + 4*tab[g,j] + 1
      if (value > new_count[next_index]) {
        new_count[next_index] <- value
        new_matched[next_index,] <- matched[mask+1L,]
        new_matched[next_index,g] <- j
      }
    }
    count <- new_count; matched <- new_matched
  }
  matched[which.max(count),]
}
extract_hash <- function(a) {
  for(nm in c("hash","x_sha256","X_sha256","sha256"))
    if (!is.null(a[[nm]]) && length(a[[nm]])==1L) return(unname(as.character(a[[nm]])))
  stop("Missing X checksum")
}
store <- new.env(parent=emptyenv())
add <- function(name, row) {
  a <- store[[name]]
  store[[name]] <- c(a,list(row))
}
assemble <- function(name) do.call(rbind,store[[name]])
get_run <- function(p,ds,fs,method) {
  subdir <- if(method=="native") native_subdir else method
  file <- file.path(run_root,subdir,sprintf("%s_p%d_d%d_s%d.rds",method,p,ds,fs))
  if(!file.exists(file)) stop("Expected completed fit: ",file)
  f <- readRDS(file)
  stopifnot(f$p==p,f$data_seed==ds,f$fit_seed==fs)
  f
}
partition_info <- function(f,d,method,p,ds,fs) {
  truth <- as.integer(d$z_true); raw_z <- as.integer(f$partition)
  N <- length(truth); k <- length(f$Sigma); pos <- seq_len(k)
  ids <- if (method=="rs") as.integer(f$reported) else pos
  stopifnot(length(ids)==k,!anyNA(ids),!anyDuplicated(ids))
  if (method=="rs") stopifnot(identical(as.integer(f$labels),ids),
      identical(colnames(f$pip),paste0("cluster_",ids)))
  z <- match(raw_z,ids)
  G <- as.integer(f$G_trace); Z <- as.matrix(f$Z)
  stopifnot(N==150L,identical(sort(unique(truth)),1:3),
            length(z)==N,!anyNA(z),all(z %in% pos),all(is.finite(G)),
            nrow(Z)==length(G),ncol(Z)==N,!anyNA(Z),
            length(f$q)==k,nrow(f$mu)==p,ncol(f$mu)==k,
            length(f$weights)==k,all(vapply(f$Sigma,function(a)
                identical(dim(a),c(as.integer(p),as.integer(p))),logical(1))))
  stopifnot(all(apply(Z,1,function(x)length(unique(x)))==G))
  hash <- extract_hash(f); stopifnot(identical(hash,extract_hash(d)))
  ctx <- data.frame(method=method,p=p,data_seed=ds,fit_seed=fs,hash=hash)
  tab <- unclass(table(factor(truth,levels=1:3),factor(z,levels=pos)))
  sizes <- colSums(tab)
  matched <- align_three(tab)
  P <- psm(Z)
  gtab <- table(G); nsave <- length(G); first <- seq_len(nsave%/%2L)
  ari_fit <- ari(truth,z); gmode <- mode_int(G)
  max_draw <- apply(Z,1,function(x) max(table(x))/N)
  ari_draw <- apply(Z,1,function(x) ari(truth,x))
  row <- cbind(ctx,N=N,G_mode=gmode,P_G3=mean(G==3),G_rep=sum(sizes>0),
    G_trace_counts=collapse(paste(names(gtab),as.vector(gtab),sep=":")),
    sizes=collapse(sizes),largest=max(sizes),largest_fraction=max(sizes)/N,
    giant_over_80pct=max(sizes)/N>.8,P_draw_giant_over_80pct=mean(max_draw>.8),
    ARI=ari_fit,mean_draw_ARI=mean(ari_draw),min_draw_ARI=min(ari_draw),
    max_draw_ARI=max(ari_draw),first_half_PSM_RMS=rms_psm(psm(Z[first,,drop=FALSE]),
                                                  psm(Z[-first,,drop=FALSE])),
    q_by_component=collapse(f$q),matched_true=sum(!is.na(matched)),
    matched_accuracy=sum(tab[cbind(which(!is.na(matched)),matched[!is.na(matched)])])/N,
    retained_draws=nsave)
  add("chains",row)
  add("G_traces",cbind(ctx[rep(1,nsave),],draw=seq_len(nsave),occupied_G=G,largest_share=max_draw,ARI=ari_draw))
  for(quarter in 1:4) {
    ii <- which(ceiling(seq_len(nsave)*4/nsave)==quarter)
    freq <- table(G[ii]); n <- length(ii)
    add("chain_quarters",cbind(ctx,quarter=quarter,n=n,G_mode=mode_int(G[ii]),
       G_frequency=collapse(paste(names(freq),as.integer(freq),sep=":")),
       G_switches=sum(diff(G[ii])!=0),mean_draw_ARI=mean(ari_draw[ii]),
       min_ARI=min(ari_draw[ii]),max_ARI=max(ari_draw[ii]),mean_largest=mean(max_draw[ii])*N))
  }
  add("partitions",cbind(ctx[rep(1,N),],obs=seq_len(N),truth=truth,reported=z))
  for(j in pos) {
    gt <- match(j,matched); ng <- sizes[j]
    add("components",cbind(ctx,component=j,reported_label=ids[j],true_group=gt,reported_size=ng,
        n_truth1=tab[1,j],n_truth2=tab[2,j],n_truth3=tab[3,j],
        matched_overlap=if(is.na(gt)) NA_integer_ else tab[gt,j],
        purity=ratio(max(tab[,j]),ng),estimated_weight=f$weights[j],q=f$q[j],
        status=if (ng==0) "no_reported_members" else if (is.na(gt)) "extra" else "matched"))
  }
  if(method=="rs") {
    stopifnot(identical(dim(f$pip),c(as.integer(p),k)),all(is.finite(f$pip)),
              min(f$pip)>=0,max(f$pip)<=1)
    ps <- f$pip>=0.5
    total <- c(TP=0,FP=0,FN=0); f1 <- numeric()
    for(j in pos) {
      sel <- which(ps[,j]); n_private <- vapply(1:3,function(g)
        sum(c(1:3+3*g) %in% sel),integer(1))
      add("rs_component_support",cbind(ctx,component=j,true_group=match(j,matched),size=sizes[j],
          selected_n=length(sel),selected_rows=collapse(sel),shared_selected=sum(sel<=3),
          private1_selected=n_private[1],private2_selected=n_private[2],private3_selected=n_private[3],
          private_blocks_any=sum(n_private>=1),private_blocks_two_of_three=sum(n_private>=2),
          union_of_12_selected=sum(sel<=12),nuisance_selected=sum(sel>12)))
      if(sizes[j]==0 || j %in% matched) next
      total["FP"] <- total["FP"] + length(sel)
      f1 <- c(f1,0)
    }
    for(g in 1:3) {
      j <- matched[g]; support <- d$support[[g]]
      if (is.na(j)) {
        total["FN"] <- total["FN"] + length(support)
        f1 <- c(f1,0)
        add("rs_truth_support",cbind(ctx,true_group=g,component=NA_integer_,status="missing",
            overlap=NA_integer_,component_size=NA_integer_,TP=NA,FP=NA,FN=NA,TN=NA,
            TPR=NA,FPR=NA,F1=NA,shared_TP=NA,private_TP=NA,other_private_FP=NA,
            nuisance_FP=NA,nuisance_FPR=NA,other_private_FPR=NA))
        next
      }
      pred <- which(ps[,j]); tp <- sum(pred %in% support); fp <- length(pred)-tp
      fn <- length(support)-tp; tn <- p-length(support)-fp
      F1 <- ratio(2*tp,2*tp+fp+fn); f1 <- c(f1,F1)
      total <- total + c(tp,fp,fn)
      bad_private <- sum(pred>3 & pred<=12 & !pred %in% support)
      nuisance_fp <- sum(pred>12)
      add("rs_truth_support",cbind(ctx,true_group=g,component=j,status="matched",
           overlap=tab[g,j],component_size=sizes[j],TP=tp,FP=fp,FN=fn,TN=tn,
           TPR=ratio(tp,tp+fn),FPR=ratio(fp,fp+tn),F1=F1,shared_TP=sum(pred<=3),
           private_TP=sum(pred %in% setdiff(support,1:3)),other_private_FP=bad_private,
           nuisance_FP=nuisance_fp,nuisance_FPR=ratio(nuisance_fp,p-12),other_private_FPR=bad_private/6))
    }
    use <- which(sizes>0)
    union <- apply(ps[,use,drop=FALSE],1,any); u <- seq_len(p)<=12
    add("rs_chain_support",cbind(ctx,matched_groups=sum(!is.na(matched)),extra=sum(sizes>0)-sum(!is.na(matched)),
       missing=sum(is.na(matched)),penalized_macro_F1=mean(f1),
       penalized_micro_F1=unname(ratio(2*total[1],2*total[1]+total[2]+total[3])),
       TP_total=unname(total[1]),FP_with_extras=unname(total[2]),FN_with_missing=unname(total[3]),
       union12_recalled=sum(union & u),union_nuisance_FP=sum(union & !u),
       union_F1=ratio(2*sum(union & u),sum(union)+sum(u))))
    rows <- expand.grid(feature=seq_len(p),component=pos)
    rows$PIP <- as.vector(f$pip); rows$selected <- rows$PIP>=.5
    add("rs_PIP",cbind(ctx[rep(1,nrow(rows)),],rows))
  }
  S <- 1:12; U <- setdiff(seq_len(p),S)
  for(g in 1:3) {
    j <- matched[g]
    obs <- if(is.na(j)) NA_integer_ else tab[g,j]
    for(block in c("all","SS","UU","SU")) {
      ix <- switch(block,all=seq_len(p),SS=S,UU=U,SU=S)
      iy <- switch(block,all=seq_len(p),SS=S,UU=U,SU=U)
      target <- d$Sigma[[g]][ix,iy,drop=FALSE]
      nonempty <- length(target)>0
      err <- if(!is.na(j) && nonempty) f$Sigma[[j]][ix,iy,drop=FALSE]-target else NULL
      absolute <- if(is.null(err)) NA_real_ else frob(err)
      ref <- if(nonempty) frob(target) else NA_real_
      add("covariance_blocks",cbind(ctx,true_group=g,component=j,overlap=obs,block=block,
        status=if(is.na(j)) "missing" else if (!nonempty) "empty_block" else "matched",
        entries=length(target),true_frobenius=ref,
        error_frobenius=absolute,relative_error=if(is.finite(ref)&&ref>0) absolute/ref else NA_real_,
        rms_entry_error=if(is.null(err)) NA_real_ else sqrt(mean(err^2)),
        max_abs_error=if(is.null(err)) NA_real_ else max(abs(err))))
    }
  }
  # Every observation evaluates its own true group against the component it actually entered.
  # This companion to matched errors remains interpretable with giant or extra components.
  for(block in c("SS","UU","SU")) {
    ix <- if(block=="UU") U else S
    iy <- if(block=="SS") S else U
    if(!length(ix) || !length(iy)) next
    per_person <- relative <- 0
    for(g in 1:3) for(j in which(tab[g,]>0L)) {
      delta <- f$Sigma[[j]][ix,iy,drop=FALSE]-d$Sigma[[g]][ix,iy,drop=FALSE]
      per_person <- per_person + tab[g,j]*sqrt(mean(delta^2))/N
      if(block!="SU") relative <- relative + tab[g,j]*frob(delta)/frob(d$Sigma[[g]][ix,iy,drop=FALSE])/N
    }
    add("assigned_covariance",cbind(ctx,block=block,n=N,mean_per_person_rms=per_person,
        mean_per_person_relative_error=if(block=="SU") NA_real_ else relative))
  }
  list(ctx=ctx,partition=z,PSM=P,summary=row,hash=hash)
}
model_pair <- function(a,b,kind) {
  stopifnot(identical(a$hash,b$hash))
  data.frame(p=a$ctx$p,data_seed=a$ctx$data_seed,comparison=kind,method1=a$ctx$method,
    fit_seed1=a$ctx$fit_seed,method2=b$ctx$method,fit_seed2=b$ctx$fit_seed,hash=a$hash,
    ARI_partitions=ari(a$partition,b$partition),offdiag_PSM_RMS=rms_psm(a$PSM,b$PSM),
    ARI1=a$summary$ARI,ARI2=b$summary$ARI,
    ARI2_minus_ARI1=b$summary$ARI-a$summary$ARI)
}
for (p in dims) {
  same <- list()
  for(i in seq_len(nrow(seeds))) {
    ds <- seeds$ds[i]; fs <- seeds$fs[i]
    d <- readRDS(file.path(run_root,"data",sprintf("B_p%d_d%d.rds",p,ds)))
    stopifnot(identical(dim(d$X),c(150L,p)),identical(as.integer(table(d$z_true)),rep(50L,3L)),
              identical(lapply(d$support,as.integer),list(1:6,c(1:3,7:9),c(1:3,10:12))))
    f <- lapply(c("native","rs"),function(m) {
      a <- get_run(p,ds,fs,m)
      partition_info(a,d,m,p,ds,fs)
    })
    add("paired_agreement",model_pair(f[[1]],f[[2]],"paired_models"))
    if(ds==3101L && fs==700L) same <- f
    if(ds==3101L && fs==1700L) for(j in 1:2)
      add("paired_agreement",model_pair(same[[j]],f[[j]],"same_model_two_chains"))
  }
}
for(nm in sort(ls(store))) {
  write.csv(assemble(nm),file.path(out,paste0(nm,".csv")),row.names=FALSE,na="NA")
}

