# Rscript --vanilla match_ties.R STUDY_DIRECTORY
# Enumerate unique optimal train-membership assignments. Each truth group may be
# unmatched, or matched to one occupied estimated group with strictly positive overlap.
# Fit parameters, feature support and test observations never decide an assignment.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1L])
out <- file.path(root, "tables")
scores_file <- file.path(out, "fit_summary.csv")
component_file <- file.path(out, "matched_components.csv")
stopifnot(file.exists(scores_file), file.exists(component_file))
scores <- read.csv(scores_file, stringsAsFactors=FALSE)
components <- read.csv(component_file, stringsAsFactors=FALSE)
paths <- unlist(lapply(c("native","rs"), function(m)
  list.files(file.path(root,m,"fits"), pattern="[.]rds$", full.names=TRUE)))
stopifnot(length(paths)>0L)
fr <- function(x) sqrt(sum(x*x))
ranges <- function(x) if(all(is.na(x))) c(NA_real_,NA_real_) else range(x,na.rm=TRUE)
same_number <- function(x,y) isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-10))
cache <- new.env()
all_rows <- lapply(paths, function(path) {
  fit <- readRDS(path)
  id <- as.character(fit$condition); method <- as.character(fit$model)
  if(!exists(id,cache,inherits=FALSE)) cache[[id]] <- readRDS(file.path(root,"data",paste0(id,".rds")))
  d <- cache[[id]]
  truth <- as.integer(d$z[d$train]); groups <- as.integer(fit$g_labels)
  S <- d$support!=0; sig <- which(rowSums(S)>0)
  z <- as.integer(fit$zhat)
  tt <- table(factor(truth,levels=1:3),factor(z,levels=groups))
  ntruth <- as.numeric(rowSums(tt)); occ <- which(colSums(tt)>0)
  stopifnot(sum(tt)==length(truth),all(ntruth>0),length(occ)>0)
  # 0 is the unique unmatched state for each true group. Unmatched states can
  # coexist. Non-zero predicted slots must be disjoint across true groups.
  options <- lapply(1:3,function(j)c(which(tt[j,]>0L),0L))
  cand <- as.matrix(expand.grid(options,KEEP.OUT.ATTRS=FALSE))
  good <- apply(cand,1,function(a)!anyDuplicated(a[a>0L]))
  cand <- cand[good,,drop=FALSE]
  ext <- cbind(0L,tt)
  overlap <- rowSums(vapply(1:3,function(j)ext[j,1L+cand[,j]],numeric(nrow(cand))))
  best <- max(overlap)
  maps <- cand[overlap==best,,drop=FALSE]
  # Match the frozen point estimate's selection order: first eligible slot for
  # truth1, then truth2, then truth3. The unmatched slot comes last per truth.
  ord <- do.call(order,lapply(1:3,function(j)match(maps[,j],options[[j]])))
  maps <- maps[ord,,drop=FALSE]
  # Independent maximum total with rectangular assignment padded to square.
  n <- max(dim(tt)); pad <- matrix(0L,n,n)
  pad[1:3,seq_along(groups)] <- tt
  lsap <- as.integer(clue::solve_LSAP(pad,maximum=TRUE))
  stopifnot(sum(pad[cbind(seq_len(n),lsap)])==best)
  Cfull <- Csig <- matrix(NA_real_,3,length(groups))
  for(j in 1:3)for(k in occ){
    E <- fit$Sigma[[k]]-d$Sigma[[j]]
    Cfull[j,k] <- fr(E)/fr(d$Sigma[[j]])
    Csig[j,k] <- fr(E[sig,sig,drop=FALSE])/fr(d$Sigma[[j]][sig,sig,drop=FALSE])
  }
  vals <- t(vapply(seq_len(nrow(maps)),function(i){
    m <- maps[i,];g <- which(m>0L);indices <- cbind(g,m[g])
    f1 <- NA_real_
    if(method=="RS"){
      calls <- matrix(FALSE,nrow(S),3)
      calls[,g] <- fit$pip[,m[g],drop=FALSE]>=.5
      extra <- setdiff(occ,m[g])
      tp <- sum(calls & S)
      fp <- sum(calls & !S)+sum(fit$pip[,extra,drop=FALSE]>=.5)
      fn <- sum(!calls & S)
      f1 <- 2*tp/(2*tp+fp+fn)
    }
    c(F1=f1,full=weighted.mean(Cfull[indices],ntruth[g]),signal=weighted.mean(Csig[indices],ntruth[g]))
  },numeric(3)))
  fs <- ranges(vals[,"F1"]); full <- ranges(vals[,"full"]); signal <- ranges(vals[,"signal"])
  context <- list(condition=id,model=method,variant=as.character(fit$variant),seed=as.integer(fit$seed))
  key <- function(df)df$condition==context$condition & df$model==context$model &
                      df$variant==context$variant & df$seed==context$seed
  point <- scores[key(scores),,drop=FALSE]; part <- components[key(components),,drop=FALSE]
  if(nrow(point)==1L){
    stopifnot(nrow(part)==3L)
    part <- part[order(part$truth_g),]
    pm <- match(part$estimated_label,groups);pm[is.na(pm)]<-0L
    stopifnot(identical(as.integer(maps[1,]),as.integer(pm)),sum(part$overlap)==best,
       same_number(vals[1,"F1"],point$F1),same_number(vals[1,"full"],point$full_cov_error),
       same_number(vals[1,"signal"],point$signal_cov_error))
    checked <- TRUE
  }else{
    stopifnot(nrow(point)==0L,nrow(part)==0L)
    checked <- FALSE # score_fits.R may still be processing a newly saved fit.
  }
  data.frame(context,optimal_mappings=nrow(maps),max_training_overlap=best,ntrain=sum(tt),
    F1_point=vals[1,"F1"],F1_min=fs[1],F1_max=fs[2],
    full_cov_error_point=vals[1,"full"],full_cov_error_min=full[1],full_cov_error_max=full[2],
    signal_cov_error_point=vals[1,"signal"],signal_cov_error_min=signal[1],signal_cov_error_max=signal[2],
    checked_against_score_tables=checked,check.names=FALSE)
})
ans <- do.call(rbind,all_rows)
ans <- ans[order(ans$condition,ans$model,ans$variant,ans$seed),]
write.csv(ans,file.path(out,"match_ties.csv"),row.names=FALSE,na="")
cat(nrow(ans),"fits processed;",sum(ans$optimal_mappings>1),"with ambiguous optimal assignments;",
    sum(ans$checked_against_score_tables),"verified against score_fits.R tables.\n")

