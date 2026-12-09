# Rscript --vanilla compact_mechanism.R <repo> <outdir> [p_csv]
# No MCMC. Reads the archived N=150 paired compact fits, scores common held-out datasets.
args <- commandArgs(TRUE)
stopifnot(length(args)%in%2:3)
repo <- args[1]; out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
dims <- if(length(args)==3L) as.integer(strsplit(args[3L],",",fixed=TRUE)[[1]]) else c(60L,150L,240L)
stopifnot(all(dims %in% c(60L,150L,240L)))
archive <- file.path(repo,"codex","candidate_b_reassessment")
source(file.path(repo,"codex","simfun_design","simfun_candidate.R"))
files <- unzip(file.path(archive,"inputs_and_fits.zip"),list=TRUE)$Name
p_in <- as.integer(sub(".*_p([0-9]+)_.*","\\1",files))
keep <- !is.na(p_in) & (p_in %in% c(12L,dims)) & grepl("^(data|native|rs)/",files)
wk <- tempfile(pattern="B_mechanism_");dir.create(wk)
unzip(file.path(archive,"inputs_and_fits.zip"),files=files[keep],exdir=wk)
old <- read.csv(file.path(archive,"results","components.csv"),na.strings=c("NA",""))
old_score <- read.csv(file.path(archive,"results","score_decomposition.csv"))
truth_meta <- read.csv(file.path(archive,"results","oracle_and_checksums.csv"))
tables <- new.env()
put <- function(nm,row) tables[[nm]]<-c(tables[[nm]],list(row))
load_fit <- function(m,p,ds,fs) readRDS(file.path(wk,m,sprintf("%s_p%d_d%d_s%d.rds",m,p,ds,fs)))
load_data <- function(p,ds) readRDS(file.path(wk,"data",sprintf("B_p%d_d%d.rds",p,ds)))
frob <- function(x) sqrt(sum(x*x))
ari <- function(a,b) {
  ct <- table(a,b); left <- sum(choose(rowSums(ct),2)); right <- sum(choose(colSums(ct),2))
  exp <- left*right/choose(length(a),2); den <- (left+right)/2-exp
  if(den==0) return(as.numeric(left==right))
  (sum(choose(ct,2))-exp)/den
}
lscores <- function(X,mu,Sigma) {
  vapply(seq_along(Sigma),function(j) {
    R <- chol(Sigma[[j]])
    whiten <- forwardsolve(t(R),t(sweep(X,2,mu[,j],"-")))
    -sum(log(diag(R)))-colSums(whiten^2)/2
  },numeric(nrow(X)))
}
diag_scores <- function(X,mu,psi) {
  vapply(seq_len(ncol(mu)),function(j)
    -sum(log(psi[,j]))/2 - rowSums(sweep(sweep(X,2,mu[,j],"-")^2,2,psi[,j],"/"))/2,
    numeric(nrow(X)))
}
score <- function(f,eval,S,U) {
  full <- lscores(eval$X,f$mu,f$Sigma)
  subS <- lapply(f$Sigma,function(V)V[S,S,drop=FALSE])
  subU <- lapply(f$Sigma,function(V)V[U,U,drop=FALSE])
  sig <- lscores(eval$X[,S,drop=FALSE],f$mu[S,,drop=FALSE],subS)
  noise <- lscores(eval$X[,U,drop=FALSE],f$mu[U,,drop=FALSE],subU)
  diagU <- diag_scores(eval$X[,U,drop=FALSE],f$mu[U,,drop=FALSE],f$psi[U,,drop=FALSE])
  centeredU <- diag_scores(eval$X[,U,drop=FALSE],0*f$mu[U,,drop=FALSE],f$psi[U,,drop=FALSE])
  meanU <- diag_scores(eval$X[,U,drop=FALSE],f$mu[U,,drop=FALSE],1+0*f$psi[U,,drop=FALSE])
  # Full and all pruned scores keep fitted means, uniquenesses, and weights by default.
  # Common Gaussian constants can be omitted for MAP allocation.
  withW <- function(x)sweep(x,2,log(f$weights),"+")
  list(full=withW(full),signal=withW(sig),signal_equal=sig,
       remove_SU_only=withW(sig+noise),
       prune_U_loading=withW(sig+diagU),
       prune_U_loading_mu_zero=withW(sig+centeredU),
       prune_U_loading_psi_unit=withW(sig+meanU))
}
seeds <- data.frame(ds=c(3101L,3101L,3102L),fs=c(700L,1700L,700L))
for(p in dims) for(i in seq_len(nrow(seeds))) {
 ds <- seeds$ds[i]; fs <- seeds$fs[i]
 d <- load_data(p,ds); dc <- load_data(12L,ds); S <- 1:12; U <- 13:p
 stopifnot(identical(d$X[,S,drop=FALSE],dc$X),identical(d$z_true,dc$z_true))
 expected <- truth_meta[truth_meta$p==p & truth_meta$data_seed==ds & truth_meta$split=="train",]
 stopifnot(nrow(expected)==1L,expected$X_sha256==d$hash,expected$signal_X_sha256==dc$hash)
 evals <- c(list(d),lapply(93101:93105,function(id) candidate_sample("B",id,50L,p-12L)))
 for(m in c("native","rs")) {
  f <- load_fit(m,p,ds,fs); clean <- load_fit(m,12L,ds,fs)
  k <- length(f$Sigma); jseq <- seq_len(k)
  stopifnot(f$hash==d$hash,clean$hash==dc$hash,length(f$partition)==150L,
    identical(dim(f$psi),c(p,k)),min(f$psi)>0,identical(dim(f$mu),c(p,k)),
    all(f$weights>0),abs(sum(f$weights)-1)<1e-6)
  ctx <- data.frame(method=m,p=p,data_seed=ds,fit_seed=fs)
  ctab <- old[old$method==m & old$p==p & old$data_seed==ds & old$fit_seed==fs,]
  ctab <- ctab[match(jseq,ctab$component),]
  sizes <- as.integer(tabulate(f$partition,nbins=k))
  stopifnot(identical(as.integer(ctab$reported_size),sizes),sum(sizes)==150L)
  subj <- data.frame(S=numeric(k),U=numeric(k),SS_re=numeric(k))
  for(j in jseq) {
    B <- f$Sigma[[j]] - diag(f$psi[,j],p)
    row_energy <- diag(B)
    stopifnot(min(row_energy)> -1e-8)
    row_energy <- pmax(row_energy,0)
    g <- ctab$true_group[j]; size <- sizes[j]
    flag <- if(size==max(sizes)) "largest" else if(size<=5L) "tiny_n_le5" else "other"
    totalS <- sum(row_energy[S]); totalU <- sum(row_energy[U])
    frac <- if(totalS+totalU>0) totalU/(totalS+totalU) else NA_real_
    cond <- if(m=="rs") as.numeric(f$pip[,j]) else rep(NA_real_,p)
    ss_err <- if(is.na(g)) NA_real_ else frob(f$Sigma[[j]][S,S]-d$Sigma[[g]][S,S])
    ss_re <- if(is.na(g)) NA_real_ else ss_err/frob(d$Sigma[[g]][S,S])
    normSU <- frob(B[S,U,drop=FALSE]); fu <- frob(B[U,U,drop=FALSE])
    mean_psi <- mean(f$psi[U,j]); mu_rms <- sqrt(mean(f$mu[U,j]^2))
    put("components",cbind(ctx,component=j,size=size,weight=f$weights[j],true_group=g,
       matched_overlap=ctab$matched_overlap[j],purity=ctab$purity[j],size_status=flag,
       q=f$q[j],energy_S=totalS,energy_U=totalU,noise_fraction=frac,energy_per_S=totalS/12,
       energy_per_U=totalU/length(U),B_SU_F=normSU,B_UU_F=fu,SS_absolute=ss_err,SS_relative=ss_re,
       U_zero_mean_energy=sum(row_energy[U]<1e-12),U_PIP_zero=if(m=="rs")sum(cond[U]==0) else NA_integer_,
       U_PIP_cut_count=if(m=="rs")sum(cond[U]>=.5) else NA_integer_,U_psi_mean=mean_psi,U_mu_rms=mu_rms))
    features <- seq_len(p)
    role <- ifelse(features>12,"global_noise",ifelse(features<=3,"shared","unmatched_private_union"))
    if(!is.na(g)) role[features>3 & features<=12] <- ifelse((4:12)%in%d$support[[g]],"own_private","other_private")
    rows <- data.frame(component=j,size=size,true_group=g,feature=features,
       block=ifelse(features<=12,"signal","nuisance"),truth_role=role,
       true_loading_energy=if(is.na(g)) rep(NA_real_,p) else diag(d$Sigma[[g]])-1,
       mean_loading_energy=row_energy,
       gate_PIP=cond,mean_mu=f$mu[,j],mean_psi=f$psi[,j])
    put("row_energy",cbind(ctx[rep(1L,p),],rows))
    subj$S[j] <- totalS; subj$U[j] <- totalU; subj$SS_re[j] <- ss_re
  }
  h <- sizes/150; meanS <- sum(h*subj$S); meanU <- sum(h*subj$U)
  ts <- table(factor(d$z_true,levels=1:3),factor(f$partition,levels=jseq))
  ass_abs <- sum(vapply(1:3,function(g) sum(ts[g,]*vapply(jseq,function(j)
        frob(f$Sigma[[j]][S,S]-d$Sigma[[g]][S,S]),numeric(1))),numeric(1)))/150
  ass_re <- sum(vapply(1:3,function(g) sum(ts[g,]*vapply(jseq,function(j)
        frob(f$Sigma[[j]][S,S]-d$Sigma[[g]][S,S])/frob(d$Sigma[[g]][S,S]),numeric(1))),numeric(1)))/150
  truth_count <- ncol(d$gamma_true)
  put("energy_by_chain",cbind(ctx,hash=f$hash,signal_hash=dc$hash,reported_G=sum(sizes>0),
      representative_ARI=ari(d$z_true,f$partition),largest=max(sizes),weighted_energy_S=meanS,
      weighted_energy_U=meanU,weighted_noise_fraction=meanU/(meanS+meanU),
      mean_of_component_noise_fractions=sum(h*ifelse(subj$U+subj$S>0,subj$U/(subj$U+subj$S),0)),
      assigned_SS_absolute=ass_abs,assigned_SS_relative=ass_re,
      matched_truths=sum(!is.na(ctab$true_group)),mean_SS_relative_matched=mean(subj$SS_re,na.rm=TRUE)))
  for (pair in combn(truth_count,2L,simplify=FALSE)) {
    g<-pair[1];h2<-pair[2]
    j<-match(g,ctab$true_group); l<-match(h2,ctab$true_group)
    T<-d$Sigma[[g]][S,S]-d$Sigma[[h2]][S,S]
    V<-if(is.na(j)||is.na(l)) NULL else f$Sigma[[j]][S,S]-f$Sigma[[l]][S,S]
    put("matched_pair_separation",cbind(ctx,true1=g,true2=h2,fit1=j,fit2=l,
        overlap1=if(!is.na(j))ctab$matched_overlap[j] else NA,overlap2=if(!is.na(l))ctab$matched_overlap[l] else NA,
        true_distance=frob(T),fit_distance=if(is.null(V))NA else frob(V),
        distance_ratio=if(is.null(V))NA else frob(V)/frob(T),
        pair_geometry_relative_error=if(is.null(V))NA else frob(V-T)/frob(T),
        cosine=if(is.null(V)||frob(V)==0)NA else sum(V*T)/(frob(V)*frob(T))))
  }
  for (eval in evals) {
    test <- eval$data_seed!=ds
    sc <- score(f,eval,S,U)
    if(!test) {
      # Independent direct check on a few observations using reconstructed full covariances.
      pruned <- lapply(jseq,function(j) {
        V <- diag(f$psi[,j],p); V[S,S] <- f$Sigma[[j]][S,S]; V
      })
      direct <- sweep(lscores(eval$X[1:3,,drop=FALSE],f$mu,pruned),2L,log(f$weights),"+")
      stopifnot(max(abs(direct-sc$prune_U_loading[1:3,,drop=FALSE]))<1e-8)
    }
    base <- max.col(sc$full,ties.method="first")
    clean_logits <- lscores(eval$X[,S,drop=FALSE],clean$mu,clean$Sigma)
    clean_pred <- max.col(sweep(clean_logits,2L,log(clean$weights),"+"),ties.method="first")
    clean_sizes <- tabulate(clean_pred,nbins=length(clean$weights))
    put("signal_refit_reference",cbind(ctx,fit_signal_hash=clean$hash,high_fit_hash=f$hash,
        input_is_exact_signal_prefix=TRUE,eval_seed=eval$data_seed,split=if(test)"test" else "train",
        representative_ARI=ari(dc$z_true,clean$partition),plug_in_ARI=ari(eval$z_true,clean_pred),
        predicted_sizes=paste(clean_sizes,collapse="/"),fit_Q=if(m=="native")clean$settings$range.Q else clean$controls$K,
        full_fit_Q=if(m=="native") f$settings$range.Q else f$controls$K))
    for (rule in names(sc)) {
      pred <- max.col(sc[[rule]],ties.method="first")
      v <- tabulate(pred,nbins=k)
      y <- eval$z_true
      val <- ari(y,pred)
      oldrow <- old_score[old_score$method==m & old_score$p==p & old_score$data_seed==ds &
                           old_score$fit_seed==fs & old_score$eval_seed==eval$data_seed,]
      if(rule %in% c("full","signal","signal_equal")) {
        stopifnot(nrow(oldrow)==1L,abs(val-oldrow[[paste0(rule,"_ARI")]])<2e-10)
      }
      put("counterfactual_scores",cbind(ctx,eval_seed=eval$data_seed,split=if(test)"test" else "train",
         rule=rule,ARI=val,predicted_sizes=paste(v,collapse="/"),predicted_occupied=sum(v>0),
         largest_predicted=max(v),changed_from_full=mean(pred!=base)))
    }
  }
 }
}
for(nm in ls(tables)) write.csv(do.call(rbind,tables[[nm]]),file.path(out,paste0(nm,".csv")),row.names=FALSE)
scores <- do.call(rbind,tables$counterfactual_scores)
test <- scores[scores$split=="test",]; train <- scores[scores$split=="train",]
by<-c("method","p","data_seed","fit_seed","rule")
av<-aggregate(test[c("ARI","changed_from_full","largest_predicted","predicted_occupied")],by=test[by],FUN=mean)
av<-merge(av,train[,c(by,"ARI","predicted_sizes")],by=by,suffixes=c("_test","_train"))
write.csv(av,file.path(out,"score_summary.csv"),row.names=FALSE)

