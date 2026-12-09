# Baseline diagnostic of saved native IMIFA fits. No fitting or tuning.
# Rscript --vanilla native_block_diagnostic.R <raw-fit directory OR native_scoring_inputs.rds> <repo> <output directory>
args <- commandArgs(TRUE)
indir <- normalizePath(args[1])
repo <- normalizePath(args[2])
outdir <- normalizePath(args[3])
if(dir.exists(indir)) suppressPackageStartupMessages(library(IMIFA)) # raw-loading array method
source(file.path(repo, "R", "simfun.R"))
normF <- function(A) sqrt(sum(A^2))
rms <- function(A) sqrt(mean(A^2))
ari <- mclust::adjustedRandIndex
add <- function(key, x) storage[[key]] <<- rbind(storage[[key]], x)
store_row <- function(key, x) add(key, cbind(id, x))
density <- function(X, m, A) {
    R <- chol(A)
    e <- forwardsolve(t(R), t(sweep(X, 2, m)))
    -ncol(X)*log(2*pi)/2 - sum(log(diag(R))) - colSums(e^2)/2
}
block_rms <- function(A,i,j) if(length(i)*length(j)>0) rms(A[i,j,drop=FALSE]) else NA_real_
block_rel <- function(A,T,i) if(length(i)) normF((A-T)[i,i,drop=FALSE])/normF(T[i,i,drop=FALSE]) else NA_real_
mahal <- function(d,A) sqrt(drop(crossprod(d,solve(A,d))))
xdata <- function(dataset, p) {
    M <- simfun_study(n=50, p=240, q=c(2,3,4), active=5, loadings=c(2,4,6), psi=1,
        equal_energy=FALSE,seed=dataset)
    # Historic independent test generator: 200 per group; all prefixes from the same p=240 realization.
    set.seed(700000L + dataset)
    nt <- 200L
    X <- do.call(rbind,lapply(M$Lambda,function(L) {
        eta <- matrix(rnorm(nt*ncol(L)),nt)
        eta %*% t(L) + matrix(rnorm(nt*nrow(L)),nt)
    }))
    list(train=M$X[,seq_len(p),drop=FALSE], train_z=M$z_true, test=X[,seq_len(p),drop=FALSE],
         test_z=rep(seq_len(3L),each=nt),Sigma=lapply(M$Sigma,function(A) A[seq_len(p),seq_len(p),drop=FALSE]))
}
score_fit <- function(id,dat,mu,Sigma,w,q_modes,reference,fit_for_truth,nb) {
    p <- ncol(dat$train); S <- seq_len(5); U <- setdiff(seq_len(p),S); G <- length(w); K <- seq_len(G)
    coverage <- sum(!is.na(fit_for_truth)); unmatched <- which(is.na(fit_for_truth))
    for(split in c("train","test")){
        X <- if(split=="train") dat$train else dat$test
        y <- if(split=="train") dat$train_z else dat$test_z
        full<-ss<-matrix(0,nrow(X),G)
        for(g in K){
            full[,g]<-density(X,mu[,g],Sigma[[g]])
            ss[,g]<-density(X[,S,drop=FALSE],mu[S,g],Sigma[[g]][S,S])
        }
        oracleF<-vapply(dat$Sigma,function(A)density(X,rep(0,p),A),numeric(nrow(X)))
        oracleS<-vapply(dat$Sigma,function(A)density(X[,S],rep(0,5),A[S,S]),numeric(nrow(X)))
        predict_max<-function(m)max.col(m,ties.method="first")
        od<-max(abs(sweep(oracleF-oracleS,1,(oracleF-oracleS)[,1])))
        stopifnot(od<1e-9,identical(predict_max(oracleF),predict_max(oracleS)))
        pr<-list(full=predict_max(sweep(full,2,log(w),"+")),signal=predict_max(sweep(ss,2,log(w),"+")),
                 signal_equal=predict_max(ss))
        if(!length(U))stopifnot(identical(pr$full,pr$signal))
        sd_noise <- if(length(U)&&G>1)combn(K,2,function(v)sd((full-ss)[,v[1]]-(full-ss)[,v[2]])) else NA_real_
        add("scores",cbind(id,data.frame(split=split,draws_at_G=nb,G=G,truth_coverage=coverage,
             unmatched_truth=paste(unmatched,collapse="/"),q_modes=paste(q_modes,collapse="/"),
             max_cluster=max(tabulate(reference))/length(reference),native_MAP_train_ARI=ari(dat$train_z,reference),
             oracle_ARI=ari(y,predict_max(oracleF)),oracle_odds_maxdiff=od,
             full_ARI=ari(y,pr$full),signal_ARI=ari(y,pr$signal),signal_equal_ARI=ari(y,pr$signal_equal),
             full_to_signal_changed=mean(pr$full!=pr$signal),signal_to_equal_changed=mean(pr$signal!=pr$signal_equal),
             conditional_noise_pair_logodds_sd_min=min(sd_noise),conditional_noise_pair_logodds_sd_max=max(sd_noise),
             full_sizes=paste(tabulate(pr$full,nbins=G),collapse="/"),signal_sizes=paste(tabulate(pr$signal,nbins=G),collapse="/"),
             signal_equal_sizes=paste(tabulate(pr$signal_equal,nbins=G),collapse="/"))))
    }
}

storage <- list()
if(!dir.exists(indir)) {
    for(a in readRDS(indir)) {
        id <- a$metadata; dat <- xdata(id$data_seed,id$p)
        stopifnot(identical(digest::digest(dat$train,algo="sha256",serializeVersion=2L),a$source_sha256))
        score_fit(id,dat,a$mu,a$covariance,a$weight,a$q,a$MAP,a$matched_fit,a$draws_at_G)
    }
    write.csv(storage$scores,file.path(outdir,"native_scores.csv"),row.names=FALSE)
    quit("no",status=0L)
}
inputs <- list()
for(file in list.files(indir, "^fit_d[0-9]+_p[0-9]+_s[0-9]+[.]rds$",full.names=TRUE)){
    f <- readRDS(file)
    stopifnot(identical(f$controls$method,"IMIFA"),identical(f$controls$centering,FALSE),
              identical(f$controls$scaling,"none"),isTRUE(f$controls$pi.switch))
    id <- data.frame(data_seed=f$data_seed, p=f$p, fit_seed=f$seed)
    p <- f$p; S <- seq_len(5L); U <- setdiff(seq_len(p),S)
    d <- readRDS(file.path(indir,sprintf("data_d%d_p%d.rds",f$data_seed,p)))
    dat <- xdata(f$data_seed,p)
    stopifnot(identical(d$X,dat$train),identical(d$truth,dat$train_z),identical(f$dataset_hash,d$sha256))
    for(j in 1:3) stopifnot(max(abs(d$Sigma[[j]]-dat$Sigma[[j]]))<1e-12)
    h <- f$results; cl <- h$Clust; raw <- f$raw[[1]][[1]]
    G <- as.integer(h$GQ.results$G.Mode); reference <- as.integer(cl$MAP)
    B <- which(f$G_trace==G); nb <- length(B); K <- seq_len(G)
    stopifnot(h$GQ.results$G==G,nrow(cl$z)==nb,identical(reference,as.integer(f$z_hat)))
    rawL <- as.array(raw$load); Lq <- matrix(0,G,nb)
    Sigma <- lapply(K, function(x) matrix(0,p,p))
    # Match each occupied label in the raw draw to the package-relabelled allocation at the same draw.
    for(i in seq_along(B)){
        b <- B[i]; tt <- table(factor(cl$z[i,],levels=K), raw$z.store[b,])
        stopifnot(all(rowSums(tt>0)==1),all(colSums(tt>0)==1))
        k <- as.integer(colnames(tt)[apply(tt,1L,which.max)])
        w <- raw$pi.prop[k,b]; w <- w/sum(w)
        stopifnot(max(abs(w-cl$pi.prop[,i]))<1e-10)
        for(g in K) {
            k0 <- k[g]
            q <- as.integer(raw$Q.store[k0,b])
            # The first q columns are the actual active draw; R array indexing does not preserve axes.
            L <- matrix(rawL[,seq_len(q),k0,b,drop=FALSE],nrow=p,ncol=q)
            ps <- raw$psi[,k0,b]; m <- raw$mu[,k0,b]
            stopifnot(all(is.finite(L)),all(ps>0),max(abs(m-h$Means$mus[[g]][,i]))<1e-9,
                max(abs(ps-h$Uniquenesses$psis[[g]][,i]))<1e-9,
                q==h$GQ.results$Stored.Q[g,i])
            Sg <- tcrossprod(L)+diag(ps,p)
            chol(Sg)
            Sigma[[g]] <- Sigma[[g]]+Sg/nb
            Lq[g,i] <- q
        }
    }
    w <- as.numeric(cl$post.pi); mu <- h$Means$post.mu
    stopifnot(max(abs(w-rowMeans(cl$pi.prop)))<1e-10, abs(sum(w)-1)<1e-10,
              all(vapply(Sigma,function(x) min(eigen(x,symmetric=TRUE,only.values=TRUE)$values)>0,TRUE)))
    trueN <- 3L
    T <- table(factor(d$truth,levels=1:3),factor(reference,levels=K))
    square <- matrix(0,max(G,trueN),max(G,trueN))
    square[seq_len(trueN),K] <- T
    chosen <- as.integer(clue::solve_LSAP(square,maximum=TRUE))[seq_len(trueN)]
    fit_for_truth <- ifelse(chosen>G,NA_integer_,chosen)
    assignments <- rep(NA_integer_,G)
    for(t in 1:3) if(!is.na(fit_for_truth[t])){
        g <- fit_for_truth[t]
        if(T[t,g]>0) assignments[g] <- t else fit_for_truth[t]<-NA_integer_
    }
    for(g in K){
        t <- assignments[g]
        TT <- if(is.na(t)) matrix(NA,p,p) else dat$Sigma[[t]]
        A <- Sigma[[g]]; diff <- A-TT; muU <- if(length(U))rms(mu[U,g]) else NA_real_
        stopifnot(abs(sum(w)-1)<1e-12)
        store_row("components",data.frame(fit_component=g,matched_truth=t,fit_n=sum(T[,g]),post_weight=w[g],
            true_n=if(is.na(t)) NA else sum(T[t,]), overlap=if(is.na(t)) NA else T[t,g],
            purity=max(T[,g])/sum(T[,g]),truth_counts=paste(as.integer(T[,g]),collapse="/"),
            q_mode=as.integer(h$GQ.results$Q.Mode[g]),q_mean=mean(Lq[g,]),true_q=if(is.na(t)) NA else c(2,3,4)[t],
            signal_cov_rel=block_rel(A,TT,S),signal_cov_rms=block_rms(diff,S,S),noise_cov_rel=block_rel(A,TT,U),
            noise_cov_rms=block_rms(diff,U,U),cross_cov_rms=block_rms(diff,S,U),signal_mu_rms=rms(mu[S,g]),noise_mu_rms=muU,
            signal_psi_rms_error=rms(h$Uniquenesses$post.psi[S,g]-1),
            noise_psi_rms_error=if(length(U))rms(h$Uniquenesses$post.psi[U,g]-1) else NA_real_,
            noise_factor_diag_mean=if(length(U))mean(diag(A)[U]-h$Uniquenesses$post.psi[U,g]) else NA_real_))
    }
    inputs[[sub("[.]rds$", "", basename(file))]] <- list(metadata=id, source_sha256=f$dataset_hash,
        mu=mu, covariance=Sigma, weight=w, psi=h$Uniquenesses$post.psi, q=h$GQ.results$Q.Mode, MAP=reference,
        matched_truth=assignments, matched_fit=fit_for_truth, draws_at_G=nb)
    for(t in which(is.na(fit_for_truth))){
        store_row("missing_truth",data.frame(truth_component=t,n=sum(T[t,]),alloc_sizes=paste(T[t,],collapse="/")))
    }
    if(G>=2) for(gh in combn(K,2,simplify=FALSE)){
        g<-gh[1];j<-gh[2];tg<-assignments[g];tj<-assignments[j]; D<-Sigma[[g]]-Sigma[[j]]
        dmu<-mu[,g]-mu[,j]
        DD <- if(is.na(tg)||is.na(tj)) matrix(NA,p,p) else dat$Sigma[[tg]]-dat$Sigma[[tj]]
        store_row("geometry",data.frame(g=g,h=j,truth_g=tg,truth_h=tj,
          signal_mean_L2=sqrt(sum(dmu[S]^2)), signal_mean_Mahalanobis=mahal(dmu[S],(Sigma[[g]][S,S]+Sigma[[j]][S,S])/2),
          signal_cov_separation_fit=normF(D[S,S]),signal_cov_separation_truth=normF(DD[S,S]),
          nuisance_mean_L2=if(length(U))sqrt(sum(dmu[U]^2)) else NA_real_,
          nuisance_cov_diff_rms=block_rms(D,U,U),cross_cov_diff_rms=block_rms(D,S,U)))
    }
    score_fit(id,dat,mu,Sigma,w,h$GQ.results$Q.Mode,reference,fit_for_truth,nb)
}
saveRDS(inputs,file.path(outdir,"native_scoring_inputs.rds"),compress="xz")
for(key in names(storage))write.csv(storage[[key]],file.path(outdir,paste0("native_",key,".csv")),row.names=FALSE)





