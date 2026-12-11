# Rscript verify_design.R <repo> <study>
args<-commandArgs(TRUE); stopifnot(length(args)==2L);repo<-args[1]; study<-args[2]
out<-file.path(study,"design");datadir<-file.path(study,"data")
ids<-c("A",paste0("B",c(12,20,40,60,100,120,240)),"C","private075","private050","private025","snr2","snr4","imb75","imb100","hetero","composite")
getd<-function(id)readRDS(file.path(datadir,paste0(id,".rds")))
emit<-function(x,nm) write.csv(x,file.path(out,paste0(nm,".csv")),row.names=FALSE,na="")
# Independent central differences check the analytic rank validation in make_study_data.R.
jacobian_check<-function(L){
  L<-L[rowSums(L^2)>0,,drop=FALSE];m<-nrow(L);q<-ncol(L)
  lower<-lower.tri(diag(m),diag=TRUE);theta<-c(L,rep(1,m))
  map<-function(a){F<-matrix(a[seq_len(m*q)],m,q);(tcrossprod(F)+diag(tail(a,m),m))[lower]}
  eps<-1e-5; J<-vapply(seq_along(theta),function(i){
    v<-numeric(length(theta));v[i]<-eps;(map(theta+v)-map(theta-v))/(2*eps)
  },numeric(sum(lower)))
  eig<-svd(J,nu=0,nv=0)$d;k<-m*q+m-q*(q-1)/2
  c(q=q,jacobian_rank=sum(eig>max(eig)*1e-8),target_rank=k,smallest_nonzero_singular=eig[k],residual_df=sum(lower)-k)
}

hash_file<-function(path) unname(tools::md5sum(path))
oracle_scores<-function(d) {
   vapply(1:3,function(g){
    s<-chol(d$Sigma[[g]])
    wh<-forwardsolve(t(s),t(sweep(d$X,2,d$mu[[g]])))
    log(d$weights[g])-sum(log(diag(s)))-colSums(wh^2)/2
   },numeric(nrow(d$X)))
}
ari<-function(z,zh){a<-table(z,zh);pair<-function(x)sum(x*(x-1)/2);u<-pair(rowSums(a));v<-pair(colSums(a));ev<-u*v/choose(sum(a),2);(pair(a)-ev)/((u+v)/2-ev)}
base<-getd("B12");scores0<-oracle_scores(base)
params<-energy<-splits<-classes<-cross<-list()
for(id in ids){
  d<-getd(id)
  stopifnot(all(dim(d$X)==c(d$N,d$p)),!anyDuplicated(c(d$train,d$test)),identical(sort(c(d$train,d$test)),seq_len(d$N)))
  S<-d$support;p<-d$p
  stopifnot(is.logical(S),all(dim(S)==c(p,3)),identical(rowSums(S)==3L,d$common),identical(rowSums(S)==0L,d$global_noise))
  scores<-oracle_scores(d); pred<-max.col(scores,ties.method="first")
  params[[id]]<-data.frame(id=id,family=d$family,p=p,n_global_noise=sum(d$global_noise),N=d$N,n_train=length(d$train),n_test=length(d$test),
    n1=d$n_per_group[1],n2=d$n_per_group[2],n3=d$n_per_group[3],train_sizes=paste(as.integer(table(d$z[d$train])),collapse="/"),
    test_sizes=paste(as.integer(table(d$z[d$test])),collapse="/"),q=paste(d$q,collapse="/"),
    private_energy_multiplier=d$private_energy_multiplier,residual_variance=d$psi_multiplier,
    data_seed=d$data_seed,split_seed=d$split_seed,data_md5=hash_file(file.path(datadir,paste0(id,".rds"))))
  if(grepl("^B[0-9]+$",id)){
   lineage<-identical(base$X,d$X[,1:12,drop=FALSE])&&identical(base$train,d$train)&&identical(base$z,d$z)
   err<-max(abs(sweep(scores-scores0,1,(scores-scores0)[,1])))
   stopifnot(lineage,err<1e-9,identical(max.col(scores,ties.method="first"),max.col(scores0,ties.method="first")))
   cross[[id]]<-data.frame(id=id,p=p,first_12_and_split_identical=lineage,max_oracle_logodds_delta=err)
  }
  for(g in seq_len(3)){
    L<-d$L[[g]];s<-d$Sigma[[g]];ps<-d$psi[[g]];tot<-sum(L^2);res<-sum(ps)
    stopifnot(all.equal(s,tcrossprod(L)+diag(ps,p),tolerance=1e-12),all((rowSums(L^2)>0)==S[,g]))
    eig<-eigen(crossprod(L),symmetric=TRUE,only.values=TRUE)$values
    jc<-jacobian_check(L)
    energy[[length(energy)+1L]]<-data.frame(id=id,cluster=g,active_rows=sum(S[,g]),common_rows=sum(d$common),
       private_rows=sum(d$private[,g]),foreign_active_rows=sum(d$other_cluster_only[,g]),global_noise_rows=sum(d$global_noise),
       factor_energy=tot,common_energy=sum(L[d$common,,drop=FALSE]^2),private_energy=sum(L[d$private[,g],,drop=FALSE]^2),
       global_noise_loading_energy=sum(L[d$global_noise,,drop=FALSE]^2),residual_energy=res,signal_fraction=tot/(tot+res),
       signal_fraction_on_active=tot/(tot+sum(ps[S[,g]])),eig1=eig[1],eig2=eig[2],eig3=eig[3],
       q=jc["q"],positive_rank=sum(eig>max(eig)*1e-8),unique_covariance_parameters=sum(S[,g])*(sum(S[,g])+1)/2,
       effective_parameters=jc["target_rank"],covariance_jacobian_rank=jc["jacobian_rank"],residual_df=jc["residual_df"],
       smallest_identifiable_singular_value=jc["smallest_nonzero_singular"])
  }
  for(sample in c("train","test")){
    i<-d[[sample]]
    classes[[length(classes)+1L]]<-data.frame(id=id,partition=sample,n=length(i),ARI=ari(d$z[i],pred[i]),accuracy=mean(d$z[i]==pred[i]))
  }
  splits[[id]]<-data.frame(id=id,row=seq_len(d$N),group=d$z,membership=ifelse(seq_len(d$N)%in%d$train,"train","test"))
}
meta<-do.call(rbind,params);ener<-do.call(rbind,energy)
emit(meta,"conditions");emit(ener,"true_energy_and_rank");emit(do.call(rbind,classes),"oracle_by_split")
emit(do.call(rbind,splits),"split_manifest");emit(do.call(rbind,cross),"B_nested_prefix")
for(id in c("hetero","composite")){
 z<-ener[ener$id==id,]
 stopifnot(all(z$covariance_jacobian_rank==z$effective_parameters),identical(as.numeric(z$residual_df),c(9,4,0)))
}
# Compare with fingerprints taken directly from the archived pre-split R objects.
reference_dir <- file.path(repo, "test", "synthetic_simulation", "design")
reference <- read.csv(file.path(reference_dir, "historical_parameter_hashes.csv"))
stopifnot(identical(reference$p, c(12L, 20L, 60L, 240L)), all(reference$data_seed == 3101L))
fields <- c("X", "z", "L", "Sigma")
for (i in seq_len(nrow(reference))) {
  d <- getd(paste0("B", reference$p[i]))
  stopifnot(d$data_seed == reference$data_seed[i])
  actual <- vapply(d[fields], digest::digest, character(1), algo="sha256", serializeVersion=2L)
  expected <- unlist(reference[i, fields], use.names=TRUE)
  if (!identical(actual, expected)) {
    stop("Historical fingerprint mismatch in ", d$id, ": ", paste(fields[actual != expected], collapse=", "))
  }
}
hist <- data.frame(p=reference$p, data_seed=reference$data_seed,
  archived_matrix_and_parameters_identical=TRUE, previous_N_fit=150L, current_N_fit=120L,
  current_N_test=30L, X_sha256_R_v2=reference$X)
emit(hist, "historical_identity")

# These historical N=300 calibration results are inputs, not estimates from the current N=150 data.
cal <- read.csv(file.path(reference_dir, "archived_ABC_calibration.csv"))
stopifnot(identical(cal$family, c("A", "B", "C")), all(cal$data_seed == 3101L), all(cal$fit_seed == 700L))
if (normalizePath(out) != normalizePath(reference_dir)) emit(cal, "archived_ABC_calibration")
