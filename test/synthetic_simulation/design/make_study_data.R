# Rscript make_study_data.R <repo> <study> [core]
# No model fitting. The core subset can be generated first.
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(2L,3L))
repo<-args[1];study<-args[2]
source(file.path(repo,"test","synthetic_simulation","design","simfun_candidate.R"))
p_grid<-c(12L,20L,40L,60L,100L,120L,240L)
data_seed<-3101L;split_seed<-81703L
RNGkind("Mersenne-Twister","Inversion","Rejection")
N<-150L
set.seed(data_seed)
perm<-sample.int(N)
eta<-matrix(rnorm(N*2L),nrow=N)
noise<-matrix(rnorm(N*240L),nrow=N)
eta3<-cbind(eta,rnorm(N))
out<-file.path(study,"data");dir.create(out,showWarnings=FALSE,recursive=TRUE)
dir.create(file.path(study,"design"),showWarnings=FALSE,recursive=TRUE)
jacobian_check<-function(L) {
  # Rank of parameter-to-covariance differential on active variables, before rotation fixing.
  L<-L[rowSums(L^2)>0,,drop=FALSE];p<-nrow(L);q<-ncol(L)
  mask<-lower.tri(diag(p),diag=TRUE);J<-matrix(0,sum(mask),p*q+p)
  for(j in seq_len(q))for(i in seq_len(p)){
    e<-matrix(0,p,q);e[i,j]<-1;J[,(j-1)*p+i]<-(tcrossprod(e,L)+tcrossprod(L,e))[mask]
  }
  for(i in seq_len(p)){a<-matrix(0,p,p);a[i,i]<-1;J[,p*q+i]<-a[mask]}
  vals<-svd(J,nu=0,nv=0)$d;target<-p*q+p-q*(q-1)/2
  c(p_active=p,q=q,jacobian_rank=sum(vals>max(vals)*1e-8),target_rank=target,smallest_nonzero_singular=vals[target],residual_df=sum(mask)-target)
}
make_one<-function(id,family="B",p=12L,r=1,noise_var=1,ng=c(50L,50L,50L),hetero=FALSE){
  p0<-switch(family,A=6L,B=12L,C=18L);truth<-candidate_truth(family,n_noise=p-p0)
  L<-truth$Lambda; supp<-truth$gamma_true>0
  common<-rowSums(supp)==3L
  private<-supp & (rowSums(supp)==1L)
  if(hetero){
    # Keep first two coordinates close to the calibrated third plane. Add fixed,
    # unequal third coordinates and small directional offsets to avoid symmetry.
    active<-which(supp[,3])
    z<-L[[3]][active,,drop=FALSE]/4
    z[,1]<-z[,1]+c(.16,-.11,.07,-.13,.09,-.18)
    z[,2]<-z[,2]+c(-.08,.16,.12,.07,-.15,.10)
    z<-cbind(z,c(.66,-.84,.72,-.60,.91,-.69))
    L3<-matrix(0,p,3);L3[active,]<-4*z/sqrt(rowSums(z^2));L[[3]]<-L3
    L1<-matrix(0,p,1);L1[supp[,1],1]<-4*(-1)^(0:5);L[[1]]<-L1
    for(j in 1:3) {h<-jacobian_check(L[[j]]);stopifnot(h["jacobian_rank"]==h["target_rank"])}
  }
  if(r!=1)for(g in 1:3)L[[g]][private[,g],]<-L[[g]][private[,g],,drop=FALSE]*sqrt(r)
  q<-as.integer(vapply(L,ncol,integer(1)))
  psi<-rep(list(rep(noise_var,p)),3);mu<-rep(list(rep(0,p)),3)
  Sigma<-lapply(seq_along(L),function(g)tcrossprod(L[[g]])+diag(psi[[g]],p))
  z0<-rep(seq_len(3L),times=ng)
  X<-sqrt(noise_var)*noise[,seq_len(p),drop=FALSE]
  for(g in seq_len(3L)){
    rows<-which(z0==g);X[rows,]<-X[rows,,drop=FALSE]+eta3[rows,seq_len(q[g]),drop=FALSE]%*%t(L[[g]])
  }
  X<-X[perm,,drop=FALSE];colnames(X)<-paste0("V",seq_len(p));z<-z0[perm]
  set.seed(split_seed)
  train<-sort(as.integer(unlist(lapply(seq_len(3L),function(g){i<-which(z==g);sample(i,size=4*length(i)/5)}))))
  test<-setdiff(seq_len(N),train)
  stopifnot(identical(as.integer(table(z[train])),as.integer(ng*.8)),length(test)==30,
    identical(as.integer(table(z[test])),as.integer(ng*.2)),all(vapply(Sigma,function(s)min(eigen(s,symmetric=TRUE,only.values=TRUE)$values)>0,logical(1))),
    all(vapply(1:3,function(g) abs(sum(L[[g]]^2)-(if(family=="B")48*(1+r)else 96))<1e-8,logical(1))))
  dat<-list(id=id,family=family,N=N,p=as.integer(p),G=3L,q=q,z=z,X=X,train=train,test=test,L=L,Sigma=Sigma,psi=psi,mu=mu,
    support=supp,common=common,private=private,global_noise=rowSums(supp)==0L,other_cluster_only=!supp & rowSums(supp)>0L,
    weights=as.numeric(ng)/N,n_per_group=ng,private_energy_multiplier=r,psi_multiplier=noise_var,heterogeneous_q=hetero,
    data_seed=data_seed,split_seed=split_seed)
  if(!hetero && r==1 && noise_var==1 && all(ng==50)){
    hist<-candidate_sample(family,data_seed,n_per_group=50L,n_noise=p-p0)
    stopifnot(identical(X,hist$X),identical(z,hist$z_true))
  }
  dst<-file.path(out,paste0(id,".rds"))
  if(file.exists(dst)){stopifnot(identical(readRDS(dst),dat))}else{
    saveRDS(dat,paste0(dst,".part"),version=2);stopifnot(file.rename(paste0(dst,".part"),dst))
  }
  invisible(dat)
}
for(p in p_grid) make_one(paste0("B",p),p=p)
make_one("A","A",6L);make_one("C","C",18L)
if(length(args)==3L && args[3]=="core")quit(status=0)
make_one("private075",r=.75);make_one("private050",r=.5);make_one("private025",r=.25)
make_one("snr2",noise_var=2); make_one("snr4",noise_var=4)
make_one("imb75",ng=c(75L,50L,25L));make_one("imb100",ng=c(100L,40L,10L))
make_one("hetero",hetero=TRUE);make_one("composite",p=240L,r=.5,noise_var=2,ng=c(75L,50L,25L),hetero=TRUE)

