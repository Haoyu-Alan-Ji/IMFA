# Exact conditional distribution of occupied clusters for an untruncated
# Pitman-Yor exchangeable partition. A deterministic Gaussian quadrature
# integrates the Gamma(shape=2,rate=4) and independent Uniform(0,1) hyperpriors.
args <- commandArgs(TRUE)
out <- normalizePath(args[1],mustWork=TRUE)
sizes <- c(150L,572L)
one <- function(a,d) {
  P <- 1
  ans <- list()
  for(n in 1:(max(sizes)-1L)) {
    new_prob <- (a+d*seq_len(n))/(a+n)
    P <- c(P*(1-new_prob),0)+c(0,P*new_prob)
    if((n+1L) %in% sizes) {
      N <- n+1L; k <- seq_len(N); r <- 1:3
      Em <- exp(lchoose(N,r)+lgamma(r-d)-lgamma(1-d)+lgamma(a+d+N-r)-lgamma(a+d)+lgamma(a+1)-lgamma(a+N))
      m <- sum(k*P)
      direct_mean <- if(d==0) sum(a/(a+seq_len(N)-1)) else
        a/d*expm1(lgamma(a+d+N)-lgamma(a+d)-lgamma(a+N)+lgamma(a))
      stopifnot(abs(sum(P)-1)<1e-10,abs(direct_mean-m)<1e-6)
      if(d %in% c(0,.1) && a %in% c(.25,.5)) {
        r_all <- seq_len(N)
        Em_all <- exp(lchoose(N,r_all)+lgamma(r_all-d)-lgamma(1-d)+
                     lgamma(a+d+N-r_all)-lgamma(a+d)+lgamma(a+1)-lgamma(a+N))
        stopifnot(abs(sum(Em_all)-m)<1e-8,abs(sum(r_all*Em_all)-N)<1e-7)
        if(d==0) {
          b <- a/(a+seq_len(N)-1)
          stopifnot(abs(sum((k-m)^2*P)-sum(b*(1-b)))<1e-8)
        }
      }
      ans[[as.character(N)]] <- c(P,Em)
    }
  }
  ans
}
# Golub-Welsch; weights sum to one under each probability law.
quad <- function(n,distribution) {
  i <- seq_len(n); o <- seq_len(n-1L)
  if(distribution=="gamma2") {diagj <- 2*i
    off <- sqrt(o*(o+1))
  } else {diagj <- rep(0,n);off <- o/sqrt(4*o^2-1)}
  J <- diag(diagj); J[cbind(o,o+1L)] <- J[cbind(o+1L,o)] <- off
  x <- eigen(J,symmetric=TRUE)
  vals <- if(distribution=="gamma2") x$values/4 else (1+x$values)/2
  list(x=vals,w=x$vectors[1,]^2)
}
integrate_panel <- function(na,nd) {
 A<-quad(na,"gamma2");D<-quad(nd,"uniform")
 ans<-lapply(sizes,function(n) numeric(n+3));names(ans)<-sizes
 for(i in seq_along(A$x)) for(j in seq_along(D$x)) {
  w<-A$w[i]*D$w[j];if(w<1e-16) next
  sample<-one(A$x[i],D$x[j])
  for (k in seq_along(ans)) ans[[k]] <- ans[[k]]+w*sample[[k]]
 }
 ans
}
write_panel <- function(panel,tag) {
 list_out <- list();pmf <- list()
 for(N in sizes) {
  v <- panel[[as.character(N)]]; k <- seq_len(N); P <- v[k]; E <- sum(k*P); M <- v[N+1:3]
  list_out[[as.character(N)]] <- data.frame(setting=tag,N=N,E_G=E,Var_G=sum((k-E)^2*P),
      P_G1=P[1],P_G2=P[2],P_G3=P[3],P_G4=P[4],P_G5=P[5],P_G_3_to_5=sum(P[3:5]),P_G_gt5=sum(P[-(1:5)]),
      P_G_gt80=sum(P[k>80]),E_singletons=M[1],E_doubletons=M[2],E_tripletons=M[3],E_size_le3=sum(M),
      E_observations_in_tiny=sum(1:3*M))
  pmf[[as.character(N)]]<-data.frame(setting=tag,N=N,G=k,probability=P)
 }
 list(S=do.call(rbind,list_out),P=do.call(rbind,pmf))
}
settings<-list(a025_d0=c(.25,0),a050_d0=c(.5,0),a025_d010=c(.25,.1),a050_d010=c(.5,.1))
fixed<-lapply(names(settings),function(tag){v<-settings[[tag]];write_panel(one(v[1],v[2]),tag)})
lo<-integrate_panel(20,64)
hi<-integrate_panel(32,128)
qc <- do.call(rbind,lapply(seq_along(hi),function(i) {
 N<-sizes[i];k<-seq_len(N)
 A<-lo[[i]][k];B<-hi[[i]][k]
 data.frame(N=N,low_gamma_nodes=20,low_discount_nodes=64,high_gamma_nodes=32,high_discount_nodes=128,
    sum_prob_high=sum(B),mean_diff=sum(k*(B-A)),variance_diff=sum((k-sum(k*B))^2*B)-sum((k-sum(k*A))^2*A),
    maxPMFdiff=max(abs(B-A)),maxSmallClusterExpDiff=max(abs(lo[[i]][N+1:3]-hi[[i]][N+1:3])),
    maxP1_to_5diff=max(abs(A[1:5]-B[1:5])))
}))
all<-c(fixed,list(write_panel(hi,"learned_Gamma2rate4_Beta11")))
write.csv(do.call(rbind,lapply(all,"[[","S")),file.path(out,"prior_summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(all,"[[","P")),file.path(out,"prior_pmf.csv"),row.names=FALSE)
write.csv(qc,file.path(out,"prior_quadrature_check.csv"),row.names=FALSE)
print(do.call(rbind,lapply(all,"[[","S"))[,c("setting","N","E_G","Var_G","P_G3","E_singletons","E_size_le3")]);print(qc)
