# Rscript --vanilla prior_implications.R <output dir>
a<-commandArgs(TRUE);o<-normalizePath(a[1])
gate<-data.frame(variant=c("gate_dense","main","gate_sparse"),gate_mean=c(.8,1.28,1.8),gate_sd=.5)
gate$prior_row_probability<-pnorm(-gate$gate_mean/sqrt(1+gate$gate_sd^2))
write.csv(gate,file.path(o,"gate_prior_tbl.csv"),row.names=FALSE)
p<-12L
pr<-do.call(rbind,lapply(seq_len(nrow(gate)),function(i) do.call(rbind,lapply(0:p,function(k){
  m<-gate$gate_mean[i];s<-gate$gate_sd[i]
  pc<-integrate(function(t)dbinom(k,p,pnorm(-t))*dnorm(t,m,s),lower=-Inf,upper=Inf,rel.tol=1e-11)$value
  data.frame(variant=gate$variant[i],p=p,number_active=k,active_fraction=k/p,prior_probability=pc)
}))))
stopifnot(max(abs(tapply(pr$prior_probability,pr$variant,sum)-1))<1e-10)
write.csv(pr,file.path(o,"gate_prior_active_fraction_distribution.csv"),row.names=FALSE)
mgp<-data.frame(variant=c("mgp_weak","main","mgp_strong"),shape=c(2.1,3.1,4.1),rate=1)
# E(1/delta | delta>1), conditional on all other shrinkage multipliers.
mgp$expected_slab_variance_ratio_next_over_current<-with(mgp,rate/(shape-1)*pgamma(1,shape-1,rate=rate,lower.tail=FALSE)/pgamma(1,shape,rate=rate,lower.tail=FALSE))
write.csv(mgp,file.path(o,"mgp_prior_tbl.csv"),row.names=FALSE)
psi<-data.frame(variant=c("psi_diffuse","main","psi_concentrated"),a=c(8,20,40),B=c(14,38,78),r=2)
psi$mean<-with(psi,B/(r*(a-1)));psi$sd<-with(psi,sqrt(B*(a+B-1)/(r^2*(a-2)*(a-1)^2)))
for(pp in c(.025,.5,.975)){
 psi[[paste0("q",pp)]]<-with(psi,{u<-qbeta(pp,B,a);u/(1-u)/r})
}
write.csv(psi,file.path(o,"uniqueness_prior_tbl.csv"),row.names=FALSE)
