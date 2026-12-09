# Rscript score_saved_draws.R <numeric-only predictive input> <output directory>
# Exact univariate posterior predictives; joint sensitivity uses fixed posterior-mean correlations.
a<-commandArgs(TRUE); source(file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]))),"predictive_functions.R"))
d<-readRDS(a[1]); out<-normalizePath(a[2L])
X<-d$X; z<-d$z; N<-nrow(X); P<-ncol(X); B<-length(d$keep); G<-length(d$Sigma); micro<-8:9
batch <- ceiling(d$keep/500)
subsets <- c(list(all=seq_len(B)), setNames(split(seq_len(B),batch),paste0("chronological_",sort(unique(batch)))),
             list(half1=which(d$keep<=d$all_retained/2),half2=which(d$keep>d$all_retained/2)))
logaverage <- function(y){ mx<-max(y); mx+log(mean(exp(y-mx))) }
byrow <- function(mat) apply(mat,1,logaverage)
Lc <- array(0,c(N,B,G)); univ<-list(); parent_scores<-list()
R <- lapply(d$Sigma,cov2cor)
for(g in seq_len(G)) {
    mu <- t(d$mu[,g,]); v <- t(d$variance[,g,]); sd<-sqrt(v)
    Rinvhalf <- backsolve(chol(R[[g]]),diag(P))
    common <- -rowSums(log(sd))-sum(log(diag(chol(R[[g]])))) - P/2*log(2*pi)
    for(i in seq_len(N)) {
        D<-sweep(-mu,2,X[i,],"+") / sd
        Y <- D %*% Rinvhalf
        Lc[i,,g] <- common - rowSums(Y^2)/2
        if(z[i]%in%micro) {
            single <- -0.5*(log(2*pi*v)+D^2)
            li <- apply(single,2,logaverage)
            univ[[paste(i,g)]] <- data.frame(micro=z[i],row=i,alternative=g,
                  fatty_acid=colnames(X),exact_univariate_log_predictive=li)
        }
    }
}
u<-do.call(rbind,univ)
emit<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE,na="")
emit(u,"exact_univariate_predictives.csv")
for(g in micro) for(h in seq_len(G)) {
    ix<-which(z==g); comp <- u[u$micro==g & u$alternative==h,]
    bysample <- tapply(comp$exact_univariate_log_predictive,comp$row,sum)
    pp <- vapply(ix,function(i)logaverage(Lc[i,,h]),numeric(1))
    weighted <- vapply(ix,function(i)logaverage(Lc[i,,h]+log(d$weights[,h])),numeric(1))
    parent_scores[[paste(g,h)]]<-data.frame(micro=g,alternative=h,own=g==h,
      correlation_fixed_log_posterior_predictive=mean(pp),joint_with_occupied_weight=mean(weighted),
      exact_marginal_composite_logscore=mean(bysample))
}
scores<-do.call(rbind,parent_scores); emit(scores,"saved_draw_parent_scores.csv")
results<-pt<-contrast<-list()
for(g in micro) for(h in 1:7) {
    I<-which(z %in% c(g,h)); gg<-which(z[I]==g); hh<-which(z[I]==h)
    w<-d$weights[,g]/(d$weights[,g]+d$weights[,h])
    sep<-matrix(0,length(I),B); merge<-sep
    for(b in seq_len(B)) {
       sv<-sqrt(d$variance[,g,b]); sw<-sqrt(d$variance[,h,b])
       Sg<-R[[g]]*tcrossprod(sv); Sh<-R[[h]]*tcrossprod(sw)
       m<-mergepars(d$mu[,g,b],d$mu[,h,b],Sg,Sh,w[b])
       merge[,b]<-logN(X[I,,drop=FALSE],m$mu,m$S)
       sep[,b]<-logadd(log(w[b])+Lc[I,b,g],log1p(-w[b])+Lc[I,b,h])
    }
    for(bn in names(subsets)) {
        b<-subsets[[bn]]
        if(!length(b))next
        lp<-byrow(sep[,b,drop=FALSE]); lm<-byrow(merge[,b,drop=FALSE]); delta<-lm-lp
        results[[paste(g,h,bn)]]<-data.frame(micro=g,parent=h,block=bn,draws=length(b),
             first_retained=d$keep[b[1L]],last_retained=tail(d$keep[b],1L),
             ell_separate=sum(lp),ell_merged=sum(lm),gain=sum(delta),
             gain_micro=sum(delta[gg]),gain_parent=sum(delta[hh]),
             mean_gain_per_micro=mean(delta[gg]),mean_gain_per_parent=mean(delta[hh]))
        if(bn=="all"){
            pt[[paste(g,h)]]<-data.frame(micro=g,parent=h,row=I,role=ifelse(z[I]==g,"micro","parent"),
               separate_log_predictive=lp,merged_log_predictive=lm,gain=delta)
        }
    }
}
gain<-do.call(rbind,results)
emit(gain,"saved_draw_merge_gains.csv")
emit(do.call(rbind,pt),"saved_draw_pointwise.csv")
print(scores[scores$alternative%in%c(5:9),],row.names=FALSE)
print(gain[gain$block=="all",c("micro","parent","gain","gain_micro","gain_parent")], row.names=FALSE)
