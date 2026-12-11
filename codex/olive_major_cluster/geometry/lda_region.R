# Paired, equal-prior LDA. All scaling, covariance fitting and variable screening are performed on training folds.
predict_lda <- function(X,y,test,lambda=1e-4) {
  tr <- setdiff(seq_len(nrow(X)),test)
  train <- X[tr,,drop=FALSE]
  sd0 <- apply(train,2,sd)
  active <- sd0>1e-10
  center <- colMeans(train)[active]; sc <- sd0[active]
  transform <- function(xx) sweep(sweep(xx[,active,drop=FALSE],2,center),2,sc,"/")
  u<-transform(train); v<-transform(X[test,,drop=FALSE])
  yy<-y[tr]; mu0<-colMeans(u[yy==0,,drop=FALSE]); mu1<-colMeans(u[yy==1,,drop=FALSE])
  u[yy==0,]<-sweep(u[yy==0,,drop=FALSE],2,mu0);u[yy==1,]<-sweep(u[yy==1,,drop=FALSE],2,mu1)
  S<-crossprod(u)/(length(yy)-2); diag(S)<-diag(S)+lambda
  as.integer(drop(sweep(v,2,(mu0+mu1)/2)%*%solve(S,mu1-mu0))>0)
}
wilson <- function(success,total,level=.95){
  a<-qnorm((1+level)/2);p<-success/total
  (p+a*a/(2*total)+c(-1,1)*a*sqrt(p*(1-p)/total+a*a/(4*total^2)))/(1+a*a/total)
}
classify_pair <- function(X,regions,a,b,replications=20L,seed=20261209L) {
  ix<-which(regions %in% c(a,b)); X<-X[ix,,drop=FALSE]; y<-as.integer(regions[ix]==b)
  oof<-vapply(seq_along(y),function(i)predict_lda(X,y,i),integer(1))
  correct<-oof==y
  recall<-function(grp) mean(correct[y==grp])
  bounds0<-wilson(sum(correct[y==0]),sum(y==0),.975); bounds1<-wilson(sum(correct[y==1]),sum(y==1),.975)
  balanced<-(bounds0+bounds1)/2
  repeated<-data.frame()
  set.seed(seed)
  for(r in seq_len(replications)) {
    folds<-integer(length(ix))
    for(k in 0:1){ ids<-which(y==k);folds[ids]<-sample(rep(1:5,length.out=length(ids))) }
    zhat<-integer(length(y));for(f in 1:5) { te<-which(folds==f); zhat[te]<-predict_lda(X,y,te) }
    hit<-zhat==y
    repeated<-rbind(repeated,data.frame(repeat_id=r,accuracy=mean(hit),balanced_accuracy=(mean(hit[y==0])+mean(hit[y==1]))/2))
  }
  ci<-wilson(sum(correct),length(y))
  stats<-data.frame(n_a=sum(y==0),n_b=sum(y==1),correct_a=sum(correct[y==0]),correct_b=sum(correct[y==1]),
    accuracy_LOO=mean(correct),accuracy_score_lower=ci[1],accuracy_score_upper=ci[2],recall_a=recall(0),recall_b=recall(1),
    balanced_LOO=mean(c(recall(0),recall(1))),BA_score_lower=balanced[1],BA_score_upper=balanced[2],
    fivefold_repeats=replications,fivefold_BA_mean=mean(repeated$balanced_accuracy),
    fivefold_BA_p05=unname(quantile(repeated$balanced_accuracy,.05)),fivefold_BA_p95=unname(quantile(repeated$balanced_accuracy,.95)))
  list(stats=stats,prediction=data.frame(relative_index=ix,truth=regions[ix],prediction=ifelse(oof==1,b,a)),repeats=repeated)
}

