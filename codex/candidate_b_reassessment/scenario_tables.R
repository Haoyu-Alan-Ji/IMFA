# Rscript --vanilla scenario_tables.R <results directory>
args <- commandArgs(TRUE)
out <- args[1]
read <- function(name) read.csv(file.path(out,paste0(name,".csv")),check.names=FALSE)
chains <- read("chains"); sup <- read("rs_chain_support")
oracle <- subset(read("oracle_and_checksums"),split=="train")
register <- c("p","data_seed","fit_seed","hash")
fields <- c("ARI","G_mode","sizes","largest_fraction","giant_over_80pct","P_G3","first_half_PSM_RMS")
by_model <- function(method) {
  x <- chains[chains$method==method,c(register,fields)]
  names(x)[match(fields,names(x))] <- paste(method,fields,sep="_")
  x
}
paired <- merge(by_model("native"),by_model("rs"),by=register)
paired <- merge(paired,sup[,c(register,"matched_groups","missing","extra","penalized_macro_F1","penalized_micro_F1","union12_recalled","union_nuisance_FP")],by=register)
paired <- merge(paired,oracle[,c("p","data_seed","oracle_ARI","X_sha256")],by=c("p","data_seed"))
stopifnot(all(paired$hash==paired$X_sha256))
paired$native_range_Q <- pmin(ceiling(log(paired$p)),ceiling(log(150)))
paired$RS_K <- 8L
paired$N <- 150L
paired$noise <- paired$p-12L
paired <- paired[order(paired$p,paired$data_seed,paired$fit_seed),setdiff(names(paired),"X_sha256")]
write.csv(paired,file.path(out,"paired_model_results.csv"),row.names=FALSE)

# Draw the tested design points at their actual positions on a logarithmic dimension axis.
dims <- sort(unique(paired$p))
png(file.path(out,"ari_and_support.png"),width=1500,height=640,res=130)
layout(matrix(c(1,2,3,4,4,4),nrow=2,byrow=TRUE),heights=c(8,1))
par(mar=c(3.4,4.4,2.1,.8),oma=c(.3,.4,2.4,.4),mgp=c(2.2,.65,0),las=1)
cols <- c("#176A83","#C07421","#704994")
pairs <- data.frame(data_seed=c(3101,3101,3102),fit_seed=c(700,1700,700))
for(j in 1:3) {
  nm <- c("native_ARI","rs_ARI","penalized_macro_F1")[j]
  yname <- if(j==3L) "Penalized macro F1" else "Partition ARI"
  plot(range(dims),c(-.05,1.06),type="n",log="x",xaxt="n",xlab="Total dimension p",ylab=yname,
       main=c("Native IMIFA","Row-Sparse IMIFA","RS support recovery")[j],bty="l")
  axis(1,at=dims,labels=dims)
  abline(h=c(0,.25,.5,.75,1),col="#e2e6e8",lty=1)
  if(j<3L) {
    abline(h=unique(round(oracle$oracle_ARI,8)),lty=3,col="#76816B")
  }
  for(i in 1:3) {
    d <- paired[paired$data_seed==pairs$data_seed[i] & paired$fit_seed==pairs$fit_seed[i],]
    lines(d$p,d[[nm]],lty=i,col=cols[i],lwd=2)
    points(d$p,d[[nm]],pch=c(1,4,2)[i],col=cols[i],cex=1.2,lwd=1.5)
  }
}
mtext("Candidate B, 50 observations per cluster",side=3,outer=TRUE,line=.4,cex=1.24,font=2)
par(mar=c(0,0,0,0))
plot.new()
legend("center",legend=c("3101 / 700","3101 / 1700","3102 / 700","True-parameter ARI"),horiz=TRUE,
       lty=c(1,2,3,3),pch=c(1,4,2,NA),col=c(cols,"#76816B"),bty="n",inset=.005)
invisible(dev.off())
