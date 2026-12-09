# Rscript --vanilla plot_truth.R <generator dir> <output PNG>
args <- commandArgs(TRUE)
source(file.path(args[1],"simfun_candidate.R"))
png(args[2L],width=1250,height=1150,res=130)
par(mfrow=c(3,3), pty="s", mar=c(1.4,1.7,2,0.5), oma=c(2.5,2,2.5,1))
colors <- colorRampPalette(c("#244c8a","#7eacd1","#ffffff","#eba78a","#a43728"))(129)
for (g in 1:3) for (family in c("A","B","C")) {
  d <- candidate_truth(family)
  B <- tcrossprod(d$Lambda[[g]])
  p <- nrow(B)
  image(seq_len(p),seq_len(p),t(B[p:1, ,drop=FALSE]),col=colors,zlim=c(-16,16),
        xlab="",ylab="",axes=FALSE,asp=1, xaxs="i",yaxs="i",
        xlim=c(.5,p+.5), ylim=c(.5,p+.5))
  axis(1,at=c(1,p),labels=c(1,p),tck=-.015,mgp=c(2,.37,0),cex.axis=.75)
  axis(2,at=c(1,p),labels=c(p,1),tck=-.015,mgp=c(2,.37,0),las=1,cex.axis=.75)
  box(col="#606060")
  if(g==1) title(switch(family,A="A  Shared",B="B  Partial",C="C  Disjoint"),line=.5,cex.main=1.14)
  if(family=="A") mtext(paste("Cluster",g),2,line=1.7)
}
mtext("True common-factor covariance",side=3,outer=TRUE,line=.3,font=2,cex=1.2)
mtext("Variable indices on both axes. Blue = negative, white = zero, red = positive. Common scale from -16 to 16.",side=1,outer=TRUE,line=.5,cex=.9)
dev.off()
