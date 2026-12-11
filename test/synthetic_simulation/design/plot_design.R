# Rscript plot_design.R <study>
study<-commandArgs(TRUE)[1]; design<-file.path(study,"design")
getdata<-function(id)readRDS(file.path(study,"data",paste0(id,".rds")))
ink<-"#193041";subtle<-"#405668";pale<-"#E5EBEE";blue<-"#235F8D";red<-"#A43D24"
group_col<-c("#086E72","#3C6097","#AD5936")
grad<-colorRampPalette(c(blue,"#ACCADD","#FCFCFA","#EDB89E",red))(201)
mapval<-function(x,maxv)grad[as.integer(round(100*x/maxv))+101]
open_plot<-function(name,w=1640,h=900){png(file.path(design,name),width=w,height=h,res=140,bg="white");par(family="sans",col=ink,fg=ink)}
newplot<-function(xlim,ylim,asp=NA){plot.new();plot.window(xlim=xlim,ylim=ylim,asp=asp,xaxs="i",yaxs="i")}
heading<-function(t,sub){mtext(t,side=3,outer=TRUE,line=2.9,font=2,cex=1.70,adj=0,col=ink)
 mtext(sub,side=3,outer=TRUE,line=.95,cex=.94,adj=0,col=subtle)}
color_bar<-function(scale,label){
 par(mar=c(.25,0,1,0));newplot(c(0,100),c(0,1.8))
 for(i in seq_along(grad))rect(34+(i-1)*32/201,.95,34+i*32/201,1.22,col=grad[i],border=NA)
 rect(34,.95,66,1.22,border="#9EADB5");text(c(34,50,66),.62,c(-scale,0,scale),cex=.82)
 text(30,1.07,label,adj=1,cex=.86,col=subtle)
}
open_plot("truth_support_ABC.png",1596,952)
par(oma=c(1.4,1.4,6,1)); layout(matrix(1:3,3,1),heights=rep(1,3))
for(k in 1:3){
 id<-c("A","B12","C")[k]; dat<-getdata(id);p<-dat$p
 par(mar=c(if(k==3)2 else .65,9.5,1.8,2))
 newplot(c(.45,18.6),c(.35,3.6))
 for(g in 1:3){y<-4-g
   for(j in 1:p)rect(j-.45,y-.42,j+.45,y+.42,col=if(dat$support[j,g])group_col[g] else "#F2F4F4",border=NA)
   text(.37,y,paste0("Cluster ",g),adj=1,xpd=NA,cex=.9)
 }
 if(k==3){axis(1,at=1:18,labels=paste0("V",1:18),col=NA,tick=FALSE,cex.axis=.88,line=-.4)}
 title(c("A   Shared support  -  p = 6","B   Partial overlap  -  p = 12","C   Disjoint support  -  p = 18")[k],adj=0,line=.30,cex.main=1.16)
}
heading("Where cluster-specific loadings can be nonzero","Filled squares mark active rows. Every component has six active variables. Panel width follows the calibrated design.")
dev.off()
dat<-getdata("B12")
open_plot("truth_B_loadings.png",1652,960)
layout(rbind(1:3,c(4,4,4)),heights=c(6.5,.85));par(oma=c(.8,1.9,6,1.2))
for(g in 1:3){
 par(mar=c(.4,2.9,2,1));newplot(c(.17,2.63),c(.4,12.65))
 for(j in 1:12){y<-13-j
  rect(.22,y-.45,.36,y+.45,col=if(dat$common[j])"#6D7D85" else if(dat$private[j,g])group_col[g] else "#E1E6E8",border=NA)
  for(k in 1:2){v<-dat$L[[g]][j,k];rect(k-.46,y-.46,k+.46,y+.46,col=mapval(v,4),border="#D6DEE1",lwd=.7)
     if(abs(v)>1e-9)text(k,y,format(round(v,2),trim=TRUE),cex=.79,col=if(abs(v)>2.55)"white" else ink)}
  if(g==1)text(.125,y,paste0("V",j),adj=1,xpd=NA,cex=.8)
 }
 title(paste("Cluster",g),adj=0,cex.main=1.15,line=.6);text(1:2,12.6,c("Factor 1","Factor 2"),xpd=NA,cex=.81)
}
color_bar(4,"True loading")
heading("Candidate B  |  True loading matrices","Side strips identify common rows (slate), the cluster's private rows (colour) and inactive rows (light grey).")
dev.off()
open_plot("truth_B_covariance.png",1764,835)
layout(rbind(1:3,c(4,4,4)),heights=c(5,.75));par(oma=c(.55,1.3,5.7,1.3))
for(g in 1:3){
 par(mar=c(2.3,2.2,2,1));newplot(c(.4,12.6),c(.4,12.6),1)
 A<-dat$Sigma[[g]]
 for(i in 1:12)for(j in 1:12){v<-A[i,j];rect(j-.5,13-i-.5,j+.5,13-i+.5,col=mapval(v,17),border="#E3E6E6",lwd=.2)}
 for(b in c(3,6,9)){abline(v=b+.5,h=12.5-b,col="#788C98",lwd=1)}
 axis(1,1:12,labels=1:12,tick=FALSE,col=NA,line=-.35,cex.axis=.69)
 axis(2,12:1,labels=1:12,tick=FALSE,col=NA,line=-.35,las=1,cex.axis=.69)
 title(paste("Cluster",g),adj=0,line=.6,cex.main=1.15)
}
color_bar(17,"True covariance")
heading("Candidate B  |  True marginal covariance","Original variable order. Lines separate the common three rows from each private triplet. All residual variances equal one.")
dev.off()



