# Export scientific figures from the saved Olive fits. No refitting.
out<-normalizePath(commandArgs(TRUE)[1])
cols<-grDevices::colorRampPalette(c("#F4F5EE","#CBE6DA","#69AFA9","#317983","#17494F"))(101)
panel<-function(tag,title){
  h<-readRDS(file.path(out,paste0(tag,".rds")));A<-h$pip;N<-tabulate(h$z,nbins=ncol(A));G<-ncol(A)
  par(mar=c(3.4,6.3,3.4,.6),family="sans",xaxs="i",yaxs="i")
  plot.new();plot.window(xlim=c(.5,G+.5),ylim=c(.5,8.5))
  for(j in seq_len(G))for(i in seq_len(8L)){
    y<-9L-i;v<-A[i,j]
    rect(j-.49,y-.49,j+.49,y+.49,col=cols[1L+round(v*100)],border=NA)
    text(j,y,as.character(round(100*v)),col=if(v>=.62)"white" else "#203E42",font=if(v>=.5)2L else 1L,cex=.96)
  }
  axis(2,at=8:1,labels=rownames(A),las=1,tick=FALSE,line=0,cex.axis=.94,hadj=1)
  for(j in seq_len(G))axis(1,at=j,labels=paste0("C",j,"\n",N[j]),tick=FALSE,cex.axis=.94,line=0)
  title(title,adj=0,line=1.25,cex.main=1.18)
}
legend_panel<-function(){
  par(mar=c(.1,1,.1,1),family="sans");plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  for(i in 0:100)rect(.10+i*.0035,.38,.10+(i+1)*.0035,.68,col=cols[i+1],border=NA)
  text(.10,.13,"0%",cex=.90); text(.277,.13,"50%",cex=.90); text(.4535,.13,"100%",cex=.90)
  text(.48,.55,"Bold: PIP >= 50%     |     Under each cluster: sample size",adj=0,cex=.90)
}
draw<-function(path,n,width,height){
  png(file.path(out,path),width=width,height=height,res=160,bg="white")
  if(n==3)layout(matrix(1:4,ncol=1),heights=c(1,1,1,.20)) else layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,.24))
}
main<-c("RS_IMIFA","RS_MIFA9","RS_MIFA3")
if(all(file.exists(file.path(out,paste0(main,".rds"))))){
 draw("olive_pip.png",3,1650,1790)
 panel(main[1],"RS-IMIFA  |  learned PYP")
 panel(main[2],"RS-MIFA  |  nine candidate components")
 panel(main[3],"RS-MIFA  |  controlled three-component analysis")
 legend_panel();dev.off()
}
fixed<-c("fixed_025_0","fixed_05_0","fixed_025_01","fixed_05_01")
if(all(file.exists(file.path(out,paste0(fixed,".rds"))))){
 draw("olive_fixed_pip.png",4,2050,1190)
 for(j in 1:4)panel(fixed[j],paste0("RS-IMIFA  |  fixed a = ",c("0.25","0.50","0.25","0.50")[j],", d = ",c("0","0","0.10","0.10")[j]))
 legend_panel();dev.off()
}



