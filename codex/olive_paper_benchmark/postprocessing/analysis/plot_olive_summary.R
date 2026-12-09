# Rscript plot_olive_summary.R <olive_paper_benchmark dir> <output PNG>
args <- commandArgs(TRUE)
bench <- args[1]
pips <- read.csv(file.path(bench,"rs_k6","rs_PIP.csv"))
regions <- read.csv(file.path(bench,"rs_k6","rs_region.csv"),check.names=FALSE)
counts <- as.matrix(regions[,-1L])
groups <- seq_len(ncol(counts))
cuts <- seq(.5,.9,by=.1)
support_counts <- vapply(cuts,function(t) {
    vapply(groups,function(g) sum(pips$cluster==g & pips$PIP>=t),integer(1))
},integer(length(groups)))
frac <- counts/rowSums(counts)
png(args[2],width=1600,height=890,res=140,bg="white")
layout(matrix(c(1,2),nrow=1),widths=c(.85,1.4))
par(oma=c(3.5,0,1.5,0),family="sans",xaxs="i",yaxs="i")
panel <- function(x,color,numbers,rows,cols,title,xlabel,mar,white_cut) {
    par(mar=mar)
    nr <- nrow(x); nc <- ncol(x)
    plot.new(); plot.window(c(.5,nc+.5),c(.5,nr+.5))
    for (i in seq_len(nr)) for (j in seq_len(nc)) {
        val <- x[i,j]
        rect(j-.5,nr-i+.5,j+.5,nr-i+1.5,col=color[1+round(val*(length(color)-1))],border="white",lwd=1.4)
        if (numbers[i,j]!="") text(j,nr-i+1,numbers[i,j],col=if(val>white_cut) "white" else "#122938",cex=.86)
    }
    axis(1,seq_len(nc),cols,tick=FALSE,line=-.45,cex.axis=.78)
    axis(2,rev(seq_len(nr)),rows,tick=FALSE,las=1,line=-.4,cex.axis=.81)
    title(main=title,cex.main=1,adj=0,line=1.2)
    mtext(xlabel,side=1,line=1.75,cex=.8)
}
reg_labels <- regions[[1]]
samples <- colSums(counts)
blue <- grDevices::colorRampPalette(c("#f3f7f8","#c6dee4","#46889d","#174e66"))(101)
teal <- grDevices::colorRampPalette(c("#f5f8f6","#bad8cd","#389878","#165840"))(101)
panel(support_counts/8,teal,format(support_counts),
      sprintf("C%d (%d)",groups,samples),sprintf("%.1f",cuts),
      "Loading support","Posterior inclusion probability cutoff",c(3.6,5.2,2.5,.5),.58)
nums <- matrix(ifelse(counts>0, as.character(counts),""),nrow=nrow(counts))
panel(frac,blue,nums,reg_labels,paste0("C",groups),
      "Region membership","Original RS component",c(3.6,7.3,2.5,.6),.55)
mtext("Left: number of supported fatty acids (of eight); cluster sizes in parentheses.",side=1,outer=TRUE,line=.8,adj=.03,cex=.76)
mtext("Right: entries count oils; colour is the fraction of each geographic region.",side=1,outer=TRUE,line=1.95,adj=.03,cex=.76)
dev.off()
