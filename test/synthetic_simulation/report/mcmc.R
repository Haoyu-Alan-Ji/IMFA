# Rscript --vanilla report/mcmc.R <archive> [diagnostic plot directory]
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(1L, 2L))
root <- normalizePath(args[1])
library(posterior)
out <- file.path(root, "tables")
dir.create(out, showWarnings=FALSE)
write_plots <- length(args) == 2L
if (write_plots) {
  fig <- args[2L]
  dir.create(fig, recursive=TRUE, showWarnings=FALSE)
  stopifnot(dir.exists(fig))
}
files <- unlist(lapply(c("native","rs"),function(m) list.files(file.path(root,m,"fits"),pattern="[.]rds$",full.names=TRUE)))
keys <- c("G","loglik","active_rows","threshold","loading_energy","alpha","discount")
titles <- c("Occupied groups","Training log likelihood","Active rows (sum over groups)","Gate threshold","Loading energy","PYP strength","PYP discount")
reps <- c("B12","B60","B240")
methods <- c("Native","RS")
idx <- function(id,m,v)paste(id,m,v,sep="_")
states <- list(); times <- list(); diag1<-list(); diag2<-list(); pref<-list()
metrics <- function(x) {
  x<-as.matrix(x); ever<-all(is.finite(x))
  status<-if(!ever) "unavailable" else if(length(unique(as.numeric(x)))==1) "constant" else if(all(apply(x,2,function(v)length(unique(v))==1L))) "different constants across chains" else if(ncol(x)>1 && any(apply(x,2,function(v)length(unique(v))==1L))) "one chain constant" else "variable"
  vals <- rep(NA_real_,3)
  if(status %in% c("variable","one chain constant")){
    safe<-function(fn)tryCatch(suppressWarnings(as.numeric(fn(x))),error=function(e) NA_real_)
    vals<-c(if(ncol(x)>1) safe(posterior::rhat) else NA_real_, safe(posterior::ess_bulk),safe(posterior::ess_tail))
  }
  data.frame(status=status,Rhat=vals[1],ESS_bulk=vals[2],ESS_tail=vals[3])
}
for(path in files){
  x<-readRDS(path); id<-as.character(x$condition);m<-as.character(x$model);v<-as.character(x$variant)
  ctx<-data.frame(condition=id,model=m,variant=v,seed=x$seed)
  tt<-as.numeric(x$timing[c("init","burn","sampling","post","total")])
  times[[length(times)+1]]<-cbind(ctx,p=nrow(x$Sigma[[1]]),as.data.frame(as.list(setNames(tt,c("init","burn","sampling","post","total")))),peak_mb=as.numeric(x$peak_mb))
  s<-tt[3];stopifnot(nrow(x$traces)==200)
  for(k in keys){
    a<-metrics(x$traces[[k]]);diag1[[length(diag1)+1]]<-cbind(ctx,quantity=k,a,sec_bulk=s/a$ESS_bulk,sec_tail=s/a$ESS_tail)
  }
  if(id %in% reps && v %in% c("main","chain2"))states[[idx(id,m,v)]]<-list(tr=x$traces,psm=x$psm,seconds=s,seed=x$seed)
}
wr<-function(x,n)if(length(x))write.csv(do.call(rbind,x),file.path(out,paste0(n,".csv")),row.names=FALSE,na="")
wr(times,"timing");wr(diag1,"mcmc_single")
cols<-c("#096963","#bc592f"); growthcols<-c("#344856","#b95b2e","#137671")
starts<-function(id,m) lapply(c("main","chain2"),function(v)states[[idx(id,m,v)]])
for(id in reps){
  if(!all(sapply(methods,function(m)all(lengths(starts(id,m))>0))))next
  if (write_plots) {
    png(file.path(fig,paste0("trace_",id,".png")),1200,1470,res=125)
    par(mfrow=c(7,2),mar=c(2.25,4.3,2.15,.9),oma=c(1.25,.4,2.3,.2),mgp=c(1.9,.62,0),tcl=-.23,las=1,cex.axis=.80)
  }
  for(i in seq_along(keys)) for(m in methods){
    k<-keys[i]; label<-if(k=="loglik"){if(m=="Native") "Stored allocation log diagnostic" else "Complete-allocation log density"} else titles[i]; fs<-starts(id,m); x<-do.call(cbind,lapply(fs,function(f)f$tr[[k]]))
    n<-nrow(x);sec<-sum(vapply(fs,"[[",numeric(1),"seconds"))
    a<-metrics(x);diag2[[length(diag2)+1]]<-cbind(data.frame(condition=id,model=m,quantity=k,chains=2,draws_per_chain=n),a,sec_bulk=sec/a$ESS_bulk,sec_tail=sec/a$ESS_tail)
    for(j in c(40,80,120,160,200)){
      b<-metrics(x[seq_len(j),,drop=FALSE]);pref[[length(pref)+1]]<-cbind(data.frame(condition=id,model=m,quantity=k,draws_per_chain=j,retained=2*j),b)
    }
    if (!write_plots) next
    if(all(!is.finite(x))){plot.new();title(main=paste(m,label,sep=" | "),cex.main=.92);text(.5,.5,"No structural row gate",col="#627681",cex=.87);next}
    lim<-range(x,finite=TRUE); if(diff(lim)==0)lim<-lim+c(-.5,.5)
    matplot(seq_len(n),x,type="l",col=adjustcolor(cols,.83),lty=1:2,lwd=1,xlab="",ylab="",ylim=lim,axes=FALSE)
    axis(1);axis(2);box(col="#9aa8aa");title(main=paste(m,label,sep=" | "),cex.main=.92)
  }
  if (write_plots) {
    mtext(paste("Candidate B at p =",sub("B","",id),"  |  solid = primary, dashed = second chain"),outer=TRUE,side=3,font=2)
    mtext("Retained draw within chain",outer=TRUE,side=1); dev.off()
  }
}
wr(diag2,"mcmc_two_chain");wr(pref,"ess_prefix")
if(write_plots && length(pref)){
  gg<-do.call(rbind,pref);qs<-c("G","loglik","loading_energy")
  png(file.path(fig,"ess_growth.png"),1240,860,res=125)
  par(mfrow=c(2,3),mar=c(3.8,3.9,2.5,.6),oma=c(2.7,.6,2,0),mgp=c(2.25,.7,0),las=1)
  for(m in methods)for(id in reps){
    s<-gg[gg$condition==id & gg$model==m & gg$quantity %in% qs,]
    if(!nrow(s)){plot.new();next}
    plot(c(80,400),range(c(0,s$ESS_bulk),finite=TRUE),type="n",xlab="Total retained draws",ylab="Bulk ESS",main=paste(m,id))
    for(i in seq_along(qs)){z<-s[s$quantity==qs[i],];lines(z$retained,z$ESS_bulk,col=growthcols[i],lty=i,lwd=2);points(z$retained,z$ESS_bulk,pch=14+i,col=growthcols[i],cex=.7)}
  }
  par(xpd=NA);mtext("Bulk ESS across growing two-chain prefixes  |  unavailable series omitted",side=3,outer=TRUE,font=2)
  par(fig=c(0,1,0,.065),oma=c(0,0,0,0),mar=c(0,0,0,0),new=TRUE);plot.new()
  legend("center",legend=c("Occupied G","Chain log diagnostic","Loading energy"),col=growthcols,lty=1:3,lwd=2,horiz=TRUE,bty="n",cex=.86)
  dev.off()
}
if(write_plots && all(vapply(reps,function(id)all(lengths(lapply(methods,function(m)starts(id,m)[[1]]))>0),logical(1)))){
  png(file.path(fig,"psm.png"),1080,1100,res=125)
  par(mfrow=c(3,3),mar=c(1,1.25,2.05,.3),oma=c(.5,.6,1.6,.5),pty="s")
  pal<-colorRampPalette(c("#f3f5ef","#90c3b7","#0a524e"))(65)
  for(id in reps){d<-readRDS(file.path(root,"data",paste0(id,".rds")));z<-d$z[d$train];o<-order(z,seq_along(z))
    xs<-list(outer(z,z,"==")*1,starts(id,methods[1])[[1]]$psm,starts(id,methods[2])[[1]]$psm)
    for(j in 1:3){a<-xs[[j]][o,o];image(t(a[nrow(a):1,,drop=FALSE]),col=pal,zlim=c(0,1),axes=FALSE,useRaster=TRUE);box(col="#a0aca8");title(main=paste(id,c("Known partition","Native IMIFA","RS-IMIFA")[j],sep=" | "),cex.main=.95)}
  }
  mtext("Pairwise co-clustering  |  pale = 0, dark = 1",side=3,outer=TRUE,font=2);dev.off()
}
cat(length(files),"fits and",length(diag2),"two-chain quantities. posterior",as.character(packageVersion("posterior")),"\n")




