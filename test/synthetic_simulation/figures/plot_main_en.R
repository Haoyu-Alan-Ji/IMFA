# Rscript --vanilla plot_main_en.R <synthetic archive> <output directory>
# Draw the six design and sensitivity figures in the synthetic simulation report.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
}
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
archive <- normalizePath(args[1],mustWork=TRUE)
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(out))
library(grid)
if (.Platform$OS.type=="windows") {
  grDevices::windowsFonts(en=grDevices::windowsFont("Segoe UI"))
  font <- "en"
} else {
  font <- "sans"
}
ink <- "#1A3442"; muted <- "#526B77"; gridcol <- "#DCE5E8"
native <- "#AF552C"; rs <- "#00767B"; selection <- "#6950A1"; neutral <- "#5E7584"
gp <- function(...) gpar(...)
txt <- function(x,y,s,sz=12,col=ink,bold=FALSE,adj="left",rot=0) {
  grid.text(s,x=x,y=y,just=adj,rot=rot, gp=gp(fontfamily=font,fontsize=sz,
     fontface=if(bold)"bold"else"plain",col=col))
}
line <- function(x,y,col=gridcol,lwd=1,lty=1) {
  grid.lines(x,y,gp=gp(col=col,lwd=lwd,lty=lty,lineend="round"))
}
rect <- function(x0,y0,x1,y1,fill,border=NA,lwd=1) {
  grid.rect(x=(x0+x1)/2,y=(y0+y1)/2,width=x1-x0,height=y1-y0,
    gp=gp(fill=fill,col=border,lwd=lwd))
}
mark <- function(x,y,color,shape=16,size=2.5) {
  grid.points(x,y,default.units="npc",pch=shape,size=unit(size,"mm"),
    gp=gp(col=color,fill=if(shape==24)NA else if(shape%in%c(21,22,25))"white"else color,lwd=1.8))
}
begin <- function(file,w,h) {
  png(file.path(out,paste0(file,".png")),width=w,height=h,res=150,bg="white",
    type=if(.Platform$OS.type=="windows")"windows"else"cairo",family=font)
  grid.newpage()
}
title_block <- function(title,subtitle) {
  txt(.038,.930,title,23,bold=TRUE)
  txt(.039,.865,subtitle,12,muted)
}
legend_item <- function(x,y,label,color,shape=16,lty=1){
  line(c(x,x+.029),rep(y,2),color,2.3,lty)
  mark(x+.0145,y,color,shape,2.7)
  txt(x+.036,y,label,11)
}
two_models <- function(y=.79){
  legend_item(.040,y,"Native IMIFA",native,21,2);legend_item(.208,y,"RS-IMIFA",rs,18)
}
foot <- function(s) txt(.039,.040,s,10.6,muted)
done <- function() invisible(dev.off())
tab <- read.csv(file.path(archive,"tables","fit_summary.csv"),check.names=FALSE)
tab <- tab[tab$variant=="main",]
stopifnot(all(c("condition","model","train_ARI","F1","small_binary_ARI","small_F1",
  "signal_cov_error","nuisance_energy","inactive_energy_fraction","private_energy","G_reported") %in% names(tab)),
  !anyDuplicated(tab[c("condition","model")]),all(tab$Ntrain==120),
  all(is.na(tab$F1[tab$model=="Native"])))
truth <- function(id)readRDS(file.path(archive,"data",paste0(id,".rds")))
getv <- function(ids,model,field,na=FALSE){
  f<-tab[tab$model==model,];i<-match(ids,f$condition)
  stopifnot(!anyNA(i));v<-f[[field]][i];if(!na)stopifnot(all(is.finite(v)))
  v
}
# Plot rectangle coordinates are in figure fractions; values map linearly to the true axes.
frame <- function(box,xlim,ylim,x,xnames,yticks,ytxt=NULL,ylab=NULL,xlab=NULL,
                  heading=NULL,drop=integer(),xsize=10.4,offset=0) {
  X<-function(v)box[1]+(box[3]-box[1])*(v-xlim[1])/diff(xlim)
  Y<-function(v)box[2]+(box[4]-box[2])*(v-ylim[1])/diff(ylim)
  if(is.null(ytxt))ytxt<-format(yticks,trim=TRUE,scientific=FALSE)
  for(i in seq_along(yticks)){
    a<-Y(yticks[i]);line(c(box[1],box[3]),c(a,a),gridcol)
    txt(box[1]-.009,a,ytxt[i],10.5,muted,adj="right")
  }
  line(c(box[1],box[3]),rep(box[2],2),"#A9B9C0")
  for(i in seq_along(x)){
    lx<-X(x[i]);gap<-if(i%in%drop).048 else .031
    line(rep(lx,2),c(box[2],box[2]-.010),"#A9B9C0")
    txt(lx,box[2]-gap,xnames[i],xsize,muted,adj="centre")
  }
  if(!is.null(heading))txt(box[1],box[4]+if(grepl("\\n",heading)) .063 else .040,heading,13.1,bold=TRUE)
  if(!is.null(ylab))txt(box[1]-.054-offset,mean(box[c(2,4)]),ylab,11.1,adj="centre",rot=90)
  if(!is.null(xlab))txt(mean(box[c(1,3)]),box[2]-.088,xlab,11.2,adj="centre")
  list(X=X,Y=Y)
}
series <- function(ax,x,y,color,shape=16,lty=1,lwd=2.5){
  valid<-is.finite(y)
  for(i in which(head(valid,-1) & tail(valid,-1)))
    line(ax$X(x[i+0:1]),ax$Y(y[i+0:1]),color,lwd,lty)
  if(any(valid))mark(ax$X(x[valid]),ax$Y(y[valid]),color,shape,if(shape==21)3.0 else 2.7)
}
method_lines <- function(ax,ids,x,field,missing=FALSE){
  series(ax,x,getv(ids,"Native",field,missing),native,21,2)
  series(ax,x,getv(ids,"RS",field,missing),rs,18)
}
base_ids <- paste0("B",c(12,20,40,60,100,120,240))
noise <- as.numeric(sub("B","",base_ids))-12
stopifnot(identical(noise,as.numeric(getv(base_ids,"RS","noise"))))
ticks01 <- seq(0,1,.2); labels01 <- sprintf("%.1f",ticks01)
group_color<-c("#086E72","#3C6097","#AD5936")
# Ground-truth support. Width follows each original design, with unused canvas blank.
begin("truth_support_ABC_en",1680,1030)
title_block("True active variables in each cluster across three designs","Each cluster has six active variables. Colored cells indicate a nonzero loading in that cluster. Gray cells indicate zero loadings.")
for(k in 1:3){
  id<-c("A","B12","C")[k];d<-truth(id);S<-d$support
  stopifnot(identical(dim(S),c(as.integer(c(6,12,18)[k]),3L)),all(colSums(S)==6))
  yy<-c(.723,.477,.231)[k];left<-.132;dx<-.0457;dy<-.055
  txt(left,yy+.065,c("Design A   Shared support (p = 6)","Design B   Partially overlapping support (p = 12)","Design C   Disjoint support (p = 18)")[k],14.1,bold=TRUE)
  for(g in 1:3){
    y<-yy-(g-1)*dy;txt(left-.018,y,paste("Cluster",g),11.7,adj="right")
    for(j in seq_len(nrow(S))){x<-left+(j-1)*dx;rect(x,y-.024,x+dx*.94,y+.024,
      if(S[j,g])group_color[g]else"#EAF0F1")}
  }
}
for(j in 1:18)txt(left+(j-1+.47)*dx,.070,paste0("V",j),9.2,muted,adj="centre")
done()
# Covariance visualizations use one signed color scale and preserve original variable order.
d<-truth("B12");stopifnot(length(d$Sigma)==3, all(vapply(d$Sigma,function(x) identical(dim(x),c(12L,12L)),logical(1))))
limit<-max(abs(unlist(d$Sigma)));stopifnot(abs(limit-17)<1e-9)
diverge<-colorRampPalette(c("#235F8D","#A6C5D9","#FBFCFA","#EDB89E","#A43D24"))(201)
map<-function(x)diverge[1L+as.integer(round(100*(x/limit+1)))]
begin("truth_B_covariance_en",1750,800)
title_block("True within-cluster covariance after integrating out the latent factors","All panels share a color scale. V1–V3 are shared. Each remaining triplet is private to one cluster. All residual variances are 1.")
for(g in 1:3){
  x0<-c(.060,.385,.710)[g];w<-.244;h<-w*1750/800;y0<-.175;dh<-h/12;dw<-w/12
  txt(x0,y0+h+.040,paste("Cluster",g),15,bold=TRUE)
  mat<-d$Sigma[[g]]
  for(i in 1:12)for(j in 1:12){
    a<-x0+(j-1)*dw;b<-y0+(12-i)*dh
    rect(a,b,a+dw,b+dh,map(mat[i,j]),"#E0E7E8",.3)
  }
  for(b in c(3,6,9)){
    line(rep(x0+b*dw,2),c(y0,y0+h),"#78909A",.85)
    line(c(x0,x0+w),rep(y0+h-b*dh,2),"#78909A",.85)
  }
  for(i in 1:12){
    txt(x0+(i-.5)*dw,y0-.028,i,8.2,muted,adj="centre")
    txt(x0-.008,y0+h-(i-.5)*dh,i,8.2,muted,adj="right")
  }
}
for(i in 1:201)rect(.378+(i-1)*.3/201,.065,.378+i*.3/201,.087,diverge[i])
txt(.360,.076,"Covariance",11,muted,adj="right")
for(j in 1:3)txt(c(.378,.528,.678)[j],.039,c("−17","0","17")[j],9.7,muted,adj="centre")
done()
# Zero-boundary marker preserves awareness of the signed ARI at B100.
begin("nested_recovery_en",1750,990)
txt(.038,.908,"Partition and support recovery as noise variables are added",23,bold=TRUE)
legend_item(.040,.785,"Native IMIFA: training ARI",native,21,2)
legend_item(.320,.785,"RS-IMIFA: training ARI",rs,18)
legend_item(.594,.785,"RS-IMIFA: support F1",selection,24,3)
ax<-frame(c(.100,.199,.952,.704),c(-5,233),c(0,1),noise,noise,ticks01,labels01,"ARI or F1","Number of added global noise variables (p − 12)")
n_ari<-getv(base_ids,"Native","train_ARI");rs_ari<-getv(base_ids,"RS","train_ARI");f1<-getv(base_ids,"RS","F1")
ix<-which(n_ari<0)
stopifnot(identical(base_ids[ix],"B100"),max(abs(rs_ari))<=1, min(rs_ari)>=0,all(f1>=0 & f1<=1))
series(ax,noise,pmax(0,n_ari),native,21,2)
series(ax,noise,rs_ari,rs,18)
series(ax,noise,f1,selection,24,3)
mark(ax$X(noise[ix]),ax$Y(0),native,25,4)
line(ax$X(c(88,96,116)),ax$Y(c(.018,.166,.166)),native,1.15)
txt(ax$X(117),ax$Y(.166),"p = 100: ARI just below zero",10.3,native)
exact<-sub("^-","−",format(n_ari[ix],scientific=FALSE,digits=15,trim=TRUE))
foot(paste0("The inverted triangle marks the lower bound. Native IMIFA training ARI at p = 100 is ",exact,". Each condition uses one simulated dataset."))
done()
begin("nested_energy_en",1770,850)
title_block("Loading energy and signal covariance as noise variables are added","Left: all occupied components, weighted by fitted size. Right: components matched by maximum training overlap, weighted by true cluster size.")
two_models()
ax<-frame(c(.085,.224,.469,.665),c(-5,233),c(0,1),noise,noise,ticks01,labels01,"Fraction of loading energy","Number of added global noise variables",
    "Share of estimated factor energy\non global noise variables",drop=2)
method_lines(ax,base_ids,noise,"nuisance_energy")
ax<-frame(c(.578,.224,.959,.665),c(-5,233),c(0,1.05),noise,noise,ticks01,labels01,"Relative error","Number of added global noise variables",
    "Relative covariance error\nin the true 12-variable signal block",drop=2)
method_lines(ax,base_ids,noise,"signal_cov_error")
foot("Global noise variables have zero true loadings. The right panel shows relative Frobenius error. Smaller values indicate closer agreement with the truth.")
done()

# Difficulty changes hold the other clean B conditions fixed.
priv<-c("B12","private075","private050","private025")
snr<-c("B12","snr2","snr4")
imb<-c("B12","imb75","imb100")
begin("difficulty_private_snr_en",1740,1190)
title_block("Weakening private signals and increasing residual variance","Left: reduce loading energy on three private variables. Right: raise residual variance at fixed loadings. Each fit uses 120 training cases.")
two_models(.804)
for(j in 1:2){
  ids<-if(j==1)priv else snr
  n<-length(ids); x<-seq_len(n);xr<-c(.88,n+.12)
  pos<-if(j==1)c(.086,.46)else c(.574,.951)
  labels<-if(j==1)c("100%","75%","50%","25%") else c("1×","2×","4×")
  heading<-if(j==1)"Weaker cluster-private signals" else "Higher residual variance"
  xlab<-if(j==1)"True private loading energy retained" else "True residual variance relative to baseline"
  if(j==2){
    signal<-getv(snr,"RS","signal_fraction")
    stopifnot(max(abs(signal - 96/(96+12*c(1,2,4))))<1e-12)
    signal_labels<-sprintf("Signal fraction %.3f",signal)
  }
  ax<-frame(c(pos[1],.515,pos[2],.710),xr,c(0,1),x,labels,ticks01,labels01,
     "Training ARI",heading=heading)
  if(j==2) for(i in x) txt(ax$X(i),.455,signal_labels[i],9.3,muted,adj="centre")
  method_lines(ax,ids,x,"train_ARI")
  ax<-frame(c(pos[1],.195,pos[2],.400),xr,c(0,1),x,labels,ticks01,labels01,
     "Support F1",xlab)
  if(j==2) for(i in x) txt(ax$X(i),.136,signal_labels[i],9.3,muted,adj="centre")
  series(ax,x,getv(ids,"RS","F1"),rs,18)
}
foot("Top: clustering for both models. Bottom: cluster-specific support recovery for RS-IMIFA. Native IMIFA has no row-selection posterior.")
done()
begin("difficulty_imbalance_en",1820,870)
title_block("Partition and row-support recovery as the smallest cluster shrinks","The x-axis gives cluster sizes before splitting into training and test sets. The smallest cluster has 20 and 8 training cases in the two imbalanced designs.")
two_models(.795)
labels<-c("50/50/50","75/50/25","100/40/10")
for(i in 1:3){
  h<-c("Overall partition recovery\n(training ARI)","Membership of the smallest true cluster\n(one-vs-rest ARI)","Row support of the smallest true cluster\n(F1)")[i]; key<-c("train_ARI","small_binary_ARI","small_F1")[i]
  ll<-c(.068,.392,.713)[i];ax<-frame(c(ll,.224,ll+.248,.660),c(.91,3.09),c(0,1),1:3,labels,
     ticks01,labels01,c("Training ARI","One-vs-rest ARI","Support F1")[i],"Full-data cluster sizes",xsize=9.3)
  txt(ll,.715,h,11.9,bold=TRUE)
  if(i<3)method_lines(ax,imb,1:3,key,missing=i>1) else series(ax,1:3,getv(imb,"RS",key,TRUE),rs,18)
  if(i>1)txt(ax$X(1),ax$Y(.49),"N/A",9.2,muted,adj="centre")
}
foot("The balanced design has no unique smallest cluster. One-vs-rest ARI compares true membership in the smallest cluster with membership in its matched component.")
done()

