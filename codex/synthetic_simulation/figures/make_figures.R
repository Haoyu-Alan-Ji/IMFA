# Rscript --vanilla make_figures.R <study-dir> [partial]
# Expects score_fits.R tables plus timing.csv. Partial runs emit complete figures only.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
root <- normalizePath(args[1])
partial <- length(args)==2L && args[2]=="partial"
out <- file.path(root,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
readtab <- function(nm,subdir="tables") read.csv(file.path(root,subdir,paste0(nm,".csv")),check.names=FALSE)
fits <- readtab("fit_summary")
cells <- readtab("pip_cells")
component <- readtab("matched_components")
cont <- readtab("train_contingency")
fits$model <- as.character(fits$model)
models <- c("Native","RS")
method_names <- c(Native="Native IMIFA",RS="RS-IMIFA")
cols <- c(Native="#BA592A",RS="#036B78",Truth="#384A61")
symbols <- c(Native=1,RS=18,Truth=4)
ink <- "#203442"; faint <- "#D8E2E5"; gray <- "#62727B"
p_grid <- c(12,20,40,60,100,120,240)
ids <- paste0("B",p_grid)
heat <- colorRampPalette(c("#F5F7F6","#BDDDD8","#66AAA6","#27898B","#00555F"))(101)
created <- character()
draw <- function(file,ready,fun,w=1450,h=860,mf=c(1,1),note="") {
  if(!ready){message("Pending ",file);if(!partial)stop("Figure dependencies incomplete for ",file);return(invisible(FALSE))}
  png(file.path(out,paste0(file,".png")),width=w,height=h,res=145,bg="white")
  on.exit(dev.off())
  par(mfrow=mf,mar=c(4.5,4.35,2.4,1.2),oma=c(2,1.0,4.4,0.7),
      family="sans",fg=ink,col=ink,col.axis=ink,col.lab=ink,mgp=c(2.5,.70,0),tcl=-.24)
  fun()
  if(nchar(note))mtext(note,side=1,outer=TRUE,line=.5,adj=0,cex=.77,col=gray)
  created <<- c(created,file)
}
heading <- function(title,sub){
  mtext(title,side=3,outer=TRUE,line=2.55,adj=0,cex=1.42,font=2,col=ink)
  mtext(sub,side=3,outer=TRUE,line=.72,adj=0,cex=.88,col=gray)
}
main_rows <- function(ids,mods=models){
  g<-expand.grid(condition=ids,model=mods,stringsAsFactors=FALSE)
  x<-merge(g,fits[fits$variant=="main",],by=c("condition","model"),sort=FALSE)
  stopifnot(!anyDuplicated(x[c("condition","model")]))
  x
}
have <- function(z,ids,mods=models) nrow(z)==length(ids)*length(mods)
axisframe <- function(x,xl,y_range,yl,title="",xlab="",xpad=.05,ref=NULL){
  xr<-range(x)
  if(diff(xr)==0)xr<-xr+c(-.5,.5)
  yr<-y_range
  plot(0,type="n",xlim=xr+c(-1,1)*xpad*diff(xr),ylim=yr,xlab="",ylab="",axes=FALSE,xaxs="i",yaxs="i")
  yt<-pretty(yr,n=5);yt<-yt[yt>=yr[1] & yt<=yr[2]]; if(yl %in% c("Occupied groups","Factor dimension")) yt<-yt[yt==round(yt)]
  abline(h=yt,col=faint,lwd=.8)
  if(!is.null(ref))abline(h=ref,lwd=1.4,lty=3,col=gray)
  axis(1,at=x,labels=xl,cex.axis=.82);axis(2,at=yt,las=1,cex.axis=.82)
  title(main=title,adj=0,cex.main=1.04,line=.65)
  mtext(yl,side=2,line=2.7,cex=.88)
  if(nchar(xlab))mtext(xlab,side=1,line=2.65,cex=.86)
}
rate_range <- c(-.026,1.04)
range0 <- function(x) {
  x<-x[is.finite(x)]
  if(!length(x))return(c(0,1))
  mx<-max(x);mn<-min(0,min(x)); if(mx==mn)mx<-mn+.1
  c(mn, mx+ .09*(mx-mn))
}
curve_method <- function(x,y,m) {
  lines(x,y,lwd=2.3,col=cols[m],lty=if(m=="Native")2 else 1)
  points(x,y,pch=symbols[m],cex=if(m=="Native")1.35 else 1.08,lwd=1.7,col=cols[m])
}
method_key <- function(where="bottomleft",ms=models)legend(where,legend=unname(method_names[ms]),col=cols[ms],
   pch=symbols[ms],lty=ifelse(ms=="Native",2,1),lwd=2,cex=.82,bty="n",bg="white",inset=c(.02,.025))
# Footer legend avoids obscuring curves when both methods stay near a boundary.
footer_key <- function(){
  mtext("Open circles / dashed: Native IMIFA      Filled diamonds / solid: RS-IMIFA",side=1,outer=TRUE,
        line=.5,adj=0,cex=.79,col=gray)
}
panel_models <- function(z,order,plotx,xlab,field,title,yl,y_range=rate_range,ms=models,axis_labels=plotx,ref=NULL){
  axisframe(plotx,axis_labels,y_range,yl,title,xlab,ref=ref)
  for(m in ms){
    y<-z[z$model==m,];curve_method(plotx,y[[field]][match(order,y$condition)],m)
  }
}
rows_ready <- function(rows,n) nrow(rows)==n
grid <- main_rows(ids); ok_grid<-have(grid,ids)
for(meas in c("ari","F1")){
  is_ari<-meas=="ari"
  use<-if(is_ari)models else "RS"
  z<-main_rows(ids,use)
  draw(paste0("why_",meas),have(z,ids,use),function(){
    panel_models(z,ids,p_grid-12,"Added global noise variables",if(is_ari)"train_ARI" else "F1","",
       if(is_ari)"Adjusted Rand index" else "Support F1",ms=use)
    if(is_ari)footer_key()
    heading(if(is_ari)"Partition recovery as noise dimensions accumulate" else "Cluster-specific support recovery as noise dimensions accumulate",
      if(is_ari)"Candidate B retains the same 12 signal coordinates and the same 120 training observations."
      else "RS-IMIFA calls rows active at PIP >= 0.5. Added selected rows in unmatched groups count as false positives.")
  },h=715,note=if(is_ari)"" else "One paired data realization. Native IMIFA has no row-selection posterior.")
}
draw("why_energy_covariance",ok_grid,function(){
  panel_models(grid,ids,p_grid-12,"Added global noise variables","nuisance_energy","A   Estimated energy on global noise","Share of total loading energy")
  panel_models(grid,ids,p_grid-12,"Added global noise variables","signal_cov_error","B   Error in the 12 signal coordinates","Relative Frobenius error",
    range0(grid$signal_cov_error))
  footer_key();heading("Loading energy and covariance on the nested dimension path",
   "Energy pools all occupied groups by size. Signal-block error uses the best-overlap matches to true groups.")
},w=1660,h=810,mf=c(1,2))
xyz<-main_rows("B12")
draw("baseline_partition",have(xyz,"B12"),function(){
  for(m in models){
    tmp<-cont[cont$condition=="B12" & cont$variant=="main" & cont$model==m,]
    fitted<-sort(unique(tmp$estimated));gg<-component[component$condition=="B12"&component$variant=="main"&component$model==m,]
    matched<-gg$estimated_label[order(gg$truth_g)];matched<-matched[is.finite(matched)]
    ord<-unique(c(matched,fitted));nc<-length(ord)
    plot.new();plot.window(xlim=c(.43,nc+.57),ylim=c(.48,3.52),asp=1,xaxs="i",yaxs="i")
    for(i in seq_len(nrow(tmp))){
      x<-match(tmp$estimated[i],ord);y<-4-tmp$truth[i];v<-tmp$n[i];rect(x-.46,y-.46,x+.46,y+.46,border=NA,col=heat[1+round(v*100/40)])
      text(x,y,v,cex=1.1,col=if(v>23)"white" else ink,font=if(v>0)2 else 1)
    }
    axis(1,at=seq_len(nc),labels=paste0("E",ord),tick=FALSE)
    axis(2,at=3:1,labels=paste0("T",1:3),tick=FALSE,las=1)
    mtext("Estimated component",1,1.8,cex=.9);title(main=method_names[m],adj=0,cex.main=1.05)
  }
  heading("Where the 120 training observations are assigned",
    "Clean Candidate B. Rows are true groups. Columns put the maximum-overlap matches first, then any extra groups.")
},mf=c(1,2),w=1400,h=740)
geo<-c("A","B12","C");geo_rows<-main_rows(geo,"RS")
draw("geometry_pip",have(geo_rows,geo,"RS"),function(){
  gg_names<-c(A="A   Shared support",B12="B   Partial overlap",C="C   Disjoint support")
  for(id in geo){
    z<-cells[cells$condition==id & cells$variant=="main" & cells$model=="RS",]; p<-max(z$variable)
    plot.new();plot.window(xlim=c(.45,18.55),ylim=c(.42,3.58),xaxs="i",yaxs="i")
    for(i in seq_len(nrow(z))){
      y<-4-z$truth_group[i];x<-z$variable[i]
      rect(x-.48,y-.45,x+.48,y+.45,col=heat[1+round(100*z$PIP[i])],border=if(z$truth[i]==1)ink else NA,lwd=if(z$truth[i]==1)1.8 else .5)
      if(!z$matched[i])points(x,y,pch=4,cex=.6,col=gray)
    }
    axis(1,at=seq_len(p),labels=paste0("V",seq_len(p)),tick=FALSE,cex.axis=.76,line=-.1)
    axis(2,at=3:1,labels=paste0("T",1:3),tick=FALSE,las=1)
    title(main=gg_names[id],adj=0,line=.40,cex.main=1)
    if(id=="A"){
      rect(9.55,1.98,10.10,2.39,col=heat[1],border=ink,lwd=1.8);text(10.25,2.16,"True active row",adj=0,cex=.85)
      for(k in 1:100)rect(13.3+(k-1)*.032,1.98,13.3+k*.032,2.39,col=heat[k+1],border=NA)
      text(c(13.3,16.5),1.58,c("0","1"),cex=.75);text(14.9,2.95,"Posterior inclusion probability",cex=.8)
    }
  }
  heading("Posterior inclusion of individual rows across support geometries",
    "Each row is a matched RS-IMIFA component. Dark outlines mark the known active variables. Fill gives the posterior probability.")
},mf=c(3,1),w=1470,h=1080)
draw("geometry_selection",have(geo_rows,geo,"RS"),function(){
  par(mar=c(1,0,1,0))
  plot.new();plot.window(xlim=c(0,10),ylim=c(0,4.15),xaxs="i",yaxs="i")
  gx<-c(4.6,6.8,8.95); gy<-c(2.68,1.78,.88)
  text(gx,3.58,c("All rows","Shared pattern","Private pattern"),font=2,cex=1.04)
  design_names<-c("A   Shared support","B   Partial overlap","C   Disjoint support")
  z<-geo_rows[match(geo,geo_rows$condition),]
  for(i in 1:3){
    rect(.09,gy[i]-.40,9.95,gy[i]+.40,col=if(i==2)"#EAF3F2" else "#F6F8F8",border=NA)
    text(.28,gy[i],design_names[i],adj=0,font=2,cex=1.03)
    v<-as.numeric(z[i,c("F1","common_F1","private_F1")])
    text(gx,gy[i],ifelse(is.finite(v),sprintf("%.2f",v),"N/A"),
         font=ifelse(is.finite(v),2,1),col=ifelse(is.finite(v),cols["RS"],gray),cex=1.12)
  }
  heading("Support F1 for shared and private patterns","The shared pattern requires all three matched groups. The private pattern requires the correct single group.")
},w=1450,h=680,note="N/A marks a pattern absent from the design. All-row F1 penalizes extra occupied groups with selected rows.")

priv<-c("B12","private075","private050","private025")
snr<-c("B12","snr2","snr4")
imb<-c("B12","imb75","imb100")
a<-main_rows(priv);b<-main_rows(snr);imb_rows<-main_rows(imb)
draw("difficulty_private_snr",have(a,priv)&&have(b,snr),function(){
  panel_models(a,priv,1:4,"True private energy retained","train_ARI","A   Weaker private signal","Training ARI",axis_labels=c("100%","75%","50%","25%"))
  panel_models(a,priv,1:4,"True private energy retained","F1","B   Weaker private signal","Support F1",ms="RS",axis_labels=c("100%","75%","50%","25%"))
  panel_models(b,snr,1:3,"Residual variance multiplier","train_ARI","C   Stronger residual noise","Training ARI",axis_labels=c("1x","2x","4x"))
  panel_models(b,snr,1:3,"Residual variance multiplier","F1","D   Stronger residual noise","Support F1",ms="RS",axis_labels=c("1x","2x","4x"))
  footer_key();heading("Two ways to lower signal strength","One coordinate of the clean design changes at a time. Each point uses the same underlying Gaussian draws.")
},mf=c(2,2),w=1540,h=1080)
draw("difficulty_imbalance",have(imb_rows,imb),function(){
  labs<-c("50/50/50","75/50/25","100/40/10")
  panel_models(imb_rows,imb,1:3,"Full-data group sizes","train_ARI","A   All observations","Training ARI",axis_labels=labs)
  panel_models(imb_rows,imb,1:3,"Full-data group sizes","small_binary_ARI","B   Smallest group versus rest","Binary training ARI",axis_labels=labs)
  panel_models(imb_rows,imb,1:3,"Full-data group sizes","small_F1","C   Smallest group support","RS support F1",ms="RS",axis_labels=labs)
  footer_key();heading("What survives when one group has few observations?",
   "The smallest group contributes 20 or 8 training cases. The balanced baseline has no uniquely smallest group.")
},mf=c(1,3),w=1810,h=700)
hq<-component[component$condition%in%c("B12","hetero") & component$variant=="main",]
draw("difficulty_rank",nrow(hq)==12,function(){
  for(id in c("B12","hetero")){
    z<-hq[hq$condition==id,];qr<-z$truth_q[match(1:3,z$truth_g)]
    maxi<-max(4,z$qhat,z$truth_q,na.rm=TRUE)
    axisframe(1:3,paste0("Group ",1:3),c(-.15,maxi+.4),"Factor dimension",if(id=="B12")"A   Equal true ranks" else "B   Different true ranks",xpad=.2)
    points(1:3,qr,pch=4,lwd=2,cex=1.55,col=ink)
    for(m in models){
      mg<-z[z$model==m,];offs<-if(m=="RS").105 else -.105
      qv<-mg$qhat[match(1:3,mg$truth_g)]
      points(1:3+offs,qv,pch=symbols[m],col=cols[m],lwd=1.8,cex=1.3)
      if(anyNA(qv))text(which(is.na(qv))+offs,0,"NA",cex=.7,col=cols[m])
    }
  }
  heading("Factor dimension by true group","Both designs retain 96 units of factor energy per group. Fitted ranks refer to maximum-overlap matches.")
},mf=c(1,2),w=1400,h=710,note="Cross: true q      Open orange circle: native IMIFA      Filled teal diamond: RS-IMIFA")
d_ids<-c("B12","private075","private050","private025","snr2","snr4","imb75","imb100","hetero")
dz<-main_rows(d_ids)
draw("difficulty_energy",have(dz,d_ids),function(){
    labs<-c("Clean","75%","50%","25%","2x","4x","75/50/25","100/40/10","q = 1/2/3")
    # These conditions contain no global noise rows. Each group still has six foreign inactive rows.
    for(item in c("inactive_energy_fraction","private_energy")){
       line1<-item=="inactive_energy_fraction";tr<-if(line1)rep(0,9)else c(48,36,24,12,rep(48,5))
       axisframe(1:9,labs,if(line1)range0(c(dz[[item]],.03))else range0(c(dz[[item]],tr)),
        if(line1)"Fraction of loading energy" else "Loading energy",
        if(line1)"A   Energy on rows inactive in their matched group" else "B   Energy on the group's three true private rows")
       for(m in models){
         y<-dz[dz$model==m,];points(1:9+if(m=="RS").10 else -.10,y[[item]][match(d_ids,y$condition)],pch=symbols[m],cex=1.2,lwd=1.9,col=cols[m])
       }
       points(1:9,tr,pch=4,col=ink,lwd=1.8,cex=1.03)
       abline(v=c(1.5,4.5,6.5,8.5),col=faint,lty=3)
    }
    heading("Where factor energy moves under single changes in difficulty",
      "All designs shown have 12 coordinates. Estimates average matched groups by true training frequency.")
},mf=c(2,1),w=1440,h=1060,note="Cross: truth      Open orange circle: native IMIFA      Filled teal diamond: RS-IMIFA")
prior_info<-readtab("gate_prior_tbl","rs");main12<-fits[fits$model=="RS" & fits$condition=="B12",]
gate<-merge(prior_info,main12,by="variant"); gate<-gate[order(gate$prior_row_probability),]
draw("prior_gate",nrow(gate)==3,function(){
  x<-gate$prior_row_probability;y<-gate$posterior_fraction
  plot(0,type="n",xlim=c(.00,.28),ylim=c(0,.65),axes=FALSE,xlab="",ylab="",xaxs="i",yaxs="i")
  at<-seq(0,.6,.1);abline(h=at,col=faint);axis(1,at=seq(0,.25,.05),las=1);axis(2,at=at,las=1)
  abline(a=0,b=1,lty=3,col=gray);abline(h=.5,lty=2,col=gray)
  text(.005,.505,"True fraction 0.50",adj=c(0,0),col=gray,cex=.75)
  points(x,y,pch=18,col=cols["RS"],cex=1.6)
  text(x,y,paste0(c("Sparse","Default","Dense"),"  ",sprintf("%.3f",y)),pos=ifelse(x<.10,1,3),cex=.85,col=ink)
  title(xlab="Marginal prior probability that a row is active",ylab="Posterior active-row fraction")
  heading("How the data update three row-gate priors",
    "Clean Candidate B. Prior probabilities integrate over the threshold. Posterior means weight components by occupancy.")
},w=1250,h=790,note="Dotted diagonal: posterior equals prior. Dashed horizontal line: six of 12 rows active per group.")
mg<-merge(readtab("mgp_prior_tbl","rs"),main12,by="variant")
ps<-merge(readtab("uniqueness_prior_tbl","rs"),main12,by="variant")
draw("prior_mgp_uniqueness",nrow(mg)==3 && nrow(ps)==3,function(){
  for(whichprior in c("mg","ps")){
    if(whichprior=="mg"){
       z<-mg[order(mg$shape),]; xx<-z$shape; labs<-c("2.1","3.1","4.1");xl<-"Later multiplier shape"
       lab<-"A   Later-column shrinkage"
    }else{
       z<-ps[order(ps$a),];xx<-1:3;labs<-sprintf("%.3f",z$sd);xl<-"Marginal prior SD of uniqueness";lab<-"B   Residual-variance concentration"
    }
    axisframe(xx,labs,range0(c(1,z$signal_cov_error,z$common_gram_error)), "Metric value",lab,xl)
    mat<-cbind(z$F1,z$signal_cov_error,z$common_gram_error)
    for(j in 1:3){lines(xx,mat[,j],col=c(cols["RS"],"#5D6BA7",cols["Native"])[j],lty=c(1,2,3)[j],lwd=1.9)
      points(xx,mat[,j],col=c(cols["RS"],"#5D6BA7",cols["Native"])[j],pch=c(18,1,2)[j],cex=1.1,lwd=1.7)}
  }
  heading("RS-IMIFA sensitivity to slab and residual-variance priors",
    "Clean Candidate B. The central setting is the study default. All three residual-variance priors have mean 1.")
},mf=c(1,2),w=1500,h=720,note="Teal diamond: support F1 (higher is better)     Blue circle: signal covariance error     Orange triangle: factor Gram error (lower is better)")
ks<-c("K2","K4","K6","main");zk<-fits[fits$model=="RS"& fits$condition%in%c("B12","B60")& fits$variant%in%ks,]
draw("working_K",nrow(zk)==8,function(){
   for(i in seq_along(c("train_ARI","F1","G_reported","signal_cov_error"))){
     f<-c("train_ARI","F1","G_reported","signal_cov_error")[i];x<-c(2,4,6,8)
     axisframe(x,x,if(i<3)rate_range else range0(zk[[f]]),c("Training ARI","Support F1","Occupied groups","Relative signal covariance error")[i],
       c("A   Partition","B   Selection","C   Number of groups","D   Covariance")[i],"Working K",ref=if(i==3)3 else NULL)
     for(id in c("B12","B60")){
       z<-zk[zk$condition==id,];y<-z[[f]][match(ks,z$variant)]
       cc<-if(id=="B12")"#79649B" else cols["RS"];pc<-if(id=="B12")1 else 18
       lines(x,y,col=cc,lwd=2,lty=if(id=="B12")2 else 1);points(x,y,pch=pc,col=cc,cex=if(id=="B12")1.35 else 1.05,lwd=1.65)
     }
   }
   heading("Sensitivity to the RS working factor capacity","Each setting uses the same clean or p = 60 training matrix. The true rank is two in every group.")
},mf=c(2,2),w=1450,h=1100,note="Open purple circles: p = 12     Filled teal diamonds: p = 60     Dotted line in panel C: three true groups")
zz<-main_rows("composite")
draw("composite",have(zz,"composite"),function(){
   for(i in 1:4){
      f<-c("train_ARI","F1","G_reported","nuisance_energy")[i]
      ms<-if(i==2)"RS" else models
      x<-if(i==2)1 else 1:2
      y<-zz[[f]][match(ms,zz$model)]
      axisframe(x,method_names[ms],if(i==3)range0(c(3,y))else rate_range,
         c("Training ARI","Support F1","Occupied groups","Fraction of loading energy")[i],
         c("A   Partition recovery","B   Cluster-specific selection","C   Occupied components","D   Energy allocated to global noise")[i],
         ref=if(i==3)3 else NULL,xpad=.6)
      for(j in seq_along(ms)){
        rect(x[j]-.15,0,x[j]+.15,y[j],col=cols[ms[j]],border=NA)
        text(x[j],y[j],if(i==3)sprintf("%d",y[j])else sprintf("%.3f",y[j]),
             pos=if(y[j]>.9 && i!=3)1 else 3,col=if(y[j]>.9&& i!=3)"white" else ink,font=2,cex=.88)
      }
   }
   heading("Recovery when five sources of difficulty coincide",
       "240 variables, half-strength private energy, doubled residual variance, 75/50/25 group sizes and true ranks 1/2/3.")
},mf=c(2,2),w=1430,h=1040,note="Dotted line in panel C: three true groups. Native IMIFA supplies no posterior row-selection probabilities.")

# Plot each main fit at the four requested dimension checkpoints.
timfile<-file.path(root,"tables","timing.csv")
tt<-if(file.exists(timfile))readtab("timing")else data.frame(condition=character(),variant=character())
tdims<-c(12,60,120,240);ti<-tt[tt$condition%in%paste0("B",tdims) & tt$variant=="main",]
tok<-nrow(ti)==length(tdims)*2
draw("runtime",tok,function(){
  phases<-c("init","burn","sampling","post");pcol<-c("#64819C","#D89959","#217E82","#8F6C93")
  ord<-order(match(ti$p,tdims),match(ti$model,models));t<-ti[ord,]
  mat<-as.matrix(t[,phases]); stopifnot(all(abs(rowSums(mat)-t$total)<.15))
  ypos<-c(10.5,9.6,8,7.1,5.5,4.6,3,2.1)
  xl<-range0(t$total)
  plot.new();plot.window(xlim=xl,ylim=c(1,11.3),xaxs="i",yaxs="i")
  abline(v=axTicks(1),col=faint,lwd=.8)
  for(i in seq_len(nrow(t))){
    l<-0
    for(j in seq_along(phases)){
      v<-mat[i,j];rect(l,ypos[i]-.28,l+v,ypos[i]+.28,col=pcol[j],border=NA);l<-l+v
    }
  }
  axis(1,cex.axis=.87);axis(2,at=ypos,labels=paste0("p",t$p,"  ",ifelse(t$model=="RS","RS","Native")),las=1,tick=FALSE,cex.axis=.79)
  mtext("Measured elapsed seconds",1,2.3,cex=.9)
  legend("topright",legend=c("Initialization","Burn-in","Sampling","Postprocessing"),fill=pcol,cex=.82,bty="n")
  heading("Wall-clock time by stage","Observed elapsed times of the primary fits on this host. Both samplers ran alongside other jobs.")
},w=1430,h=810,note="Initialization and postprocessing use the boundaries instrumented in each fit runner. Parallel contention can change absolute times.")
draw("memory",tok,function(){
  # Leave a horizontal margin for nearby p=12 and 60 labels while preserving actual p spacing.
  panel_models(ti,paste0("B",tdims),tdims,"Observed dimension p","peak_mb","","Peak working set (MiB)",range0(ti$peak_mb))
  footer_key();heading("Process memory across four dimension checkpoints","Each point is the process-level peak recorded for the primary fit.")
},w=1330,h=725)
variants<-c("main","init_hc")
initcases<-c("B12","B60","B120","B240","composite")
zi<-fits[fits$model=="RS"& fits$condition%in%initcases & fits$variant%in%variants,]
vs<-readtab("vs_main")
iv<-vs[vs$model=="RS" & vs$condition%in%initcases & vs$variant=="init_hc",]
# Only run these graphics if less than 0.8 ARI between the two starts,
# a descriptive display criterion; it has no effect on any fit reported.
sensitive<-nrow(iv)>0 && any(iv$final_partition_ARI<.8)
if(sensitive){
  draw("initialization",nrow(zi)==10L && nrow(iv)==5L,function(){
    for(v in variants){
      z<-zi[zi$variant==v,]; z<-z[match(initcases,z$condition),]
      xl<-c("12","60","120","240","Composite")
      axisframe(1:5,xl,rate_range,"ARI against true training labels",if(v=="main")"A   Projected HC" else "B   Full-space HC","Candidate B dimension or combined endpoint")
      for(i in 1:5){
        arrows(i,z$init_ARI[i],i,z$train_ARI[i],length=.07,col=gray,lwd=1.2)
      }
      points(1:5,z$init_ARI,pch=1,cex=1.15,lwd=1.7,col="#9B552A");points(1:5,z$train_ARI,pch=18,cex=1.19,col=cols["RS"])
    }
    heading("From initial allocations to the fitted RS-IMIFA partitions","The two hierarchy choices use the same training matrices and fit seed within each condition.")
  },mf=c(1,2),w=1580,h=750,note="Open orange circle: initial partition     Filled teal diamond: final partition     Arrows show the change for each start")
}
# The caller selects one multistart condition by completing a k-means/mclust pair.
# Include the repeat projected-HC chain when present, keeping its seed in the label.
multi_condition<-unique(fits$condition[fits$model=="RS"&fits$variant%in%c("start_kmeans","start_mclust")])
if(!partial && sensitive && length(multi_condition)==0)message("No targeted multistart fits supplied.")
adjrand <- function(a,b){
  n<-length(a);t<-table(a,b);pair<-function(x)sum(x*(x-1)/2)
  A<-pair(rowSums(t));B<-pair(colSums(t));C<-pair(t);e<-A*B/choose(n,2)
  if((A+B)/2==e)return(as.numeric(C==A && C==B)); (C-e)/((A+B)/2-e)
}
if(length(multi_condition)){
  stopifnot(length(multi_condition)==1L)
  id<-multi_condition[1];vset<-c("main","chain2","init_hc","start_kmeans","start_mclust")
  m<-fits[fits$model=="RS"&fits$condition==id & fits$variant%in%vset,]
  ready<-all(c("main","init_hc","start_kmeans","start_mclust")%in%m$variant)
  vars<-intersect(vset,m$variant)
  records<-lapply(vars,function(v)readRDS(file.path(root,"rs","fits",paste0("rs_",id,"_",v,".rds"))))
  m<-m[match(vars,m$variant),]
  names2<-c(main="Projected HC",chain2="Projected HC",init_hc="Full-space HC",start_kmeans="K-means",start_mclust="Mclust")
  names3<-paste0(names2[vars]," (",m$seed,")"); n<-length(vars)
  colors_ari<-colorRampPalette(c("#934A45","#F7F6F1","#7AB6B0","#00565E"))(151)
  draw("multistart_agreement",ready,function(){
    axisframe(seq_len(n),paste0("S",seq_len(n)),rate_range,"ARI against truth","A   Initial and final partition",xpad=.15)
    for(i in seq_len(n)){
      if(abs(m$init_ARI[i]-m$train_ARI[i])>.006)arrows(i,m$init_ARI[i],i,m$train_ARI[i],length=.07,col=gray,lwd=1.2)
    }
    points(seq_len(n),m$init_ARI,pch=1,cex=1.22,lwd=1.7,col=cols["Native"])
    points(seq_len(n),m$train_ARI,pch=18,cex=1.15,col=cols["RS"])
    plot.new();plot.window(xlim=c(.45,n+.55),ylim=c(.45,n+.55),asp=1,xaxs="i",yaxs="i")
    for(i in seq_len(n))for(j in seq_len(n)){
      x<-j;y<-n+1-i;v<-adjrand(records[[i]]$zhat,records[[j]]$zhat)
      cc<-colors_ari[1+round(150*(max(-.5,v)+.5)/1.5)]
      rect(x-.49,y-.49,x+.49,y+.49,border=NA,col=cc);text(x,y,sprintf("%.2f",v),cex=.85,col=if(v>.76)"white"else ink)
    }
    axis(1,at=seq_len(n),labels=paste0("S",seq_len(n)),tick=FALSE)
    axis(2,at=n:1,labels=paste0("S",seq_len(n)),las=1,tick=FALSE)
    title("B   Agreement between final partitions",adj=0,cex.main=1.04)
    heading(paste0("Targeted start comparison at ",id),"Left: initial (open) and final (filled) training ARI. Right: pairwise ARI between fitted partitions.")
  },mf=c(1,2),w=1630,h=810,note=paste(paste0("S",seq_len(n)," ",names3),collapse="     "))
  draw("multistart_psm",ready,function(){
    d<-readRDS(file.path(root,"data",paste0(id,".rds")));truth<-d$z[d$train]; ord<-order(truth,seq_along(truth))
    M<-c(list(outer(truth,truth,"==")*1),lapply(records,function(r)r$psm));names(M)<-c("True groups",names3)
    for(i in seq_along(M)){
      mat<-M[[i]][ord,ord,drop=FALSE]
      image(seq_len(nrow(mat)),seq_len(nrow(mat)),t(mat[nrow(mat):1,,drop=FALSE]),col=heat,axes=FALSE,asp=1,xlab="",ylab="",zlim=c(0,1),useRaster=TRUE)
      cut<-cumsum(as.numeric(table(truth)));cut<-head(cut,-1);abline(v=cut+.5,h=nrow(mat)-cut+.5,col="#BF713E",lty=3,lwd=.8)
      title(main=names(M)[i],adj=0,cex.main=.94,line=.3)
    }
    heading(paste0("Pairwise co-clustering after different initial partitions at ",id),
      "Every panel uses the same 120 cases ordered by their true groups. Darker cells mean higher co-clustering probability.")
  },mf=c(2,3),w=1530,h=990,note="White = 0, deep teal = 1. Thin dotted lines mark the true group boundaries. Fit seeds appear in parentheses.")
}
message("Wrote ",length(created)," figures: ",paste(created,collapse=", "))




