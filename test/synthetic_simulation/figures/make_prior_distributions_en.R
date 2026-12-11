# Rscript --vanilla make_prior_distributions_en.R <synthetic_simulation archive> <figure directory>
# Some Windows Rscript sessions inherit a POSIX locale name that UCRT cannot load.
# Set LC_CTYPE before R reads the Greek symbols below.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  loc <- if (.Platform$OS.type == "windows") "English_United States.utf8" else "C.UTF-8"
  suppressWarnings(Sys.setlocale("LC_CTYPE",loc))
  if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Set LC_CTYPE to a UTF-8 locale before rendering.")
}
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
archive <- normalizePath(args[1L], mustWork=TRUE)
if (!dir.exists(args[2L])) dir.create(args[2L], recursive=TRUE)
out <- normalizePath(args[2L], mustWork=TRUE)
load_fit <- function(v) readRDS(file.path(archive, "rs", "fits", paste0("rs_B12_",v,".rds")))
gate_names <- c("gate_dense","main","gate_sparse")
mgp_names <- c("mgp_weak","main","mgp_strong")
psi_names <- c("psi_diffuse","main","psi_concentrated")
fits <- setNames(lapply(unique(c(gate_names,mgp_names,psi_names)),load_fit),unique(c(gate_names,mgp_names,psi_names)))
stopifnot(all(vapply(fits,function(x) x$condition=="B12" && x$model=="RS" &&
    identical(dim(x$pip),c(12L,3L)) && nrow(x$traces)==200L,logical(1))))
p <- 12L
G <- 3L
ncell <- p*G
k <- 0:ncell
fraction <- k/ncell
quant_mass <- function(x,prob,at=c(.025,.5,.975)) {
  z <- cumsum(prob)/sum(prob)
  vapply(at,function(t)x[which(z>=t)[1L]],numeric(1))
}
gate <- lapply(gate_names,function(nm){
    f<-fits[[nm]]; t<-f$traces; used<-t$G==G
    stopifnot(identical(as.integer(which(used)),as.integer(f$modal_draws)),
              all(abs(t$mean_active_fraction[used]-t$active_rows[used]/ncell)<1e-12))
    m<-f$settings$threshold_mean;s<-f$settings$threshold_sd
    prior<-vapply(k,function(j)integrate(function(T)
      dbinom(j,ncell,pnorm(-T))*dnorm(T,m,s),-Inf,Inf,rel.tol=1e-10,abs.tol=1e-13)$value,numeric(1))
    post<-tabulate(as.integer(t$active_rows[used])+1L,nbins=ncell+1L)/sum(used)
    stopifnot(abs(sum(prior)-1)<1e-9,abs(sum(prior*fraction)-pnorm(-m/sqrt(1+s*s)))<1e-9,
              abs(sum(post*fraction)-mean(t$mean_active_fraction[used]))<1e-12)
    list(prior=prior,post=post,pq=quant_mass(fraction,prior),oq=quant_mass(fraction,post),
         prior_mean=sum(prior*fraction),post_mean=sum(post*fraction),n=sum(used))
})
# U=1/delta for a subsequent MGP increment: delta ~ Ga(a,b) truncated below at 1.
xmgp <- seq(.00001,1,length.out=801)
mgp <- lapply(mgp_names,function(nm) {
    f<-fits[[nm]]; a<-f$settings$alpha2; b<-f$settings$beta2
    S1<-pgamma(1,a,rate=b,lower.tail=FALSE)
    dens<-dgamma(1/xmgp,a,rate=b)/(S1*xmgp^2)
    q<-1/qgamma(c(.025,.5,.975)*S1,a,rate=b,lower.tail=FALSE)
    list(x=xmgp,y=dens,q=q)
})
# r*psi is BetaPrime(B,a) under b_j ~ Gamma(B,r), psi_jg|b_j ~ IG(a,b_j).
xpsi <- seq(0,3,length.out=801)
psi <- lapply(psi_names,function(nm) {
    f<-fits[[nm]]; a<-f$settings$a_psi; B<-f$settings$bpsi_shape; r<-f$settings$bpsi_rate
    x<-r*xpsi; dens<-dbeta(x/(1+x),B,a)*r/(1+x)^2
    u<-qbeta(c(.025,.5,.975),B,a)
    stopifnot(is.matrix(f$psi),ncol(f$psi)==G,!any(c("psi_store","tau_store",
         "delta_store","bpsi_store")%in%names(f))) # posterior-mean psi is p by G
    list(x=xpsi,y=dens,q=u/(1-u)/r)
})
suppressPackageStartupMessages(library(grid))
available_fonts<-unique(systemfonts::system_fonts()$family)
font_choices<-c("Arial","Liberation Sans","DejaVu Sans","Noto Sans","Microsoft YaHei")
avail<-font_choices[font_choices%in%available_fonts]
if (!length(avail)) stop("Install one of the listed sans-serif fonts to render the figure.")
ff<-avail[1L]
palette<-c("#0072B2","#34465C","#BA541A")
ink<-"#1B2D41";muted<-"#486078";grayline<-"#D5DFE7"; pale<-"#F2F5F8"
txt<-function(x,y,label,size,colour=ink,bold=FALSE,just=c("left","centre")) {
 grid.text(label,x=unit(x,"npc"),y=unit(y,"npc"),just=just,
           gp=gpar(fontfamily=ff,fontsize=size,fontface=if(bold)"bold" else "plain",col=colour,lineheight=1.12))
}
rect<-function(x,y,w,h,fill,border=NA)grid.rect(x=x,y=y,width=w,height=h,gp=gpar(fill=fill,col=border,lwd=.65))
seg<-function(x0,y0,x1,y1,col,lwd=1,lty=1)grid.segments(x0,y0,x1,y1,gp=gpar(col=col,lwd=lwd,lty=lty,lineend="round"))
dot<-function(x,y,r=.0027,colour=ink)grid.circle(x,y,r=unit(r,"snpc"),gp=gpar(fill=colour,col=colour))
# Both members of a family use the same x-axis and the same height scaling. No KDE for the discrete gate.
draw_dist<-function(bounds,bases,lims,ticks,labels,curves,height,denom,discrete=FALSE,true_fraction=FALSE) {
  left<-bounds[1];right<-bounds[2]; f<-function(x)left+(right-left)*(x-lims[1])/diff(lims)
  for(j in seq_len(3)){
     b<-bases[j];s<-curves[[j]];xx<-s$x; yy<-if (discrete) sqrt(s$y/denom)*height else s$y/denom*height
     seg(left,b,right,b,grayline,.72)
     if(discrete){
       grid.segments(f(xx),b,f(xx),b+yy,gp=gpar(col=palette[j],lwd=2.3,lineend="butt"))
     } else {
       grid.polygon(c(f(xx),rev(f(xx))),c(b+yy,rep(b,length(xx))),
             gp=gpar(fill=adjustcolor(palette[j],alpha.f=.28),col=NA))
       grid.lines(f(xx),b+yy,gp=gpar(col=palette[j],lwd=1.2))
     }
     seg(f(s$q[1]),b-.0045,f(s$q[3]),b-.0045,palette[j],1.25)
     dot(f(s$q[2]),b-.0045,.0031,palette[j])
  }
  ay<-bases[3]-.018
  seg(left,ay,right,ay,"#A1B2C1",.8)
  for(j in seq_along(ticks)) {
    seg(f(ticks[j]),ay,f(ticks[j]),ay-.003,"#8A9DAD",.8)
    txt(f(ticks[j]),ay-.010,labels[j],8.3,muted,just=c("centre","top"))
  }
  if(true_fraction)seg(f(.5),bases[3]-.007,f(.5),bases[1]+height,"#526B7B",.95,2)
}
missing_box<-function(yy,header,line1,line2) {
  rect(.754,yy,.424,.113,pale)
  txt(.553,yy+.026,header,12.6,ink,TRUE)
  txt(.553,yy-.004,line1,10.1,muted)
  txt(.553,yy-.028,line2,10.1,muted)
}
# Use the approved manuscript dimensions and original numerical scales.
ragg::agg_png(file.path(out,"prior_distributions_en.png"),width=2475,height=1925,units="px",res=200,background="white")
grid.newpage()
txt(.044,.958,"Prior and posterior distributions",23,ink,TRUE)
txt(.044,.919,"Candidate B  ·  12 variables  ·  120 training observations",11.7,muted)
txt(.044,.880,"Bar heights show the square root of probability mass. Curves show density. Lines span the central 95% interval and dots mark medians.",10.1,muted)
txt(.044,.857,"Each row uses a common scale across settings.",10.1,muted)
txt(.111,.827,"Prior",15.3,ink,TRUE);txt(.544,.827,"Posterior",15.3,ink,TRUE)
seg(.043,.808,.966,.808,grayline,1)
family<-function(y,title,sub,styles,ys){
 txt(.044,y,title,13.4,ink,TRUE);txt(.044,y-.029,sub,9.8,muted)
 for(j in 1:3)txt(.106,ys[j]+.004,styles[j],9.8,palette[j],TRUE,just=c("right","centre"))
}
xp<-c(.116,.495); xo<-c(.551,.961)
row1<-c(.675,.627,.579)
family(.778,"Row gate | Fraction of active rows","With 3 occupied clusters, there are 36 variable–cluster pairs. The dashed line marks the true active fraction (0.50).",c("Dense","Default","Sparse"),row1)
A1<-lapply(gate,function(f)list(x=fraction,y=f$prior,q=f$pq))
A2<-lapply(gate,function(f)list(x=fraction,y=f$post,q=f$oq))
D<-max(vapply(c(A1,A2),function(f)max(f$y),numeric(1)))
draw_dist(xp,row1,c(0,1),c(0,.25,.5,.75,1),c("0",".25",".50",".75","1"),A1,.037,D,TRUE,TRUE)
draw_dist(xo,row1,c(0,1),c(0,.25,.5,.75,1),c("0",".25",".50",".75","1"),A2,.037,D,TRUE,TRUE)
for (j in 1:3) txt(.962,row1[j]+.012,sprintf("%d draws",gate[[j]]$n),8.4,muted,just=c("right","centre"))
seg(.043,.526,.966,.526,grayline,1)
row2<-c(.411,.367,.323)
family(.500,"MGP | Variance multiplier for successive factor columns","The multiplicative increment scales the next column’s variance by 1/δ. Values closer to 0 imply stronger shrinkage.",c("Weak","Default","Strong"),row2)
draw_dist(xp,row2,c(0,1),c(0,.25,.5,.75,1),c("0",".25",".50",".75","1"),mgp,.031,max(vapply(mgp,function(s)max(s$y),numeric(1))))
missing_box(.380,"Posterior draws of δ unavailable","The archive contains effective factor counts and total loading energy.","These summaries cannot recover the posterior distribution of 1/δ.")
seg(.043,.271,.966,.271,grayline,1)
row3<-c(.148,.104,.060)
family(.243,"Uniqueness | Residual variance ψ for one variable in one cluster","All three marginal priors have mean 1. The plot ends at 3, and the right tails extend beyond that limit.",c("Diffuse","Default","Concentrated"),row3)
draw_dist(xp,row3,c(0,3),seq(0,3,.5),c("0",".5","1","1.5","2","2.5","3"),psi,.031,max(vapply(psi,function(s)max(s$y),numeric(1))))
missing_box(.121,"Posterior draws of ψ unavailable","Only posterior means for individual variable–cluster pairs were saved.","Their spread cannot recover the posterior distribution of a single ψ.")
dev.off()
for(i in seq_along(gate))
 cat(sprintf("%s  G=3: %d/200  prior mean %.6f  posterior mean %.6f  prior interval %s  posterior interval %s\n",
     gate_names[i],gate[[i]]$n,gate[[i]]$prior_mean,gate[[i]]$post_mean,
     paste(sprintf("%.3f",gate[[i]]$pq),collapse="/"),paste(sprintf("%.3f",gate[[i]]$oq),collapse="/")))
