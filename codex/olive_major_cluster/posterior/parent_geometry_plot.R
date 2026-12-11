# Rscript parent_geometry_plot.R <benchmark directory> <output directory>
a <- commandArgs(TRUE); bench <- a[1]; out <- a[2]
X <- readRDS(file.path(bench,"rs","olive_start.rds"))$X
fit <- readRDS(file.path(bench,"rs_k6","rs_paper_compact.rds"))$fit
geo <- read.csv(file.path(bench,"evidence","author_map.csv"))
z <- fit$z_hat; majors <- as.integer(names(which(table(z)>5)))
use <- z %in% majors
cross <- table(geo$region[use],factor(z[use],levels=majors))
owners <- majors[apply(cross,1,which.max)]
parent <- as.integer(names(which.max(table(owners))))
members <- which(z==parent)
regions <- as.character(geo$region[members])
names_region <- names(sort(table(regions),decreasing=TRUE))
region_a <- names_region[2];region_b <- names_region[3]
# PCA computed on chemical variables only, using the original common standardized scale.
pc <- prcomp(X[members,,drop=FALSE],center=TRUE,scale.=FALSE)
pct <- 100*pc$sdev^2/sum(pc$sdev^2)
Z <- fit$z_store[,members,drop=FALSE]; B <- nrow(Z)
ca <- function(r) vapply(sort(unique(as.vector(Z))),function(k)rowSums(Z[,regions==r,drop=FALSE]==k),numeric(B))
A <- ca(region_a); E <- ca(region_b)
fraction <- rowSums(A*E)/(sum(regions==region_a)*sum(regions==region_b))
block <- (seq_len(B)-1L)%/%100
o <- data.frame(first_retained=as.integer(tapply(seq_len(B),block,min)),last_retained=as.integer(tapply(seq_len(B),block,max)),
                pair_coassigned=as.numeric(tapply(fraction,block,mean)),
                frequency_modal_G=as.numeric(tapply(fit$G_store==fit$data_info$posterior_mode_G,block,mean)))
write.csv(o,file.path(out,"coassignment_chronology.csv"),row.names=FALSE)
write.csv(data.frame(id=members,region=regions,PC1=pc$x[,1],PC2=pc$x[,2]),file.path(out,"parent_pca.csv"),row.names=FALSE)
pal <- setNames(c("#685797","#cb5632","#0b756e","#868886"),names_region)
pch <- setNames(c(16,17,15,4),names_region)
png(file.path(out,"parent_chemistry_and_draws.png"),width=1650,height=780,res=145,bg="white")
par(mfrow=c(1,2),oma=c(2,0,0,0),mar=c(4.8,4.1,2.7,1),family="sans",las=1)
xr <- range(pc$x[,1]);yr<-range(pc$x[,2]); yr[2]<-yr[2]+.13*diff(yr)
plot(pc$x[,1],pc$x[,2],pch=pch[regions],col=adjustcolor(pal[regions],alpha.f=.78),cex=.85,
     xlab=sprintf("PC1 (%.1f%%)",pct[1]),ylab=sprintf("PC2 (%.1f%%)",pct[2]),
     main="Chemistry within the fitted parent",ylim=yr,las=1)
legend("topleft",legend=names_region,pch=pch,col=pal,bty="n",cex=.7,ncol=2)
plot(range(seq_len(B)),c(0,1),type="n",xaxs="i",yaxs="i",xlab="Retained draw",ylab="Fraction",main="What the original K=6 chain visited",ylim=c(-.03,1.07))
abline(h=c(0,.5,1),col="gray90");abline(v=B/2,lty=3,col="gray50")
cent <- (o$first_retained+o$last_retained)/2
lines(cent,o$frequency_modal_G,col="#8893a2",lty=2,lwd=2)
lines(cent,o$pair_coassigned,col="#0b756e",lwd=2.5)
legend("bottomright",c(paste(region_a,"/",region_b,": co-assignment"),"Pr(G = 9)"),col=c("#0b756e","#8893a2"),lty=c(1,2),lwd=2,bty="n",cex=.74)
mtext("Left: geography added after PCA.   Right: 100 retained draws per point; dotted line separates the two halves.",outer=TRUE,side=1,cex=.78,line=.2)
dev.off()
