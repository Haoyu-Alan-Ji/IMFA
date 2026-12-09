args<-commandArgs(TRUE);a<-readRDS(args[1])$raw;b<-readRDS(args[2]);x<-a[[1]];y<-b[[1]];print(names(attributes(x)));print(names(attributes(y)));print(names(attributes(a)));print(names(attributes(b)))
ia<-as.integer(attr(x,"Z.init"));ib<-as.integer(attr(y,"Z.init"))
cat("initial z lengths",length(ia),length(ib),"\n");if(length(ia)==572 && length(ib)==572) print(c(initial_z_ARI=mclust::adjustedRandIndex(ia,ib),initial_z_identical=identical(ia,ib)))
vars<-intersect(names(attributes(a)),names(attributes(b)))
for(key in intersect(vars,c("Adapt","Alph.step","Center","Scaling","Clamp","ForceQg","C.Shrink","Disc.step","Exchange","Factors","G.init","IM.labsw","Ind.Slice","Init.Z","Kappa0","Label.Switch","Pitman","Rho","Store","Switch","Thresh","Truncate","TuneZeta","Uni.Meth"))){
 av<-attr(a,key);bv<-attr(b,key)
 if(!identical(av,bv)) {cat(key,"\n");str(av,vec.len=4,max.level=2);str(bv,vec.len=4,max.level=2)}
}

