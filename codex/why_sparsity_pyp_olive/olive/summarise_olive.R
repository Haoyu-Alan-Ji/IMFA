# Summarise all completed Olive fits, without refitting.
# Rscript --vanilla summarise_olive.R <output-directory>
out<-normalizePath(commandArgs(TRUE)[1]); suppressPackageStartupMessages(library(IMIFA))
data("olive",package="IMIFA"); X<-scale(as.matrix(olive[,-(1:2)]));N<-nrow(X);P<-ncol(X)
area<-factor(olive$area); reg<-factor(olive$region)
four<-factor(ifelse(area=="Southern Italy","Southern Italy",ifelse(area=="Sardinia","Sardinia",ifelse(reg=="West Liguria","West Liguria","East Liguria + Umbria"))))
geo<-list(Area3=area,Region9=reg,Group4=four)
tags<-c("native_IMIFA","RS_IMIFA","native_MIFA9","RS_MIFA9","fixed_025_0","fixed_05_0","fixed_025_01","fixed_05_01","native_MIFA3","RS_MIFA3")
fits<-function(tag)readRDS(file.path(out,paste0(tag,".rds")))
tags<-tags[file.exists(file.path(out,paste0(tags,".rds")))]
models<-setNames(lapply(tags,fits),tags)
tabout<-list()
add<-function(name,v)tabout[[name]]<<-rbind(tabout[[name]],v)
ari<-mclust::adjustedRandIndex
purity<-function(z,y)sum(apply(table(z,y),1,max))/length(y)
for(tag in tags){
    h<-models[[tag]];g<-seq_len(h$G);z<-h$z;n<-tabulate(z,nbins=h$G)
    stopifnot(h$X_sha256==digest::digest(X,algo="sha256",serializeVersion=2L))
    gdtab<-table(h$gd)
    add("summary",data.frame(model=tag,G=h$G,posterior_mode_G=as.integer(names(which.max(gdtab))),
       prob_reported_G=mean(h$gd==h$G),G_freq=paste(paste(names(gdtab),as.integer(gdtab),sep="="),collapse="/"),
       area_ARI=ari(z,area),region_ARI=ari(z,reg),group4_ARI=ari(z,four),area_purity=purity(z,area),
       area_disagreements=as.integer(round(N*(1-purity(z,area)))),region_purity=purity(z,reg),
       sizes=paste(n,collapse="/"),q=paste(h$q,collapse="/"),seconds=h$elapsed,
       singleton=sum(n==1),tiny_nle5=sum(n<=5),small_nle11=sum(n<=11),largest=max(n),second=sort(n,decreasing=TRUE)[2],
       warnings=paste(unique(h$warnings),collapse=" | ")))
    if(!is.null(h$pyp)) add("pyp",data.frame(model=tag,learn_alpha=h$settings$learn_alpha,learn_discount=h$settings$learn_discount,
       init_a=h$settings$pyp_concentration_initial,init_d=h$settings$pyp_discount_initial,
       mean_a=unname(h$pyp$alpha["mean"]),mean_d=unname(h$pyp$discount["mean"]),slice_max=h$cap))
    for(y in names(geo)){
       t<-as.data.frame(table(cluster=factor(z,levels=g),geography=geo[[y]]));names(t)[3]<-"n"
       add("geography",data.frame(model=tag,level=y,t))
    }
    for(j in g){
       A<-h$Sigma[[j]];C<-A-diag(h$psi[,j]);ev<-eigen(A,symmetric=TRUE,only.values=TRUE)$values
       toparea<-sort(table(area[z==j]),decreasing=TRUE);topreg<-sort(table(reg[z==j]),decreasing=TRUE)
       common<-sum(diag(C));mean_yes<-mean_no<-half_mae<-half_agree<-NA_real_;n_yes<-NA_integer_;selected<-""
       if(!is.null(h$pip)){
         pi<-h$pip[,j];yes<-pi>=.5;n_yes<-sum(yes);selected<-paste(colnames(X)[yes],collapse="/")
         mean_yes<-if(any(yes)) mean(diag(C)[yes]) else NA_real_;mean_no<-if(any(!yes))mean(diag(C)[!yes])else NA_real_
         half_mae<-mean(abs(h$pip_first[,j]-h$pip_second[,j]));half_agree<-mean((h$pip_first[,j]>=.5)==(h$pip_second[,j]>=.5))
         add("pip",data.frame(model=tag,cluster=j,n=n[j],acid=colnames(X),PIP=pi,selected=yes,
            first_half_PIP=h$pip_first[,j],second_half_PIP=h$pip_second[,j],common_variance=diag(C),uniqueness=h$psi[,j]))
       }
       add("components",data.frame(model=tag,cluster=j,n=n[j],q=h$q[j],weight=h$w[j],majority_area=names(toparea)[1],
         area_purity=as.integer(toparea[1])/n[j],majority_region=names(topreg)[1],region_purity=as.integer(topreg[1])/n[j],
         selected_n=n_yes,selected=selected,PIP_half_MAE=half_mae,half_support_agreement=half_agree,
         covariance_trace=sum(diag(A)),cov_effective_rank=sum(ev)^2/sum(ev^2),
         common_trace=common,common_variance_fraction=common/sum(ev),selected_common_mean=mean_yes,unselected_common_mean=mean_no,
         offdiag_norm_fraction=sqrt(sum(A[row(A)!=col(A)]^2)/sum(A^2))))
    }
}
base<-models[["RS_IMIFA"]]
if(!is.null(base))for(tag in grep("^fixed_",tags,value=TRUE)){
    h<-models[[tag]];ta<-table(factor(base$z,levels=seq_len(base$G)),factor(h$z,levels=seq_len(h$G)))
    a<-rowSums(ta); b<-colSums(ta); side<-max(dim(ta));m<-matrix(0,side,side);m[seq_along(a),seq_along(b)]<-ta
    best<-as.integer(clue::solve_LSAP(m,maximum=TRUE))[seq_along(a)]
    dominant<-apply(ta,1,which.max);share<-apply(ta,1,max)/a
    strong<-a>=ceiling(.05*N) & share>=.5
    list_merge<-split(which(strong),dominant[strong])
    merged<-list_merge[lengths(list_merge)>1L]
    groups<-if(length(merged))paste(vapply(merged,function(v)paste(v,collapse="+"),""),
              names(merged),sep="->",collapse="/")else ""
    p1<-base$pip[,base$z,drop=FALSE];p2<-h$pip[,h$z,drop=FALSE]
    add("sensitivity",data.frame(model=tag,baseline_G=base$G,G=h$G,ARI_vs_baseline=ari(base$z,h$z),
        obs_weighted_PIP_MAE=mean(abs(p1-p2)),obs_weighted_support_agreement=mean((p1>=.5)==(p2>=.5)),large_dominant_merges=groups))
    for(i in seq_along(a)){
       j<-best[i];has<-j<=length(b)&&ta[i,j]>0
       add("matched",data.frame(model=tag,base_cluster=i,base_n=a[i],best_one_to_one=if(has)j else NA,
            overlap=if(has)ta[i,j] else NA,dominant_cluster=dominant[i],dominant_share=share[i],
            matched_PIP_MAE=if(has)mean(abs(base$pip[,i]-h$pip[,j])) else NA,
            matched_support_agreement=if(has)mean((base$pip[,i]>=.5)==(h$pip[,j]>=.5))else NA))
    }
    a2<-as.data.frame(ta);names(a2)<-c("baseline_cluster","new_cluster","n")
    add("allocation_overlap",data.frame(model=tag,a2))
}
for(key in names(tabout))write.csv(tabout[[key]],file.path(out,paste0("olive_",key,".csv")),row.names=FALSE)
print(tabout$summary[,c("model","G","area_ARI","region_ARI","group4_ARI","sizes","q","seconds")],digits=4,row.names=FALSE)
if(!is.null(tabout$sensitivity))print(tabout$sensitivity,digits=3,row.names=FALSE)


