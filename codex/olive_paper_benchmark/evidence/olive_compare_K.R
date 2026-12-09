# Cross-tabulate saved representative partitions, allowing many-to-many correspondence.
# Rscript olive_compare_K.R <K3 RS fit> <K6 RS fit> <olive_start> <out_dir>
a <- commandArgs(TRUE)
stopifnot(length(a)==4L)
old <- readRDS(a[1])$fit; new <- readRDS(a[2])$fit; obs <- readRDS(a[3])
stopifnot(length(old$z_hat)==length(new$z_hat),identical(old$settings$K,3L),identical(new$settings$K,6L))
dir.create(a[4],recursive=TRUE,showWarnings=FALSE)
put <- function(x,name) write.csv(x,file.path(a[4],paste0(name,".csv")),row.names=FALSE)
x <- table(K3=old$z_hat,K6=new$z_hat)
cell <- subset(as.data.frame(x),Freq>0)
cell$K3 <- as.integer(as.character(cell$K3));cell$K6 <- as.integer(as.character(cell$K6))
cell$fraction_of_K3 <- cell$Freq / as.numeric(rowSums(x)[as.character(cell$K3)])
cell$fraction_of_K6 <- cell$Freq / as.numeric(colSums(x)[as.character(cell$K6)])
cell$Jaccard <- cell$Freq / (as.numeric(rowSums(x)[as.character(cell$K3)])+as.numeric(colSums(x)[as.character(cell$K6)])-cell$Freq)
put(cell,"K3_K6_membership")
gmode <- new$data_info$posterior_mode_G; take <- which(new$G_store==gmode)
energy <- lapply(seq_along(new$reported_clusters),function(k) {
   g <- new$reported_clusters[k]
   q<-new$q_store[take,g]
   p<-if (!is.null(new$eigen_store)) {
      rowMeans(matrix(new$eigen_store[,g,take],nrow=6))
   } else {
      s<-new$spectrum[new$spectrum$cluster==g,]
      stopifnot(identical(as.integer(sort(s$eigen_index)),1:6))
      s$draw_mean[order(s$eigen_index)]
   }
   data.frame(cluster=g,n=sum(new$z_hat==g),modal_q=new$q_hat[k],pr_q_gt3=mean(q>3),mean_white_eig4=p[4],mean_white_eig5=p[5],mean_white_eig6=p[6],fraction_of_mean_energy_4_to_6=sum(p[4:6])/max(.Machine$double.eps,sum(p)))
})
put(do.call(rbind,energy),"K6_added_dimensions")
for(v in c("area","region")) {
  ids<-unique(obs[[v]])
  W<-do.call(rbind,lapply(ids,function(name) {
    idx<-obs[[v]]==name; n<-sum(idx)
    pair<-function(z){ s<-table(z[idx]); sum(s*(s-1)/2)/choose(n,2) }
    data.frame(geography=as.character(name),n=n,within_pairs_K3=pair(old$z_hat),within_pairs_K6=pair(new$z_hat))}))
  put(W,paste0("K3_K6_cohesion_",v))
}


