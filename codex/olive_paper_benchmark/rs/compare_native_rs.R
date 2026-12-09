# Rscript compare_native_rs.R <rs fit RDS> <native refit partition CSV> <output dir>
a <- commandArgs(TRUE)
f <- readRDS(a[1L])$fit
r <- read.csv(a[2L])
out <- normalizePath(a[3L])
stopifnot(identical(r$row,seq_len(nrow(r))),all(r$aligned_to_author==r$archived_MAP),length(f$z_hat)==nrow(r))
paper <- as.integer(r$aligned_to_author)
RS <- as.integer(f$z_hat)
certainty <- as.numeric(vapply(seq_along(RS), function(i) mean(f$z_store[,i] == RS[i]),numeric(1L)))
modal <- which(f$G_store == f$data_info$posterior_mode_G)
certainty_modal <- as.numeric(vapply(seq_along(RS), function(i) mean(f$z_store[modal,i] == RS[i]),numeric(1L)))
allocations <- data.frame(row=r$row,area=r$area,region=r$region,author_MAP=paper,
    native_210_refit_MAP=r$MAP,RS_Dahl=RS,Pr_RS_Dahl_label_all=certainty,Pr_RS_Dahl_label_modal=certainty_modal)
write.csv(allocations,file.path(out,"rs_partition.csv"),row.names=FALSE)
A <- table(paper=paper, RS=RS)
overlap <- as.data.frame(A)
overlap$paper_fraction <- as.vector(prop.table(A,1))
overlap$RS_fraction <- as.vector(prop.table(A,2))
write.csv(overlap,file.path(out,"rs_overlap_native.csv"),row.names=FALSE)
native_parts <- data.frame(paper_cluster=as.integer(rownames(A)),n=rowSums(A),largest_RS_size=apply(A,1,max),
      largest_RS_fraction=apply(prop.table(A,1),1,max),
      retained_same_pairs=apply(A,1,function(t) sum(choose(t,2))/choose(sum(t),2)))
write.csv(native_parts,file.path(out,"rs_native_cluster_retention.csv"),row.names=FALSE)
# Exact per-draw ARI using counts; all three partitions consist of contiguous positive labels.
draw_ari <- function(draw,z,Gx) {
    g <- as.integer(max(draw))
    H <- matrix(tabulate(as.integer(draw)+(z-1L)*g,nbins=g*Gx),nrow=g)
    cc <- function(x) sum(x*(x-1)/2)
    U <- cc(rowSums(H)); V <- cc(colSums(H)); overlap <- cc(H)
    ex <- U*V/choose(length(z),2)
    (overlap-ex)/((U+V)/2-ex)
}
B <- nrow(f$z_store)
labels <- list(Area=as.integer(factor(r$area)),Region=as.integer(factor(r$region)),native_MAP=paper)
draws <- sapply(labels,function(target) apply(f$z_store,1,draw_ari,z=target,Gx=max(target)))
ix <- list(all=seq_len(B),half1=seq_len(B%/%2),half2=seq.int(B%/%2+1L,B),modalG=which(f$G_store==f$data_info$posterior_mode_G))
quant <- do.call(rbind,lapply(names(labels),function(nm) do.call(rbind, lapply(names(ix),function(s) {
   v <- draws[ix[[s]],nm]
   h <- draw_ari(RS,labels[[nm]],max(labels[[nm]]))
   stopifnot(abs(h - mclust::adjustedRandIndex(RS,labels[[nm]]))<1e-12)
   data.frame(target=nm,draw_subset=s,n=length(v),representative_ARI=h,
              mean=mean(v),q025=unname(quantile(v,.025)),median=median(v),q975=unname(quantile(v,.975)))
}))))
write.csv(quant,file.path(out,"rs_ARI_distribution.csv"),row.names=FALSE)
cat("Author vs RS representative partition\n");print(A); print(quant[quant$draw_subset=="all",],row.names=FALSE)


