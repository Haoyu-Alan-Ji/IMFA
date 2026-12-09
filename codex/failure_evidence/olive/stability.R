# Pairwise posterior stability within each reported Olive component, without relabelling draws.
args <- commandArgs(TRUE)
folder <- normalizePath(args[1])
pair <- function(x) x*(x-1)/2
out <- list()
for(model in c("RS_MIFA","native_MIFA")){
    f <- if(model=="RS_MIFA") "rs.rds" else "native.rds"
    h <- readRDS(file.path(folder,f))
    for(j in sort(unique(h$labels))){
        keep <- which(h$labels==j)
        if(length(keep)>1){
            scores <- apply(h$zdraw[,keep,drop=FALSE],1,function(v)sum(pair(tabulate(match(v,unique(v)))))/pair(length(keep)))
            qs <- quantile(scores,c(.1,.5,.9),names=FALSE)
            pr <- mean(scores)
        } else {
            qs <- rep(NA_real_,3)
            pr <- NA_real_
        }
        out[[length(out)+1L]] <- data.frame(model=model, component=j,n=length(keep),pair_coassign=pr,
        draw10=qs[1],draw50=qs[2],draw90=qs[3])
    }
}
write.csv(do.call(rbind,out),file.path(folder,"stability.csv"),row.names=FALSE)
