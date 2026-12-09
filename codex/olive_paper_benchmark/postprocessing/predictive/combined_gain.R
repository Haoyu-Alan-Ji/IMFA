# Rscript combined_gain.R <predictive_inputs.rds> <parent_choices.csv> <out CSV>
# Blind full-mixture plug-in score for independently proposed and simultaneous projections.
args <- commandArgs(TRUE)
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(script),"predictive_functions.R"))
d <- readRDS(args[1])
choices <- read.csv(args[2])
mu <- apply(d$mu,1:2,mean)
w <- colMeans(d$weights)
X <- d$X
components <- sapply(seq_along(w),function(k) log(w[k])+logN(X,mu[,k],d$Sigma[[k]]))
base <- logsumrow(components)
total <- list(none=integer(0),first=1L,second=2L,both=1:2)
summaries <- lapply(total,function(ix) {
  original_ids <- seq_along(w)
  projected <- list()
  labels <- character()
  local_gain <- 0
  for(j in ix) {
    g <- choices$micro[j]; h <- choices$parent[j]
    stopifnot(g %in% original_ids,h %in% original_ids)
    original_ids <- setdiff(original_ids,c(g,h))
    mass <- w[g]+w[h]
    m <- mergepars(mu[,g],mu[,h],d$Sigma[[g]],d$Sigma[[h]],w[g]/mass)
    new <- log(mass)+logN(X,m$mu,m$S)
    in_pair <- d$z %in% c(g,h)
    local_gain <- local_gain+sum(new[in_pair]-logadd(components[in_pair,g],components[in_pair,h]))
    projected[[length(projected)+1]] <- new
    labels <- c(labels,paste(g,h,sep="->"))
  }
  values <- do.call(cbind,c(list(components[,original_ids,drop=FALSE]),projected))
  data.frame(operations=if(length(labels))paste(labels,collapse="/") else "none",
             groups=ncol(values),local_pair_gain=local_gain,
             full_ell_before=sum(base),full_ell_after=sum(logsumrow(values)),full_mixture_gain=sum(logsumrow(values)-base))
})
result <- do.call(rbind,summaries)
stopifnot(max(abs(result$full_mixture_gain[2:3]-choices$primary_full_mixture_gain))<1e-7)
write.csv(result,args[3],row.names=FALSE)
