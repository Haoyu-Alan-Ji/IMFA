args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(args[1])
ari <- mclust::adjustedRandIndex
files <- list.files(out,pattern="^fit_d[0-9]+_p[0-9]+_s[0-9]+[.]rds$",full.names=TRUE)
metrics <- comparisons <- partitions <- list()
all_psms <- list()
rms <- function(x) sqrt(mean(x[lower.tri(x)]^2))
get_psm <- function(Z,ix) Reduce("+",lapply(ix,function(i) outer(Z[i,],Z[i,],"==")))/length(ix)
size <- function(z) paste(as.integer(table(z)),collapse="/")
freq <- function(z) paste(paste0(names(table(z)),"=",as.integer(table(z))),collapse=";")
for (path in files) {
  fit <- readRDS(path)
  d <- readRDS(file.path(out,sprintf("data_d%d_p%d.rds",fit$data_seed,fit$p)))
  stopifnot(identical(d$sha256,fit$dataset_hash))
  Z <- fit$Z
  G <- fit$G_trace
  g <- as.integer(names(which.max(table(G))))
  ix <- which(G==g)
  Mg <- get_psm(Z,ix)
  loss <- vapply(ix,function(b) sum((outer(Z[b,],Z[b,],"==")-Mg)^2),numeric(1))
  zD <- Z[ix[which.min(loss)],]
  s <- fit$z_hat
  zinit <- as.integer(attr(fit$raw[[1L]],"Z.init"))
  n <- nrow(Z)
  m1 <- get_psm(Z,seq_len(n%/%2L))
  m2 <- get_psm(Z,seq.int(n%/%2L+1L,n))
  chain <- fit$raw[[1L]][[1L]]
  maxprops <- apply(Z,1L,function(x) max(table(x))/length(x))
  zma <- as.integer(table(s))
  item <- data.frame(data_seed=fit$data_seed,p=fit$p,p_noise=fit$p-5L,signal_ratio=5/fit$p,
    fit_seed=fit$seed,n_draw=n,oracle_ARI=ari(d$truth,d$oracle),MAP_ARI=ari(d$truth,s),
    G_mode=g,package_G=fit$results$GQ.results$G,G_map=length(zma),
    G_min=min(G),G_median=median(G),G_max=max(G),P_G3=mean(G==3L),occupied_counts=freq(G),
    MAP_sizes=size(s),MAP_max_size=max(zma),MAP_max_prop=max(zma)/length(s),
    MAP_giant_gt80=max(zma)/length(s)>.80,
    max_prop_draw_min=min(maxprops),max_prop_draw_median=median(maxprops),
    max_prop_draw_max=max(maxprops),giant_draw_fraction=mean(maxprops>.80),
    ARI_Dahl=ari(d$truth,zD),ARI_MAP_Dahl=ari(s,zD),Dahl_sizes=size(zD),
    Gdraw_at80=mean(G>=80),max_recorded_zlabel=max(Z),retained_draws_label80=sum(apply(Z,1,max)>=80),
    input_Q=as.integer(attr(fit$raw,"Factors")),Init_Z=attr(fit$raw,"Init.Z"),uni_type=as.character(attr(fit$raw,"Uni.Meth")["Uni.Type"]),
    active_min=min(chain$act.store),active_median=median(chain$act.store),active_max=max(chain$act.store),active_cap_draws=sum(chain$act.store==80L),
    max_cluster_draw_min=min(maxprops)*nrow(d$X),max_cluster_draw_median=median(maxprops)*nrow(d$X),max_cluster_draw_max=max(maxprops)*nrow(d$X),
    init_ARI=ari(d$truth,zinit),init_sizes=size(zinit),
    PSM_early_late_RMS=rms(m1-m2),mean_alpha=mean(chain$alpha),
    mean_discount=mean(chain$discount),
    x_sha256=d$sha256,stringsAsFactors=FALSE)
  metrics[[length(metrics)+1L]] <- item
  id <- sprintf("d%d_p%d_s%d",fit$data_seed,fit$p,fit$seed)
  all_psms[[id]] <- (m1+m2)/2
  partitions[[id]] <- data.frame(data_seed=fit$data_seed,p=fit$p,fit_seed=fit$seed,i=seq_along(s),
        truth=d$truth,oracle=d$oracle,MAP=s,Dahl=zD,init=zinit)
}
m <- do.call(rbind,metrics)
m <- m[order(m$data_seed,m$p,m$fit_seed),]
za <- do.call(rbind,partitions)
for (id in unique(paste(m$data_seed,m$p))) {
  ds <- as.integer(strsplit(id," ")[[1]])
  a <- m[m$data_seed==ds[1] & m$p==ds[2],]
  if (nrow(a)!=2L) next
  keys <- sprintf("d%d_p%d_s%d",a$data_seed,a$p,a$fit_seed)
  z <- lapply(keys,function(k) partitions[[k]]$MAP)
  pair <- ari(z[[1]],z[[2]])
  delta <- all_psms[[keys[1]]]-all_psms[[keys[2]]]
  practical <- all(a$MAP_ARI>=.4,a$MAP_max_prop<=.60,a$G_mode %in% 2:4) && any(a$G_mode==3L) && pair>=.5
  strict <- all(a$MAP_ARI>=.85*a$oracle_ARI,a$MAP_max_prop<=.45,a$G_mode==3L) && pair>=.75
  comparisons[[length(comparisons)+1L]] <- data.frame(data_seed=ds[1],p=ds[2],ARI_chain_MAP=pair,
      ARI_chain_Dahl=ari(partitions[[keys[1]]]$Dahl,partitions[[keys[2]]]$Dahl),
      PSM_RMS=rms(delta),PSM_MAE=mean(abs(delta[lower.tri(delta)])),
      practical=practical,strict=strict)
}
write.csv(m,file.path(out,"native_chain_metrics.csv"),row.names=FALSE)
write.csv(za,file.path(out,"native_partitions.csv"),row.names=FALSE)
if (length(comparisons)) write.csv(do.call(rbind,comparisons),file.path(out,"native_chain_agreement.csv"),row.names=FALSE)
print(m[,c("data_seed","p","fit_seed","oracle_ARI","MAP_ARI","G_mode","P_G3","MAP_sizes","MAP_max_prop","ARI_Dahl")],row.names=FALSE)
if (length(comparisons)) print(do.call(rbind,comparisons),row.names=FALSE)
