# Summarise the saved fits. Run Rscript compare_models.R <olive_paper_benchmark directory>.
root <- normalizePath(commandArgs(TRUE)[1])
read_one <- function(path) {
  x <- read.csv(file.path(root,path),stringsAsFactors=FALSE)
  stopifnot(nrow(x)==1)
  x
}
native <- function(kind,label) {
  h <- read_one(paste0("historical/",kind,"_metrics.csv"))
  data.frame(model=label,iterations=50000L,retained=20000L,seed=if(kind=="refit") 700L else NA_integer_,
    modal_G=h$G,modal_mass=h$Pr_modal_G,Q=h$q_paper_order,q_order="author_reference",
    area_ARI=h$area_ARI,region_ARI=h$region_ARI,alpha_mean=h$alpha_mean,
    discount_mean=h$discount_mean,prob_discount_zero=h$Pr_DP,seconds=h$runtime_fit_seconds)
}
tab <- rbind(native("archive","Author archive IMIFA 2.1.0"),native("refit","Native IMIFA 2.1.0 refit"))
h <- read_one("native_current/current_overview.csv")
tab <- rbind(tab,data.frame(model="Native IMIFA 2.2.0",iterations=50000L,retained=h$draws,seed=h$fit_seed,
    modal_G=h$G_mode,modal_mass=h$pG_mode,Q=h$modal_Q_package,q_order="native_package",
    area_ARI=h$area_ARI,region_ARI=h$region_ARI,alpha_mean=h$alpha_mean,discount_mean=h$discount_mean,
    prob_discount_zero=h$p_discount0,seconds=h$MCMC_seconds))
for(dir in c("rs","rs_k6")) {
  file <- file.path(dir,"rs_summary.csv")
  if (!file.exists(file.path(root,file))) next
  h <- read_one(file)
  tab <- rbind(tab,data.frame(model=if(dir=="rs") "RS-IMIFA K=3" else "RS-IMIFA K=6",
    iterations=10000L,retained=h$draws,seed=700L,modal_G=h$G_mode,modal_mass=h$G_mode_mass,Q=h$q_effective,
    q_order="RS_representative",area_ARI=h$area_ARI,region_ARI=h$region_ARI,
    alpha_mean=h$alpha_mean,discount_mean=h$discount_mean,prob_discount_zero=h$discount_zero,seconds=h$seconds))
}
write.csv(tab,file.path(root,"comparison.csv"),row.names=FALSE,na="")
print(tab[,c("model","retained","modal_G","area_ARI","region_ARI")],row.names=FALSE)
