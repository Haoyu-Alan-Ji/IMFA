# Rscript freeze_choices.R <output dir containing the predictive tables>
a<-commandArgs(TRUE);o<-normalizePath(a[1])
readout<-function(n)read.csv(file.path(o,n))
pg<-readout("posterior_mean_merge_gains.csv"); ps<-readout("posterior_mean_parent_scores.csv")
sg<-readout("saved_draw_merge_gains.csv"); ss<-readout("saved_draw_parent_scores.csv")
# The component chosen for a diagnostic union maximizes the unweighted full-covariance
# predictive density on candidate observations. The original labels stay with their
# own component: all seven local projected unions lose predictive fit in both summaries.
out<-lapply(c(8L,9L),function(g){
    p<-ps[ps$micro==g&ps$alternative<=7,]
    h<-p$alternative[which.max(p$mean_log_density)]
    s<-ss[ss$micro==g&ss$alternative<=7,]
    joint<-sg[sg$micro==g&sg$block=="all",]
    p0<-pg[pg$micro==g,]; gc<-p0[p0$parent==h,]
    block<-sg[sg$micro==g&sg$parent==h&startsWith(sg$block,"chronological_"),]
    pts<-readout("posterior_mean_pointwise.csv"); pts<-pts[pts$micro==g & pts$parent==h & pts$role=="micro",]
    stopifnot(max(p0$gain)<0,max(joint$gain)<0,all(block$gain<0),all(pts$gain<0))
    data.frame(micro=g,parent=h,accepted=FALSE,status="retain_unresolved",n_micro=gc$n_micro,
          primary_gain=gc$gain,primary_micro_gain=gc$gain_micro,primary_parent_gain=gc$gain_parent,
          primary_full_mixture_gain=gc$full_mixture_gain_all,
          saved_draw_parent=s$alternative[which.max(s$correlation_fixed_log_posterior_predictive)],
          exact_marginal_composite_parent=s$alternative[which.max(s$exact_marginal_composite_logscore)],
          draw_sensitivity_gain=joint$gain[joint$parent==h],
          draw_block_min=min(block$gain),draw_block_max=max(block$gain),
          best_alternative_gain=max(p0$gain),micro_rows=paste(pts$row,collapse="/"))
})
write.csv(do.call(rbind,out),file.path(o,"parent_choices.csv"),row.names=FALSE);print(do.call(rbind,out))
