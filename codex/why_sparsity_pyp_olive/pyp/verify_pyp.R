args<-commandArgs(TRUE)
repo<-normalizePath(args[1]);out<-normalizePath(args[2])
r<-function(f) read.csv(f,check.names=FALSE,stringsAsFactors=FALSE)
m<-r(file.path(out,"pyp_model.csv"));t<-r(file.path(out,"pyp_truths.csv"))
tr<-r(file.path(out,"pyp_trace.csv"));pc<-r(file.path(out,"pyp_partitions.csv"))
prior<-r(file.path(out,"prior_pmf.csv"))
old<-r(file.path(repo,"codex","candidate_b_reassessment","results","rs_chain_support.csv"))
base<-m[m$setting=="learned",]; get_key<-function(x) paste(x$p,x$data_seed,x$fit_seed)
ix<-match(get_key(base),get_key(old));stopifnot(!anyNA(ix),length(unique(get_key(base)))==4L,
 max(abs(base$macro_F1-old$penalized_macro_F1[ix]))<1e-10,max(abs(base$micro_F1-old$penalized_micro_F1[ix]))<1e-10,
 nrow(m)==20L,nrow(t)==60L,nrow(tr)==4000L,nrow(pc)==3000L,min(m$private_recovered)==9L,
 max(m$max_slice)<80L,all(m$cap_hit==0))
stopifnot(max(abs(aggregate(probability~N+setting,prior,sum)$probability-1))<1e-10)
cat("Verified 16 fixed plus 4 learned results, archived learned F1, 4000 draws, 3000 memberships, normalized prior PMFs.\n")
