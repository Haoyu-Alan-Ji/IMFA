args<-commandArgs(TRUE)
z<-file.path(args[1],"codex","candidate_b_reassessment","inputs_and_fits.zip")
out<-args[2]
names <- unzip(z,list=TRUE)$Name
pick <- grep("^(data/B_p(60|240)_d(3101|3102)|rs/rs_p(60|240)_d(3101|3102)_s700)[.]rds$",names,value=TRUE)
stopifnot(length(pick)==8L)
unzip(z,files=pick,exdir=out)
for (p in c(60,240)) for (ds in c(3101,3102)) {
 d<-readRDS(file.path(out,"data",sprintf("B_p%d_d%d.rds",p,ds)))
 a<-readRDS(file.path(out,"rs",sprintf("rs_p%d_d%d_s700.rds",p,ds)))
 stopifnot(identical(a$hash,digest::digest(d$X,algo="sha256",serializeVersion=2L)),
           a$settings$learn_alpha,a$settings$learn_discount,a$settings$kappa==0)
 cat(p,ds,a$hash,"learned seconds",a$elapsed_sec,"\n")
}
