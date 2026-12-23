library(coloc);library(susieR)
options(warn=1)
capture.output(sessionInfo(),file='extra_session.txt')
args=commandArgs(TRUE)
for(g in args){
 set.seed(20261217)
 d=read.csv(paste0(g,'_qc.csv'));d=d[d$status=='keep',]
 n=nrow(d);id=d$rsid.protein
 stopifnot(!anyDuplicated(id),file.size(paste0(g,'.bin'))==8*n*n)
 R=matrix(readBin(paste0(g,'.bin'),'double',n*n,endian='little'),n,n,dimnames=list(id,id))
 stopifnot(max(abs(diag(R)-1))<1e-6,isSymmetric(R))
 for(L in c(2,3)){
 prefix=paste0(g,'_L',L)
 fits=list()
 for(t in c('ibs','protein')){
  z=setNames(d[[paste0('z_',t)]],id)
  N=if(t=='ibs')407993 else unique(d$N)
  cat(prefix,t,n,N,max(abs(z)),date(),'\n');flush.console()
  fit=tryCatch(susie_rss(z=z,R=R,n=N,L=L,coverage=.95,min_abs_corr=.5,estimate_residual_variance=FALSE,max_iter=100),error=function(e){print(e);NULL})
  if(is.null(fit))next
  fit=coloc:::annotate_susie(fit,id,R)
  fits[[t]]=fit
  cs=fit$sets$cs
  print(data.frame(g,t,L,converged=fit$converged,iter=fit$niter,ncs=length(cs)))
  if(length(cs))print(fit$sets$purity)
  saveRDS(fit,paste0(prefix,'_',t,'.rds'))
 }
 if(length(fits)==2 && all(sapply(fits,function(f) f$converged))){
  res=coloc.susie(fits$protein,fits$ibs,p1=1e-4,p2=1e-4,p12=1e-5)
  print(if(is.list(res)&&!is.null(res$summary))res$summary else res)
  saveRDS(res,paste0(prefix,'_coloc.rds'))
 }
 }
 rm(R);gc()
}

