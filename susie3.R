library(coloc);library(susieR)
options(warn=1)
# Local copies only. Skip products below 1e-30 for dense LD matvecs.
E=new.env(parent=asNamespace("susieR"))
for(nm in c("susie_rss","susie_suff_stat","update_each_effect_ss","get_objective_ss","Eloglik_ss","get_ER2_ss")){
 fn=get(nm,asNamespace("susieR"));environment(fn)=E;E[[nm]]=fn
}
E[["%*%"]]=function(x,y){
 if(is.matrix(x)&&nrow(x)>1000&&is.null(dim(y))&&length(y)==ncol(x)){
  i=which(abs(y)>1e-30)
  if(length(i)==0)return(matrix(0,nrow(x),1))
  if(length(i)<ncol(x)/3)return(x[,i,drop=FALSE]%*%y[i])
 }
 if(is.matrix(y)&&nrow(y)>1000&&is.matrix(x)&&nrow(x)<30&&ncol(x)==nrow(y)){
  return(t(vapply(seq_len(nrow(x)),function(j){
   i=which(abs(x[j,])>1e-30)
   if(!length(i))return(numeric(ncol(y)))
   as.vector(x[j,i]%*%y[i,,drop=FALSE])
  },numeric(ncol(y)))))
 }
 x%*%y
}
for(g in commandArgs(TRUE)){
 set.seed(20261217)
 d=read.csv(paste0(g,'_qc.csv'));d=d[d$status=='keep',]
 n=nrow(d);id=d$rsid.protein
 R=matrix(readBin(paste0(g,'.bin'),'double',n*n,endian='little'),n,n,dimnames=list(id,id))
 for(L in c(5,10)){
 p=paste0(g,"_L",L);path=paste0(p,"_protein.rds")
 old=readRDS(path);if(old$converged)next
 cat(p,date(),"\n")
 fit=E$susie_rss(z=setNames(d$z_protein,id),R=R,n=unique(d$N),L=L,coverage=.95,min_abs_corr=.5,estimate_residual_variance=FALSE,max_iter=1500)
 delta=max(abs(fit$elbo[1:100]-old$elbo))
 cat("max ELBO diff",delta,"converged",fit$converged,"iter",fit$niter,"CS",length(fit$sets$cs),date(),"\n")
 stopifnot(is.finite(delta),delta<1e-4)
 fit=coloc:::annotate_susie(fit,id,R)
 saveRDS(fit,paste0(p,"_extended.rds"))
 if(fit$converged){
 res=coloc.susie(fit,readRDS(paste0(p,'_ibs.rds')),p1=1e-4,p2=1e-4,p12=1e-5)
 saveRDS(res,paste0(p,"_coloc.rds"));print(res)
 }
 }
}
