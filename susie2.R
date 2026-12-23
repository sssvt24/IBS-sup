library(coloc)
genes=commandArgs(TRUE)
stopifnot(length(genes)>0)
res=csout=qc=abf=members=list()
pdf("Regional_SuSiE.pdf",width=9,height=7,useDingbats=FALSE)
for(g in genes){
 a=read.csv(paste0(g,"_qc.csv"))
 keep=a$status=="keep";d=a[keep,]
 qc[[g]]=as.data.frame(table(gene=g[rep(1,nrow(a))],status=a$status))
 par(mfrow=c(2,1),mar=c(3.4,4.8,3,1),mgp=c(2.2,.7,0),oma=c(2,0,2,0))
 for(sel in c("all","matched")){
  v=if(sel=="all")a else d
  x=with(v,list(snp=key,beta=beta.protein,varbeta=se.protein^2,type="quant",sdY=1))
  y=with(v,list(snp=key,beta=beta.ibs,varbeta=se.ibs^2,type="cc",s=13268/407993,N=407993))
  fit=coloc.abf(x,y,p1=1e-4,p2=1e-4,p12=1e-5)
  abf[[paste(g,sel)]]=data.frame(gene=g,subset=sel,t(fit$summary))
 }
 for(L in (if(g=="HPGDS")c(10,5,3,2) else c(10,5))){
  pref=paste0(g,"_L",L)
  co=if(file.exists(paste0(pref,"_coloc.rds")))readRDS(paste0(pref,"_coloc.rds")) else NULL
  if(!is.null(co$summary))write.csv(co$summary,paste0(pref,"_pairs.csv"),row.names=FALSE)
  for(t in c("protein","ibs")){
   f=readRDS(paste0(pref,"_",t,".rds"));if(t=="protein" && file.exists(paste0(pref,"_extended.rds"))) f=readRDS(paste0(pref,"_extended.rds"))
   s=if(f$converged)f$sets$cs else NULL;id=paste0(pref,t)
   stopifnot(length(f$pip)==nrow(d),identical(colnames(f$lbf_variable),d$rsid.protein))
   p=-abs(a[[paste0("beta.",t)]]/a[[paste0("se.",t)]]);q=p[keep];iy=which.min(p);ix=which.min(q)
   res[[id]]=data.frame(gene=g,L=L,trait=t,full=nrow(a),retained=nrow(d),full_lead=a$rsid.protein[iy],lead_status=a$status[iy],retained_lead=d$rsid.protein[ix],max_abs_z=max(abs(d[[paste0("z_",t)]])),converged=f$converged,iterations=f$niter,CS95=if(f$converged)length(s) else NA_integer_,pairs=if(is.null(co))"fit unavailable" else if(is.null(co$summary))"not estimable" else nrow(co$summary))
   for(j in seq_along(s)){
    h=s[[j]];k=h[which.max(f$pip[h])];name=paste(id,j)
    csout[[name]]=data.frame(gene=g,L=L,trait=t,CS=names(s)[j],size=length(h),min_abs_R=f$sets$purity[j,1],lead=d$rsid.protein[k],position=d$pos.protein[k],PIP=f$pip[k])
    members[[name]]=data.frame(gene=g,L=L,trait=t,CS=names(s)[j],rsid=d$rsid.protein[h],position=d$pos.protein[h],PIP=f$pip[h])
   }
   if(L==10){
    zz=a[[paste0("beta.",t)]]/a[[paste0("se.",t)]]
    yy=(-log(2)-pnorm(-abs(zz),log.p=TRUE))/log(10)
    xx=a$pos.protein/1e6
    plot(xx,yy,col=ifelse(keep,"#15667F99","#BEC6CC88"),pch=16,cex=.5,bty="l",xlab=paste0("GRCh38 chromosome ",a$chrom.protein[1]," (Mb)"),ylab="-log10(P), Wald test",main=paste(if(t=="protein")"Plasma protein" else "IBS (FinnGen R12)"," | ",if(f$converged)paste(length(s),"credible sets") else "fit did not converge",sep=""),ylim=c(0,max(yy)*1.08))
    h=which(keep)[unique(unlist(s))]
    if(length(h))points(xx[h],yy[h],pch=16,cex=.85,col="#B34323")
   }
  }
 }
 mtext(paste0(g,"   |   ",sum(keep)," of ",nrow(a)," shared variants retained for SuSiE"),side=3,outer=T,font=2)
 mtext("Grey: excluded from SuSiE       Blue: retained       Orange: in a 95% credible set (L = 10)",side=1,outer=T,cex=.9)
}
dev.off()
savecsv=function(x,n)write.csv(do.call(rbind,x),paste0(n,'.csv'),row.names=FALSE)
savecsv(res,'SuSiE_summary');savecsv(csout,'Credible_sets');savecsv(members,'CS_members');savecsv(qc,'QC_counts');savecsv(abf,'ABF_comparison')
