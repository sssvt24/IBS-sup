Sys.setlocale('LC_CTYPE','Chinese_China.utf8')
options(warn=1)
suppressPackageStartupMessages({library(data.table);library(glmnet);library(pROC)})
root<-'C:/Users/wmh/Desktop/py/ibs_reanalysis_20261110';out<-file.path(root,'lasso');dir.create(out,showWarnings=FALSE)
s<-fread(file.path(root,'saved_result_audit/cox_model4_protein_BH.csv'))
sets<-list(source_FDR171=s[original_significant==TRUE]$protein,protein_BH40_saved_endpoint=s[FDR_protein_only<.05]$protein)
final<-file.path(root,'cox/corrected_endpoint_model4.csv')
if(file.exists(final))sets$corrected_endpoint_BH<-fread(final)[FDR<.05]$protein
ep<-fread(file.path(root,'cohort/reconstructed_endpoints_local.csv'))
vars<-unique(unlist(sets));p<-fread('D:/chabuhou_xie and dan/danbai_chabuhou.csv',select=c('eid',vars));ep<-ep[match(p$eid,eid)]
old<-fread('D:/ibs_zuxue/差异蛋白筛选/重要蛋白及系数.csv');summary<-list()
set.seed(20261110)
# Stratify by event on unique participants; duplicated rows share fold IDs.
fold_unique<-integer(nrow(ep));ev_unique<-as.integer(!is.na(ep$first_index_IBS_date))
for(g in 0:1){idx<-which(ev_unique==g);fold_unique[idx]<-sample(rep(1:10,length.out=length(idx)))}
for(nm in names(sets)) {
 vv<-sets[[nm]];if(length(vv)<2){summary[[length(summary)+1]]<-data.table(input=nm,choice='NOT_RUN',input_proteins=length(vv),note='Fewer than two proteins pass the fixed Cox FDR threshold; the original multivariable LASSO screening chain cannot be retained.');next}
 if(nm=='source_FDR171') {idx<-rep(seq_len(nrow(ep)),pmax(1L,ep$n_IBS_records));y<-ev_unique[idx]}else{idx<-which(!ep$prevalent_earliest);y<-ep$dec2022_event[idx]}
 X<-scale(as.matrix(p[idx,..vv]));fold<-fold_unique[idx]
 cat(nm,'rows',nrow(X),'proteins',ncol(X),'\n')
 fit<-cv.glmnet(X,y,family='binomial',alpha=1,foldid=fold,keep=TRUE,type.measure='deviance')
 saveRDS(fit,file.path(out,paste0(nm,'_cvfit.rds')))
 for(choice in c('lambda.min','lambda.1se')) {
  co<-as.matrix(coef(fit,s=choice));rr<-data.table(protein=rownames(co),coefficient=as.numeric(co));rr<-rr[protein!='(Intercept)'&coefficient!=0]
  fwrite(rr,file.path(out,paste0(nm,'_',choice,'_selected.csv')))
  j<-which.min(abs(fit$lambda-fit[[choice]]));pr<-as.numeric(predict(fit,newx=X,s=choice,type='response'));oof<-as.numeric(fit$fit.preval[,j]);oof<-plogis(oof)
  summary[[length(summary)+1]]<-data.table(input=nm,choice=choice,n=nrow(X),events=sum(y),input_proteins=ncol(X),selected=nrow(rr),lambda=fit[[choice]],apparent_AUC=as.numeric(auc(roc(y,pr,quiet=TRUE,direction='<'))),OOF_AUC_after_full_sample_screening=as.numeric(auc(roc(y,oof,quiet=TRUE,direction='<'))),overlap_reported94=sum(rr$protein%in%old$Protein),missing_from_reported94=paste(setdiff(old$Protein,rr$protein),collapse=';'))
 }
 if(nm=='source_FDR171') {
  fitround<-glmnet(X,y,family='binomial',alpha=1,lambda=0.00023)
  co<-as.matrix(coef(fitround));rr<-data.table(protein=rownames(co),coefficient=as.numeric(co));fwrite(rr,file.path(out,'source_reported_rounded_lambda_000023.csv'))
 }
}
fwrite(rbindlist(summary,fill=TRUE),file.path(out,'lasso_summary.csv'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('LASSO completed. OOF estimates retain full-sample Cox pre-screening and are NOT an unbiased external validation.\n')
