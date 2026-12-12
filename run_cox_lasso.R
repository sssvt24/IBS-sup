Sys.setlocale('LC_CTYPE','Chinese_China.utf8')
options(warn=1)
suppressPackageStartupMessages({library(data.table);library(survival);library(glmnet);library(pROC)})
setDTthreads(2)
root<-'C:/Users/wmh/Desktop/py/ibs_reanalysis_20261110';out<-file.path(root,'cox');dir.create(out,showWarnings=FALSE)
jobs<-commandArgs(trailingOnly=TRUE);if(!length(jobs))jobs<-c('1','2','3','4','corrected4','correctedOct4')
metadata_job<-'2'%in%jobs||length(jobs)>1
cat('Reading exported protein matrix and imputed covariates\n')
p<-fread('D:/chabuhou_xie and dan/danbai_chabuhou.csv');cov<-fread('D:/chabuhou_xie and dan/xiebian_chabuhou.csv')
ep<-fread(file.path(root,'cohort/reconstructed_endpoints_local.csv'))
stopifnot(!anyDuplicated(p$eid),!anyDuplicated(cov$eid),!anyDuplicated(ep$eid))
cov<-cov[match(p$eid,eid)];ep<-ep[match(p$eid,eid)];stopifnot(identical(p$eid,cov$eid),identical(p$eid,ep$eid))
proteins<-setdiff(names(p),'eid');X<-as.matrix(p[,..proteins]);storage.mode(X)<-'double';rm(p);gc()
for(nm in c('entry_date','death_date','lost_date','first_index_IBS_date','earliest_IBS_date'))ep[,(nm):=as.IDate(get(nm))]
ep[,original_event:=as.integer(!is.na(first_index_IBS_date))]
# Reconstruct the original source-code rule: cases use first indexed K58 record;
# non-cases use 2022-12-31 or their death/loss date. Original case flag was not censored.
raw_end<-pmin(ep$death_date,ep$lost_date,na.rm=TRUE)
end_non<-raw_end
end_non[is.na(end_non)|!is.finite(end_non)]<-as.IDate('2022-12-31')
original_idx<-rep(seq_len(nrow(ep)),pmax(1L,ep$n_IBS_records))
original_dates<-as.IDate(unlist(lapply(ep$all_IBS_dates,function(s)if(is.na(s)||s=='') NA_character_ else strsplit(s,';',fixed=TRUE)[[1]])))
original_events<-as.integer(!is.na(original_dates))
case_end<-pmin(raw_end[original_idx],original_dates,na.rm=TRUE)
case_end[is.na(raw_end[original_idx])]<-as.IDate('2022-10-31')
original_times<-(ifelse(original_events==1,as.integer(case_end),as.integer(end_non[original_idx]))-as.integer(ep$entry_date[original_idx]))/365.25
ep[,original_time:=original_times[match(eid,ep$eid[original_idx])]]
cohortaudit<-data.table(n=nrow(ep),events_original=sum(ep$original_event),events_corrected=sum(ep$dec2022_event),prevalent_earliest=sum(ep$prevalent_earliest),duplicates=anyDuplicated(ep$eid),nonpositive_time=sum(ep$original_time<=0,na.rm=TRUE),missing_time=sum(is.na(ep$original_time)))
cohortaudit[,`:=`(source_rule_rows=length(original_idx),source_rule_event_rows=sum(original_events),cases_using_admin_instead_of_event_date=sum(original_events==1&is.na(raw_end[original_idx])))]
if(metadata_job)fwrite(cohortaudit,file.path(out,'cohort_counts.csv'));print(cohortaudit)
covars2<-c('gender','age_0','ethnicity_0','discoast_0','education_cleaned','tdi','Employment.status','household_income')
covars3<-c(covars2,'smoking_status_0','drinking_status_0','BMI_category','score_diet','physical_activity','score_pattern')
covars4<-c(covars3,'diabetes.x','Cardiovascular.disease.y','hypertension.x')
covsets<-list(character(),covars2,covars3,covars4)
# Baseline descriptive statistics from the exact exported analysis rows.
base<-list()
for(v in setdiff(names(cov),'eid')) {
 x<-cov[[v]]
 if(is.numeric(x)&&v%in%c('age_0','discoast_0','tdi')) {
  for(g in c(-1,0,1)) {a<-x[if(g==-1)rep(TRUE,length(x)) else ep$original_event==g];base[[length(base)+1]]<-data.table(variable=v,level='continuous',group=g,n=sum(!is.na(a)),mean=mean(a,na.rm=TRUE),sd=sd(a,na.rm=TRUE),median=median(a,na.rm=TRUE),percent=NA_real_)}
 } else {
  for(g in c(-1,0,1)) {a<-x[if(g==-1)rep(TRUE,length(x)) else ep$original_event==g];tt<-table(a,useNA='ifany');base[[length(base)+1]]<-data.table(variable=v,level=names(tt),group=g,n=as.integer(tt),mean=NA_real_,sd=NA_real_,median=NA_real_,percent=100*as.integer(tt)/length(a))}
 }
}
if(metadata_job)fwrite(rbindlist(base),file.path(out,'Table_S1_recomputed_descriptives.csv'))
designs<-lapply(covsets,function(v) {
 if(!length(v))return(matrix(numeric(0),nrow(cov),0))
 model.matrix(reformulate(v),data=as.data.frame(cov),na.action=na.pass)[,-1,drop=FALSE]
})
cov_initial<-function(model,scenario) {
 z<-designs[[model]];if(!ncol(z))return(NULL)
 if(scenario=='original'){z<-z[original_idx,,drop=FALSE];tt<-original_times;ev<-original_events;keep<-rep(TRUE,length(tt))}else{tt<-if(scenario=='correctedOct')ep$oct2022_time else ep$dec2022_time;ev<-if(scenario=='correctedOct')ep$oct2022_event else ep$dec2022_event;keep<-!ep$prevalent_earliest}
 keep<-keep&is.finite(tt)&tt>0&complete.cases(z)
 f<-suppressWarnings(coxph.fit(x=z[keep,,drop=FALSE],y=Surv(tt[keep],ev[keep]),strata=NULL,offset=rep(0,sum(keep)),init=NULL,control=coxph.control(),weights=rep(1,sum(keep)),method='efron',rownames=NULL,resid=FALSE))
 c(0,ifelse(is.finite(f$coefficients),f$coefficients,0))
}
initial_original<-lapply(1:4,function(m)cov_initial(m,'original'))
initial_corrected<-cov_initial(4,'corrected')
initial_oct<-cov_initial(4,'correctedOct')
fit_one<-function(j,model,scenario='original') {
 z<-designs[[model]];xx<-cbind(X[,j],z)
 if(scenario=='original'){xx<-xx[original_idx,,drop=FALSE];tt<-original_times;ev<-original_events;keep<-rep(TRUE,length(original_idx))}else{tt<-if(scenario=='correctedOct')ep$oct2022_time else ep$dec2022_time;ev<-if(scenario=='correctedOct')ep$oct2022_event else ep$dec2022_event;keep<-!ep$prevalent_earliest}
 keep<-keep&is.finite(tt)&tt>0&complete.cases(xx)
 warns<-character()
 init<-if(scenario=='original')initial_original[[model]]else if(scenario=='correctedOct')initial_oct else initial_corrected
 fit<-tryCatch(withCallingHandlers(coxph.fit(x=xx[keep,,drop=FALSE],y=Surv(tt[keep],ev[keep]),strata=NULL,offset=rep(0,sum(keep)),init=init,control=coxph.control(),weights=rep(1,sum(keep)),method='efron',rownames=NULL,resid=FALSE),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
 if(inherits(fit,'error'))return(data.table(protein=proteins[j],n=sum(keep),events=sum(ev[keep]),b=NA_real_,se=NA_real_,p=NA_real_,warnings=conditionMessage(fit)))
 b<-fit$coefficients[1];se<-sqrt(fit$var[1,1]);data.table(protein=proteins[j],n=sum(keep),events=sum(ev[keep]),b=b,se=se,p=2*pnorm(-abs(b/se)),HR=exp(b),lower=exp(b-1.96*se),upper=exp(b+1.96*se),warnings=paste(unique(warns),collapse=';'))
}
# Benchmark target estimates before committing to all-protein fitting.
bench<-rbindlist(lapply(1:4,function(m)rbindlist(lapply(match(c('hgf','hpgds'),proteins),function(j)cbind(model=m,fit_one(j,m))))))
oldbenchfile<-file.path(out,'target_benchmark.csv')
if(file.exists(oldbenchfile)){
 oldbench<-fread(oldbenchfile);chk<-merge(bench,oldbench,by=c('model','protein'),suffixes=c('_warm','_cold'))
 stopifnot(max(abs(chk$b_warm-chk$b_cold),na.rm=TRUE)<1e-6,max(abs(chk$se_warm-chk$se_cold),na.rm=TRUE)<1e-6)
}
if(metadata_job)fwrite(bench,file.path(out,'target_benchmark.csv'));print(bench)
for(m in intersect(1:4,as.integer(jobs[grepl('^[1-4]$',jobs)]))) {
 dest<-file.path(out,paste0('original_model',m,'_rerun.csv'))
 if(file.exists(dest))next
 t0<-proc.time()[3];ans<-vector('list',length(proteins))
 for(j in seq_along(proteins)) {
  ans[[j]]<-fit_one(j,m)
  if(j%%100==0)cat('Cox model',m,j,'/',length(proteins),'elapsed',round(proc.time()[3]-t0),'sec\n')
  if(j%%100==0)fwrite(rbindlist(ans[seq_len(j)]),file.path(out,paste0('model',m,'_checkpoint.csv')))
 }
 ans<-rbindlist(ans);ans[,FDR:=p.adjust(p,'BH')];fwrite(ans,dest)
}
# Refit the final model after correcting first-vs-earliest event ascertainment.
for(variant in intersect(jobs,c('corrected4','correctedOct4'))) {
 dest<-file.path(out,if(variant=='corrected4')'corrected_endpoint_model4.csv'else'corrected_endpoint_Oct2022_model4.csv')
 if(!file.exists(dest)) {
  ans<-vector('list',length(proteins))
  for(j in seq_along(proteins)){ans[[j]]<-fit_one(j,4,if(variant=='corrected4')'corrected'else'correctedOct');if(j%%100==0){cat(variant,j,'\n');fwrite(rbindlist(ans[seq_len(j)]),file.path(out,paste0(variant,'_checkpoint.csv')))}}
  ans<-rbindlist(ans);ans[,FDR:=p.adjust(p,'BH')];fwrite(ans,dest)
 }
}
if('corrected4'%in%jobs)saveRDS(list(proteins=proteins,ep=ep,cov=cov,X=X),file.path(out,'analysis_cache_local.rds'),compress=FALSE)
cat('Cox fits completed\n')
capture.output(sessionInfo(),file=file.path(out,paste0('sessionInfo_',paste(jobs,collapse='_'),'.txt')))
