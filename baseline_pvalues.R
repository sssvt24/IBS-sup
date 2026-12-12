Sys.setlocale('LC_CTYPE','Chinese_China.utf8')
library(data.table)
root<-'C:/Users/wmh/Desktop/py/ibs_reanalysis_20261110'
x<-fread('D:/chabuhou_xie and dan/xiebian_chabuhou.csv');ep<-fread(file.path(root,'cohort/reconstructed_endpoints_local.csv'));ep<-ep[match(x$eid,eid)];g<-as.integer(!is.na(ep$first_index_IBS_date))
ans<-lapply(setdiff(names(x),'eid'),function(v){
 a<-x[[v]]
 if(v%in%c('age_0','discoast_0','tdi')){t<-t.test(a~g,var.equal=TRUE);data.table(variable=v,method='equal_variance_two_sample_t',p=t$p.value,min_expected=NA_real_)}else{tt<-table(a,g);t<-suppressWarnings(chisq.test(tt,correct=FALSE));data.table(variable=v,method='Pearson_chisquare_no_Yates',p=t$p.value,min_expected=min(t$expected))}
})
fwrite(rbindlist(ans),file.path(root,'comparisons/Table_S1_pvalues.csv'))
keep<-!ep$prevalent_earliest;x<-x[keep];g<-ep$dec2022_event[keep]
base<-list();pv<-list()
for(v in setdiff(names(x),'eid')) {
 a<-x[[v]];continuous<-v%in%c('age_0','discoast_0','tdi')
 if(continuous){test<-t.test(a~g,var.equal=TRUE);pv[[length(pv)+1]]<-data.table(variable=v,method='equal_variance_two_sample_t',p=test$p.value)}else{test<-suppressWarnings(chisq.test(table(a,g),correct=FALSE));pv[[length(pv)+1]]<-data.table(variable=v,method='Pearson_chisquare_no_Yates',p=test$p.value)}
 for(group in c(-1,0,1)) {
  b<-a[if(group==-1)rep(TRUE,length(a))else g==group]
  if(continuous)base[[length(base)+1]]<-data.table(variable=v,level='continuous',group=group,n=length(b),mean=mean(b),sd=sd(b),median=median(b),percent=NA_real_)else{tt<-table(factor(b,levels=sort(unique(a))),useNA='ifany');base[[length(base)+1]]<-data.table(variable=v,level=names(tt),group=group,n=as.integer(tt),mean=NA_real_,sd=NA_real_,median=NA_real_,percent=100*as.integer(tt)/length(b))}
 }
}
fwrite(rbindlist(base),file.path(root,'comparisons/Table_S1_corrected_descriptives.csv'))
fwrite(rbindlist(pv),file.path(root,'comparisons/Table_S1_corrected_pvalues.csv'))
