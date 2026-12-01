source('R/performance_summary.R');root<-'results/simulation/design_comparison';f<-list.files(root,pattern='^scenario_[12]_rep_[0-9]+[.]rds$',full.names=TRUE);if(length(f)!=4000)stop('All 4000 design-comparison replicates required')
records<-lapply(f,readRDS);ids<-as.integer(sub('.*scenario_([12])_rep_.*','\\1',f));rows<-fails<-list()
for(id in 1:2){rec<-records[ids==id];err<-vapply(rec,`[[`,'','error');fails[[id]]<-data.frame(scenario=c('S4','S6')[id],attempted=length(rec),failed=sum(nzchar(err)),messages=paste(unique(err[nzchar(err)]),collapse=' | '));good<-rec[!nzchar(err)];truth<-good[[1]]$truth
 for(m in c('weighted_design','weighted_iid','unweighted'))for(cmp in rownames(truth))for(metric in colnames(truth)){
  ef<-if(m=='unweighted')'naive' else 'weighted';sf<-switch(m,weighted_design='weighted_se',weighted_iid='iid_se',unweighted='naive_se')
  x<-vapply(good,function(z)z[[ef]][cmp,metric],0);se<-vapply(good,function(z)z[[sf]][cmp,metric],0)
  rows[[length(rows)+1]]<-cbind(data.frame(scenario=c('S4','S6')[id],method=m,component=cmp,metric=metric),performance_one(x,se,truth[cmp,metric],length(rec),720))
 }
}
write.csv(do.call(rbind,rows),paste0(root,'/performance_summary.csv'),row.names=FALSE);write.csv(do.call(rbind,fails),paste0(root,'/failure_summary.csv'),row.names=FALSE)
print(subset(do.call(rbind,rows),metric=='auc'&component=='case_mix'))
