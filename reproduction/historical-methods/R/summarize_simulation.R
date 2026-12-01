source('R/performance_summary.R');args<-commandArgs(TRUE);phase<-if(length(args))args[1] else 'pilot';root<-paste0('results/simulation/',phase)
grid<-read.csv(paste0(root,'/scenario_grid.csv'));worlds<-readRDS(paste0(root,'/population_truths.rds'));tables<-list();failures<-list()
expected<-if(phase=='production')2000L else 200L
for(id in grid$id){files<-list.files(root,pattern=sprintf('^scenario_%02d_batch_[0-9]{3}\\.rds$',id),full.names=TRUE)
 if(length(files)!=ceiling(expected/25))stop('Incomplete configuration ',id,': ',length(files),' batches; expected ',ceiling(expected/25))
 batches<-lapply(files,readRDS);if(any(vapply(batches,function(x)x$scenario!=id,TRUE)))stop('Wrong configuration in checkpoint')
 records<-unlist(lapply(batches,`[[`,'records'),recursive=FALSE);replicates<-vapply(records,`[[`,0L,'replicate')
 if(length(records)!=expected||anyDuplicated(replicates)||!setequal(replicates,seq_len(expected)))stop('Missing or duplicate replicates in configuration ',id)
 R<-length(records);dims<-dim(records[[1]]$estimate);est<-array(unlist(lapply(records,`[[`,'estimate')),c(dims,R));se<-array(unlist(lapply(records,`[[`,'se')),c(dims,R));namespec<-dimnames(records[[1]]$estimate)[[1]];namemethod<-dimnames(records[[1]]$estimate)[[2]];metrics<-dimnames(records[[1]]$estimate)[[4]]
 for(j in 1:5)for(k in 1:4){tr<-if(k==4)worlds[[id]]$three_truth else worlds[[id]]$truth;comps<-rownames(tr);err<-vapply(records,function(z)z$errors[j,k],character(1));failures[[length(failures)+1]]<-data.frame(id,specification=namespec[j],method=namemethod[k],attempted=R,failed=sum(nzchar(err)),messages=paste(unique(err[nzchar(err)]),collapse=' | '))
  for(c in 1:3)for(m in 1:11){perf<-performance_one(est[j,k,c,m,],se[j,k,c,m,],tr[c,m],R,2*(grid$npsu[id]-40));note<-''
   if(namemethod[k]=='ipw'&&comps[c]=='case_mix'&&grid$scenario[id]%in%c('S0','S2','S3','S6')&&namespec[j]%in%c('both_correct','outcome_wrong'))note<-'Constant-ratio benchmark imposes zero case mix'
   if(namemethod[k]=='three_factor'&&comps[c]=='structure'&&metrics[m]%in%c('prevalence','oe','citl'))note<-'Population structure component is identically zero for this metric'
   if(namemethod[k]%in%c('dr','om')&&comps[c]=='case_mix'&&metrics[m]%in%c('citl','calibration_intercept','slope')&&grid$locked[id]=='correct'&&grid$scenario[id]%in%c('S0','S2','S6')&&namespec[j]%in%c('both_correct','ratio_wrong'))note<-'Zero first-order variation at the calibrated common-covariate-law reference'
   if(namemethod[k]%in%c('dr','om')&&comps[c]=='case_mix'&&metrics[m]=='oe'&&grid$locked[id]=='correct'&&grid$scenario[id]%in%c('S0','S6')&&namespec[j]%in%c('both_correct','ratio_wrong'))note<-'Zero first-order variation of O/E at the common correct-risk reference'
   tables[[length(tables)+1]]<-cbind(data.frame(id,specification=namespec[j],method=namemethod[k],component=comps[c],metric=metrics[m],regularity_note=note),perf)
  }
 }
}
tab<-merge(grid,do.call(rbind,tables),by='id');write.csv(tab,paste0(root,'/performance_summary.csv'),row.names=FALSE);write.csv(do.call(rbind,failures),paste0(root,'/failure_summary.csv'),row.names=FALSE)
print(subset(tab,method=='dr'&specification%in%c('both_correct','ratio_wrong','outcome_wrong')&metric=='auc'&component=='case_mix',select=c(scenario,specification,attempted,bias,standardized_bias,coverage,coverage_mcse)))
