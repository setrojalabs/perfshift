source('R/decomposition.R');source('R/applied_extension.R');source('R/applied_points.R')
dat<-readRDS('data/local/applied_analysis.rds');jobs<-list()
for(t in 1:2){d<-if(t==1)dat$d0 else dat$d1;frame<-design_psus(d);for(s in unique(d$strata)){ps<-unique(d$psu[d$strata==s]);nh<-sum(frame$strata==s);if(nh<2)stop('Jackknife requires at least two PSUs per stratum');for(p in ps)jobs[[length(jobs)+1]]<-data.frame(period=t,stratum=s,psu=p,npsu=nh)}}
# Append zero-domain PSUs so existing observed-PSU checkpoint identifiers persist.
for(t in 1:2){d<-if(t==1)dat$d0 else dat$d1;frame<-design_psus(d);miss<-frame[!paste(frame$strata,frame$psu)%in%paste(d$strata,d$psu),,drop=FALSE];if(nrow(miss))for(k in 1:nrow(miss))jobs[[length(jobs)+1]]<-data.frame(period=t,stratum=miss$strata[k],psu=miss$psu[k],npsu=sum(frame$strata==miss$strata[k]))}
jobs<-do.call(rbind,jobs);jobs$id<-seq_len(nrow(jobs));dir.create('results/applied/jackknife_final',showWarnings=FALSE);write.csv(jobs,'results/applied/jackknife_jobs.csv',row.names=FALSE)
run_jack<-function(job){path<-sprintf('results/applied/jackknife_final/replicate_%04d.rds',job$id);if(file.exists(path)){old<-readRDS(path);if(identical(as.numeric(old$job[1,c('period','stratum','psu','npsu')]),as.numeric(job[1,c('period','stratum','psu','npsu')])))return(path);file.rename(path,paste0(path,'.domain_frame_update'))}
 z<-tryCatch({dd<-list(dat$d0,dat$d1);d<-dd[[job$period]];j<-d$strata==job$stratum;d$weight[j]<-d$weight[j]*job$npsu/(job$npsu-1);d$weight[j&d$psu==job$psu]<-0;dd[[job$period]]<-d
  nu<-fit_nuisance(dd[[1]],dd[[2]],dat$X0,dat$X1,K=5,seed=20261102);b<-estimate_cells_point(dd[[1]],dd[[2]],nu);tr<-applied_three_factor(dd[[1]],dd[[2]],nu,b)
  list(two=b$components,three=tr$components,error='')},error=function(e)list(error=conditionMessage(e)))
 z$job<-job;saveRDS(z,path);path}
cl<-parallel::makePSOCKcluster(as.integer(Sys.getenv('SURVEYSHIFT_JACK_WORKERS','6')),outfile='logs/applied_jackknife_workers.log')
parallel::clusterCall(cl,function(root){setwd(root);source('R/decomposition.R');source('R/applied_extension.R');source('R/applied_points.R');NULL},getwd());parallel::clusterExport(cl,c('dat','run_jack'))
parallel::parLapplyLB(cl,split(jobs,seq_len(nrow(jobs))),run_jack,chunk.size=1);parallel::stopCluster(cl)
