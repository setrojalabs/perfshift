source('R/cell_engine.R');source('R/simulation_dgm.R');source('R/three_factor.R');source('R/cell_fast.R')
args<-commandArgs(TRUE);phase<-if(length(args))args[1] else 'pilot';B<-if(phase=='production')2000L else 200L
base<-expand.grid(scenario='S4',icc=c(0,.05,.15),npsu=c(400,1400),prevalence=c(.045,.15),locked=c('correct','misspecified'),stringsAsFactors=FALSE)
extra<-expand.grid(scenario=c('S0','S1','S2','S3','S5','S6'),icc=.05,npsu=400,prevalence=.045,locked=c('correct','misspecified'),stringsAsFactors=FALSE)
grid<-if(phase=='pilot')data.frame(scenario=paste0('S',0:6),icc=.05,npsu=400,prevalence=.045,locked='correct') else rbind(base,extra)
grid$id<-seq_len(nrow(grid));dir.create(paste0('results/simulation/',phase),showWarnings=FALSE);outdir<-paste0('results/simulation/',phase)
write.csv(grid,paste0(outdir,'/scenario_grid.csv'),row.names=FALSE)
worlds<-lapply(seq_len(nrow(grid)),function(i){g<-grid[i,];w<-simulation_world(g$scenario,g$icc,g$prevalence,g$locked);w$three_truth<-three_truth(w);w})
saveRDS(worlds,paste0(outdir,'/population_truths.rds'))
RNGkind("L'Ecuyer-CMRG");set.seed(if(phase=='pilot')827301 else 827302)
streams<-vector('list',nrow(grid)*B);streams[[1]]<-.Random.seed
for(i in 2:length(streams))streams[[i]]<-parallel::nextRNGStream(streams[[i-1]])
saveRDS(streams,paste0(outdir,'/rng_streams.rds'))
jobs<-expand.grid(id=seq_len(nrow(grid)),batch=seq_len(ceiling(B/25)))
run_batch<-function(job){id<-job$id;rr<-((job$batch-1)*25+1):min(B,job$batch*25);path<-sprintf('%s/scenario_%02d_batch_%03d.rds',outdir,id,job$batch)
 if(file.exists(path)){old<-tryCatch(readRDS(path),error=function(e)NULL)
  if(!is.null(old)&&length(old$records)==length(rr)){
   legacy<-is.null(old$implementation)||!grepl('v4',old$implementation)
   retry<-legacy&&any(grepl('Calibration estimating equation failed',unlist(lapply(old$records,`[[`,'errors')),fixed=TRUE))
   if(!retry)return(path);file.rename(path,paste0(path,'.calibration_solver_retry'))
  }else file.rename(path,paste0(path,'.incomplete'))}
 w<-worlds[[id]];specs<-simulation_specifications(w);ans<-vector('list',length(rr));start<-proc.time()[3]
 for(ii in seq_along(rr)){r<-rr[ii];ds<-cache_cell_design(sample_world(w,grid$npsu[id],streams[[(id-1)*B+r]]))
  e<-se<-array(NA_real_,c(5,4,3,11),dimnames=list(names(specs),c('dr','om','ipw','three_factor'),NULL,names(w$truth[1,])));errors<-matrix('',5,4)
  for(j in seq_along(specs)){s<-specs[[j]];nu<-tryCatch(cell_nuisance(ds,s$r,s$m),error=function(e)e)
   if(inherits(nu,'error')){errors[j,]<-conditionMessage(nu);next}
   base_dr<-NULL
   for(k in 1:4){fit<-tryCatch(if(k==4)cell_three_factor(ds,w$p,nu,base=base_dr) else cell_estimate(ds,w$p,nu,method=c('dr','om','ipw')[k]),error=function(e)e)
    if(inherits(fit,'error')){errors[j,k]<-conditionMessage(fit);next};e[j,k,,]<-fit$components;se[j,k,,]<-fit$se;if(k==1)base_dr<-fit
   }
  }
  ans[[ii]]<-list(replicate=r,estimate=e,se=se,errors=errors)
 }
 temp<-paste0(path,'.tmp');saveRDS(list(scenario=id,records=ans,seconds=proc.time()[3]-start,implementation='cached-influence-and-nuisance-damped-calibration-v4-joint-sparse-v5'),temp,compress=TRUE);if(!file.rename(temp,path))stop('Checkpoint rename failed');path
}
workers<-as.integer(Sys.getenv('SURVEYSHIFT_WORKERS','12'));cl<-parallel::makePSOCKcluster(workers,outfile=paste0('logs/simulation_',phase,'_workers.log'));on.exit(parallel::stopCluster(cl),add=TRUE)
parallel::clusterCall(cl,function(root){setwd(root);source('R/cell_engine.R');source('R/simulation_dgm.R');source('R/three_factor.R');source('R/cell_fast.R');NULL},getwd())
parallel::clusterExport(cl,c('worlds','grid','streams','B','outdir','run_batch'))
cat('Starting',phase,nrow(grid),'scenarios',B,'replicates each',workers,'workers\n');flush.console()
paths<-parallel::parLapplyLB(cl,split(jobs,seq_len(nrow(jobs))),run_batch,chunk.size=1)
parallel::stopCluster(cl);cat('Completed',length(paths),'batches\n')
