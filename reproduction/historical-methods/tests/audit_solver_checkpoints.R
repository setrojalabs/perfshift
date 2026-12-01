source('R/cell_engine.R');source('R/three_factor.R');source('R/simulation_dgm.R');source('R/cell_fast.R')
root<-'results/simulation/production';grid<-read.csv(paste0(root,'/scenario_grid.csv'));worlds<-readRDS(paste0(root,'/population_truths.rds'));streams<-readRDS(paste0(root,'/rng_streams.rds'));rows<-list()
for(id in grid$id){file<-sprintf('%s/scenario_%02d_batch_001.rds',root,id);if(!file.exists(file))next
 old<-readRDS(file)$records[[1]];w<-worlds[[id]];ds<-cache_cell_design(sample_world(w,grid$npsu[id],streams[[(id-1)*2000+old$replicate]]));spec<-simulation_specifications(w)
 for(j in seq_along(spec)){s<-spec[[j]];nu<-cell_nuisance(ds,s$r,s$m);base<-NULL
  for(k in 1:4){fit<-tryCatch(if(k==4)cell_three_factor(ds,w$p,nu,base) else cell_estimate(ds,w$p,nu,method=c('dr','om','ipw')[k]),error=function(e)e)
   if(inherits(fit,'error')){rows[[length(rows)+1]]<-data.frame(id,specification=names(spec)[j],method=k,max_est_error=NA,max_se_error=NA,error=conditionMessage(fit));next}
   if(k==1)base<-fit;rows[[length(rows)+1]]<-data.frame(id,specification=names(spec)[j],method=k,max_est_error=max(abs(fit$components-old$estimate[j,k,,])),max_se_error=max(abs(fit$se-old$se[j,k,,])),error='')
  }
 }
 cat('Audited scenario',id,'\n');flush.console()
}
out<-do.call(rbind,rows);write.csv(out,'audit/calibration_checkpoint_equivalence.csv',row.names=FALSE);print(summary(out[,c('max_est_error','max_se_error')]));stopifnot(all(out$max_est_error<1e-6,na.rm=TRUE),all(out$max_se_error<1e-6,na.rm=TRUE))
