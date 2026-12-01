source('R/cell_engine.R');source('R/simulation_dgm.R')
w<-simulation_world();specs<-simulation_specifications(w);tim<-system.time({d<-sample_world(w,seed=901);out<-lapply(names(specs),function(nm){s<-specs[[nm]];nu<-cell_nuisance(d,s$r,s$m);fit<-cell_estimate(d,w$p,nu);data.frame(specification=nm,metric=colnames(fit$components),estimate=fit$components['case_mix',],truth=w$truth['case_mix',],se=fit$se['case_mix',])})})
write.csv(do.call(rbind,out),'audit/simulation_pilot_one_replicate.csv',row.names=FALSE);print(tim);cat('NPSU',400,'conditions',length(specs),'\n')
