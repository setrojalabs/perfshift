source('R/cell_engine.R');source('R/three_factor.R');source('R/simulation_dgm.R');original_nuisance<-cell_nuisance;source('R/cell_fast.R')
rows<-list()
for(n in c(400,1400))for(sc in c('S0','S4','S6')){w<-simulation_world(sc);d<-sample_world(w,n,seed=20261108);dc<-cache_cell_design(d)
 for(nm in names(simulation_specifications(w))){sp<-simulation_specifications(w)[[nm]];ta<-system.time(a<-original_nuisance(d,sp$r,sp$m))[3];tb<-system.time(b<-cell_nuisance(dc,sp$r,sp$m))[3]
  fa<-cell_estimate(dc,w$p,a);fb<-cell_estimate(dc,w$p,b);err<-max(abs(fa$components-fb$components),abs(fa$covariance-fb$covariance));stopifnot(err<1e-9)
  rows[[length(rows)+1]]<-data.frame(npsu=n,scenario=sc,spec=nm,max_error=err,old_seconds=ta,new_seconds=tb)
 }}
out<-do.call(rbind,rows);write.csv(out,'audit/nuisance_cache_equivalence.csv',row.names=FALSE);print(aggregate(cbind(old_seconds,new_seconds)~npsu,out,sum));cat('Nuisance cache equivalence passed\n')
