source('R/cell_engine.R');source('R/three_factor.R');source('R/simulation_dgm.R')
old_est<-cell_estimate;old_three<-cell_three_factor;source('R/cell_fast.R')
rows<-list()
for(n in c(400,1400))for(sc in c('S0','S4','S6')){
 w<-simulation_world(sc);d<-sample_world(w,n,seed=20261107);dc<-cache_cell_design(d);sp<-simulation_specifications(w)
 for(nm in names(sp)){nu<-cell_nuisance(d,sp[[nm]]$r,sp[[nm]]$m)
  for(m in c('dr','om','ipw','three')){
   oldtime<-system.time(a<-if(m=='three')old_three(d,w$p,nu)else old_est(d,w$p,nu,method=m))[3]
   newtime<-system.time(b<-if(m=='three')cell_three_factor(dc,w$p,nu)else cell_estimate(dc,w$p,nu,method=m))[3]
   err<-max(abs(a$components-b$components),abs(a$covariance-b$covariance),abs(unlist(a$psu_influence)-unlist(b$psu_influence)))
   stopifnot(err<1e-10)
   rows[[length(rows)+1]]<-data.frame(npsu=n,scenario=sc,spec=nm,method=m,max_error=err,old_seconds=oldtime,new_seconds=newtime)
  }
 }
}
out<-do.call(rbind,rows);write.csv(out,'audit/optimization_equivalence.csv',row.names=FALSE);print(aggregate(cbind(old_seconds,new_seconds)~npsu,out,sum));cat('All optimized influences and covariances agree\n')
