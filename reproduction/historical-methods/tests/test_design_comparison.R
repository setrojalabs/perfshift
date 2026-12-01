source('R/cell_engine.R');source('R/simulation_dgm.R');source('R/iid_comparison.R');source('R/cell_fast.R')
for(sc in c('S4','S6')){w<-simulation_world(sc);d<-cache_cell_design(sample_world(w,seed=910001));sp<-simulation_specifications(w)$both_correct;nu<-cell_nuisance(d,sp$r,sp$m);weighted<-cell_estimate(d,w$p,nu);iid<-cell_iid_covariance(d,w$p,nu)
 dn<-lapply(d,function(x){x$w[]<-1;x});qs<-lapply(1:2,function(t){alloc<-tabulate(d[[t]]$strata,40);as.numeric((alloc/sum(alloc))%*%w$qh[[t]])});stopifnot(all(vapply(qs,sum,0)>1-1e-10));Xr<-cbind(1,log(qs[[2]]/qs[[1]]));nun<-cell_nuisance(dn,Xr,sp$m);naive<-cell_estimate(dn,w$p,nun)
 stopifnot(all(is.finite(weighted$components)),all(is.finite(iid$se)),all(is.finite(naive$components)));if(sc=='S4')stopifnot(max(abs(weighted$components-naive$components))<1e-9)
 cat(sc,'weighted and naive AUC changes',weighted$components['delta','auc'],naive$components['delta','auc'],'\n')}
cat('Design comparison pipeline passed\n')
