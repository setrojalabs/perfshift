source('R/cell_engine.R');source('R/simulation_dgm.R');source('R/iid_comparison.R');source('R/cell_fast.R')
B<-2000L;worlds<-lapply(c('S4','S6'),simulation_world);dir.create('results/simulation/design_comparison',showWarnings=FALSE)
RNGkind("L'Ecuyer-CMRG");set.seed(910001);streams<-vector('list',2*B);streams[[1]]<-.Random.seed;for(i in 2:length(streams))streams[[i]]<-parallel::nextRNGStream(streams[[i-1]])
saveRDS(streams,'results/simulation/design_comparison/rng_streams.rds')
one_job<-function(j){id<-j$id;r<-j$r;path<-sprintf('results/simulation/design_comparison/scenario_%d_rep_%04d.rds',id,r)
 if(file.exists(path)){old<-readRDS(path);if(identical(old$error,'non-conformable arguments'))file.rename(path,paste0(path,'.initial_engineering_failure')) else return(path)}
 w<-worlds[[id]];d<-cache_cell_design(sample_world(w,seed=streams[[(id-1)*B+r]]));sp<-simulation_specifications(w)$both_correct
 out<-tryCatch({nu<-cell_nuisance(d,sp$r,sp$m);weighted<-cell_estimate(d,w$p,nu);iid<-cell_iid_covariance(d,w$p,nu)
   dn<-lapply(d,function(x){x$w[]<-1;x});qs<-lapply(1:2,function(t){alloc<-tabulate(d[[t]]$strata,40);as.numeric((alloc/sum(alloc))%*%w$qh[[t]])});Xr<-cbind(1,log(qs[[2]]/qs[[1]]));nun<-cell_nuisance(dn,Xr,sp$m);naive<-cell_estimate(dn,w$p,nun)
   list(weighted=weighted$components,weighted_se=weighted$se,iid_se=iid$se,naive=naive$components,naive_se=naive$se,truth=w$truth,error='')},error=function(e)list(error=conditionMessage(e)))
 saveRDS(out,path);path}
jobs<-expand.grid(id=1:2,r=1:B);cl<-parallel::makePSOCKcluster(as.integer(Sys.getenv('SURVEYSHIFT_COMPARE_WORKERS','4')),outfile='logs/design_comparison_workers.log')
parallel::clusterCall(cl,function(root){setwd(root);source('R/cell_engine.R');source('R/simulation_dgm.R');source('R/iid_comparison.R');source('R/cell_fast.R');NULL},getwd())
parallel::clusterExport(cl,c('worlds','one_job','streams','B'));parallel::parLapplyLB(cl,split(jobs,seq_len(nrow(jobs))),one_job,chunk.size=1);parallel::stopCluster(cl)
