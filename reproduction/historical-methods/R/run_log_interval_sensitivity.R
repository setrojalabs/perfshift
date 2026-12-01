# Retrospective numerical-stability sensitivity; the primary analysis is retained.
# Same score, covariate information and bootstrap seeds; only nuisance features
# for the positive interval change from v,v^2,v^3 to log1p(v) and its powers.
source('R/decomposition.R');source('R/prepare_applied.R');source('R/applied_extension.R');source('R/applied_points.R')
dat<-readRDS('data/local/applied_analysis.rds')
log_features<-function(d,spec){X<-make_features(d,spec,TRUE);v<-log1p(X[,'preceding_interval_months']);X[,'preceding_interval_months']<-v;X[,'preceding_interval_months_sq']<-v^2;X[,'preceding_interval_months_cube']<-v^3;X}
X0<-log_features(dat$d0,dat$spec);X1<-log_features(dat$d1,dat$spec);nu<-fit_nuisance(dat$d0,dat$d1,X0,X1,K=5,seed=20261102);point<-estimate_cells_point(dat$d0,dat$d1,nu);three<-applied_three_factor(dat$d0,dat$d1,nu,point)
dir.create('results/applied/log_interval_bootstrap',showWarnings=FALSE)
saveRDS(list(two=point$components,three=three$components,cells=point$cells),'results/applied/log_interval_point.rds')
one<-function(b){path<-sprintf('results/applied/log_interval_bootstrap/replicate_%04d.rds',b);if(file.exists(path))return(path)
 out<-tryCatch({d0<-rescale_bootstrap(dat$d0,20270000+2*b);d1<-rescale_bootstrap(dat$d1,20270001+2*b);nu<-fit_nuisance(d0,d1,X0,X1,K=5,seed=20261102);p<-estimate_cells_point(d0,d1,nu);t<-applied_three_factor(d0,d1,nu,p);list(two=p$components,three=t$components,error='')},error=function(e)list(error=conditionMessage(e)))
 out$replicate<-b;saveRDS(out,path);path}
cl<-parallel::makePSOCKcluster(as.integer(Sys.getenv('SURVEYSHIFT_LOG_WORKERS','4')),outfile='logs/log_interval_bootstrap_workers.log')
parallel::clusterCall(cl,function(root){setwd(root);source('R/decomposition.R');source('R/applied_extension.R');source('R/applied_points.R');NULL},getwd());parallel::clusterExport(cl,c('dat','X0','X1','one'))
parallel::parLapplyLB(cl,1:1000,one,chunk.size=1);parallel::stopCluster(cl)
