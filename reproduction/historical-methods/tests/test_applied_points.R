source('R/decomposition.R');source('R/applied_points.R');d<-readRDS('data/local/applied_analysis.rds')
for(m in c('dr','om','ipw')){p<-estimate_cells_point(d$d0,d$d1,d$nu,m);full<-estimate_cells(d$d0,d$d1,d$nu,m);stopifnot(max(abs(p$components-full$components))<1e-12,max(abs(p$components-d$out[[m]]$components))<1e-9)}
cat('Point-only applied estimator agrees with complete estimator\n')
