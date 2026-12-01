source('R/metrics.R');source('R/simulation_dgm.R');q<-normal_quadrature(61);rows<-list()
for(icc in c(0,.05,.15))for(prev in c(.045,.15))for(s in paste0('S',0:6)){
 w<-simulation_world(s,icc,prev);err<-max(vapply(1:2,function(t)max(abs(as.numeric(plogis(outer(w$eta[[t]],w$sigma*q$x,'+'))%*%q$w)-w$m[[t]])),numeric(1)))
 rows[[length(rows)+1]]<-data.frame(icc,prevalence=prev,scenario=s,max_absolute_difference=err)
}
out<-do.call(rbind,rows);write.csv(out,'audit/quadrature_accuracy.csv',row.names=FALSE);stopifnot(max(out$max_absolute_difference)<1e-9);cat('31 versus 61 node quadrature maximum difference',max(out$max_absolute_difference),'\n')
