source('R/metrics.R');d<-readRDS('data/local/applied_analysis.rds');p3<-readRDS('results/applied/three_factor_point.rds');jobs<-read.csv('results/applied/jackknife_jobs.csv');f<-list.files('results/applied/jackknife_final',pattern='[.]rds$',full.names=TRUE)
if(length(f)!=nrow(jobs))stop('Jackknife not complete');z<-lapply(f,readRDS);errors<-vapply(z,`[[`,'','error');write.csv(data.frame(id=vapply(z,function(x)x$job$id,0),error=errors),'results/applied/jackknife_failures.csv',row.names=FALSE)
if(any(nzchar(errors)))stop('Jackknife has failed replicates; inspect failures before inference')
rows<-list();df<-sum(vapply(list(d$d0,d$d1),design_df,0))
for(typ in c('two','three')){point<-if(typ=='two')d$out$dr$components else p3$components;A<-t(vapply(z,function(x)as.numeric(x[[typ]]),numeric(length(point))));G<-vapply(z,function(x)paste(x$job$period,x$job$stratum,sep='_'),'');cv<-matrix(0,ncol(A),ncol(A))
 for(g in unique(G)){v<-A[G==g,,drop=FALSE];n<-nrow(v);v<-sweep(v,2,colMeans(v));cv<-cv+(n-1)/n*crossprod(v)}
 se<-matrix(sqrt(diag(cv)),nrow(point),dimnames=dimnames(point));for(cmp in rownames(point))for(m in colnames(point))rows[[length(rows)+1]]<-data.frame(decomposition=typ,component=cmp,metric=m,estimate=point[cmp,m],se=se[cmp,m],lower=point[cmp,m]-qt(.975,df)*se[cmp,m],upper=point[cmp,m]+qt(.975,df)*se[cmp,m])
 saveRDS(cv,paste0('results/applied/jackknife_covariance_',typ,'.rds'))
}
write.csv(do.call(rbind,rows),'results/applied/jackknife_components.csv',row.names=FALSE)
