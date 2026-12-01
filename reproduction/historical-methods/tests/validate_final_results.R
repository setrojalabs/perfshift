source('R/metrics.R')
d<-readRDS('data/local/applied_analysis.rds');b<-read.csv('results/applied/bootstrap_components.csv');j<-read.csv('results/applied/jackknife_components.csv');s<-read.csv('results/applied/sensitivity_components.csv');bs<-jsonlite::read_json('results/applied/bootstrap_summary.json',simplifyVector=TRUE)
stopifnot(bs$attempted==1000,bs$successful>=950,bs$successful+bs$failed==1000)
for(m in c('dr','om','ipw')){q<-subset(b,method==m);point<-d$out[[m]]$components;cv<-readRDS(paste0('results/applied/bootstrap_covariance_',m,'.rds'));stopifnot(cv$replicates==bs$successful,cv$degrees_of_freedom==1678)
 for(i in 1:nrow(q)){name<-paste(q$component[i],q$metric[i],sep=':');stopifnot(abs(q$estimate[i]-point[q$component[i],q$metric[i]])<1e-10,abs(q$se[i]^2-cv$covariance[name,name])<1e-10)}
 stopifnot(max(abs(point['delta',]-point['case_mix',]-point['outcome',]))<1e-10)
}
for(i in which(j$decomposition=='two'))stopifnot(abs(j$estimate[i]-d$out$dr$components[j$component[i],j$metric[i]])<1e-10)
q<-subset(s,sensitivity=='complete_case'&decomposition=='two');for(i in 1:nrow(q))stopifnot(abs(q$estimate[i]-d$out$dr$components[q$component[i],q$metric[i]])<1e-9)
errors<-read.csv('results/applied/bootstrap_failures.csv')$error;stopifnot(sum(!is.na(errors)&nzchar(errors))==bs$failed)
errors<-read.csv('results/applied/jackknife_failures.csv')$error;stopifnot(all(is.na(errors)|errors==''))
ls<-jsonlite::read_json('results/applied/log_interval_summary.json',simplifyVector=TRUE);stopifnot(ls$attempted==1000,ls$successful==999,ls$failed==1)
lp<-readRDS('results/applied/log_interval_point.rds');lc<-read.csv('results/applied/log_interval_components.csv')
for(type in c('two','three')){cv<-readRDS(paste0('results/applied/log_interval_covariance_',type,'.rds'));point<-lp[[type]];q<-subset(lc,decomposition==type);stopifnot(cv$replicates==999,cv$degrees_of_freedom==1678,max(abs(cv$point-point))<1e-12,min(eigen(cv$covariance,symmetric=TRUE,only.values=TRUE)$values)>-1e-8)
 for(i in 1:nrow(q)){k<-which(outer(rownames(point),colnames(point),paste,sep=':')==paste(q$component[i],q$metric[i],sep=':'));stopifnot(abs(q$estimate[i]-point[k])<1e-10,abs(q$se[i]^2-cv$covariance[k,k])<1e-10)}
}
sim<-read.csv('results/simulation/production/performance_summary.csv');stopifnot(length(unique(sim$id))==36,all(sim$attempted==2000))
fail<-read.csv('results/simulation/production/failure_summary.csv');stopifnot(nrow(fail)==720,all(fail$attempted==2000))
cmp<-read.csv('results/simulation/design_comparison/failure_summary.csv');stopifnot(nrow(cmp)==2,all(cmp$attempted==2000),all(cmp$failed==0))
for(f in c(list.files('R',pattern='[.]R$',full.names=TRUE),list.files('tests',pattern='[.]R$',full.names=TRUE)))parse(f)
cat('Final aggregate estimates, covariance diagonals, additivity, complete-case equality, replication counts and R syntax validated\n')
