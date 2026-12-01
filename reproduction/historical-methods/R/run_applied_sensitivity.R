source('R/decomposition.R');source('R/prepare_applied.R');source('R/applied_extension.R')
dat<-readRDS('data/local/applied_analysis.rds');cases<-list()
run_case<-function(name,d0=dat$d0,d1=dat$d1,X0=NULL,X1=NULL,learner='glm',trim=NULL){
 if(is.null(X0)){X0<-make_features(d0,dat$spec,TRUE);X1<-make_features(d1,dat$spec,TRUE)}
 start<-proc.time()[3];res<-tryCatch({nu<-fit_nuisance(d0,d1,X0,X1,K=5,seed=20261102,learner=learner);fit<-estimate_cells(d0,d1,nu,trim=trim);tr<-applied_three_factor(d0,d1,nu,fit);list(two=fit$components,three=tr$components,error='',n0=nrow(d0),n1=nrow(d1))},error=function(e)list(error=conditionMessage(e)))
 res$seconds<-proc.time()[3]-start;saveRDS(res,paste0('results/applied/sensitivity_',name,'.rds'));cat(name,res$error,'seconds',res$seconds,'\n');flush.console();res}
co<-readRDS('data/local/cohorts_1_59_months.rds');train<-split_development(co[[1]])$train;exspec<-feature_spec(train,extended=TRUE)
cases$extended_case_mix<-run_case('extended_case_mix',X0=make_features(dat$d0,exspec,TRUE),X1=make_features(dat$d1,exspec,TRUE))
cases$ratio_trim_01_99<-run_case('ratio_trim_01_99',trim=c(.01,.99))
cases$ratio_trim_05_95<-run_case('ratio_trim_05_95',trim=c(.05,.95))
cases$day_0_27<-run_case('day_0_27',d0=transform(subset(dat$d0,!is.na(neonatal_death)),y=neonatal_death),d1=transform(subset(dat$d1,!is.na(neonatal_death)),y=neonatal_death))
cases$window_1_23<-run_case('window_1_23',d0=subset(dat$d0,months_since_birth<24),d1=subset(dat$d1,months_since_birth<24))
complete<-function(d){vars<-c('maternal_age_birth','parity_birth_num','child_sex','multiple_birth');keep<-complete.cases(d[,vars])&(d$has_previous_birth=='No'|is.finite(d$preceding_interval_months));keep[is.na(keep)]<-FALSE;d[keep,]}
cases$complete_case<-run_case('complete_case',d0=complete(dat$d0),d1=complete(dat$d1))
trim_design<-function(d){b<-quantile(d$weight,c(.01,.99));d$weight<-pmin(b[2],pmax(b[1],d$weight));d}
cases$trim_design_weights<-run_case('trim_design_weights',d0=trim_design(dat$d0),d1=trim_design(dat$d1))
# A different learner is an exploratory sensitivity, not a claimed parametric theorem.
cases$forest_nuisance<-run_case('forest_nuisance',learner='ranger')
rows<-list();for(nm in names(cases)){z<-cases[[nm]];if(nzchar(z$error))next;for(typ in c('two','three'))for(cmp in rownames(z[[typ]]))rows[[length(rows)+1]]<-data.frame(sensitivity=nm,decomposition=typ,component=cmp,metric=colnames(z[[typ]]),estimate=z[[typ]][cmp,],n0=z$n0,n1=z$n1)}
write.csv(do.call(rbind,rows),'results/applied/sensitivity_components.csv',row.names=FALSE)
