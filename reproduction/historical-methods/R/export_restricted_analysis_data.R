# Local author-use data only. The release whitelist excludes data/local entirely.
source('R/prepare_applied.R');source('R/metrics.R')
dat<-readRDS('data/local/applied_analysis.rds');co<-readRDS('data/local/cohorts_1_59_months.rds');train<-split_development(co[[1]])$train;model<-readRDS('data/local/new_locked_model.rds')
train$p<-as.numeric(plogis(make_features(train,model$spec)%*%model$coefficients))
groups<-list(development_2018=train,evaluation_2018=dat$d0,evaluation_2024=dat$d1)
keep<-c('survey_year','psu','strata','weight','y','p','months_since_birth','maternal_age_birth','parity_birth_num','has_previous_birth','preceding_interval_months','child_sex','multiple_birth','neonatal_death','neonatal_death_month0','geography','education_interview','wealth_interview','residence_interview')
out<-lapply(groups,function(x){z<-x[,keep,drop=FALSE];attr(z,'design_psus')<-design_psus(x);z})
out$evaluation_2018$fold<-dat$nu$fold0;out$evaluation_2024$fold<-dat$nu$fold1
saveRDS(out,'data/local/analysis_data_restricted.rds')
cat('Saved restricted author-use data:',paste(vapply(out,nrow,0),collapse=', '),'records by development/evaluation role\n')
