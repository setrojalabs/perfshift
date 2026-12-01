source('R/metrics.R');source('R/prepare_applied.R')
dat<-readRDS('data/local/applied_analysis.rds');co<-readRDS('data/local/cohorts_1_59_months.rds');sp<-split_development(co[[1]]);model<-readRDS('data/local/new_locked_model.rds')
write.csv(data.frame(term=names(model$coefficients),coefficient=unname(model$coefficients)),'results/applied/locked_score_coefficients.csv',row.names=FALSE)
saveRDS(list(coefficients=model$coefficients,spec=model$spec),'results/applied/locked_score.rds')
jsonlite::write_json(list(coefficients=as.list(model$coefficients),feature_specification=model$spec,continuous_scaling=list(maternal_age_birth=30,parity_birth_num=4,preceding_interval_months=36),link='logit',split_seed=model$seed,cohort='Births 1-59 months before interview',outcome='Death in month zero',note='Zero coefficients include structurally empty or aliased design columns. No participant identifiers are exported.'),'results/applied/locked_score_specification.json',pretty=TRUE,auto_unbox=TRUE,digits=16)
groups<-list(training_2018=sp$train,evaluation_2018=dat$d0,evaluation_2024=dat$d1)
rows<-lapply(names(groups),function(nm){d<-groups[[nm]];f<-design_psus(d);nh<-table(f$strata);data.frame(group=nm,births=nrow(d),deaths=sum(d$y),weighted_prevalence=sum(normal_weights(d)*d$y),observed_psus=nrow(unique(d[c('strata','psu')])),design_psus=nrow(f),strata=length(nh),minimum_psus_per_stratum=min(nh),maximum_psus_per_stratum=max(nh),design_df=design_df(d))})
write.csv(do.call(rbind,rows),'results/applied/analysis_populations.csv',row.names=FALSE)
rows<-list();for(nm in names(groups)){d<-groups[[nm]];for(v in c(model$spec$cont,model$spec$cats)){j<-if(v=='preceding_interval_months')d$has_previous_birth=='Yes' else rep(TRUE,nrow(d));j[is.na(j)]<-FALSE;rows[[length(rows)+1]]<-data.frame(group=nm,variable=v,eligible=sum(j),structurally_absent=if(v=='preceding_interval_months')sum(d$has_previous_birth=='No') else 0,missing=sum(is.na(d[[v]][j])))}}
write.csv(do.call(rbind,rows),'results/applied/missingness_summary.csv',row.names=FALSE)
rows<-list()
for(v in c('geography','education_interview','wealth_interview','residence_interview')){
 a<-as.character(dat$d0[[v]]);b<-as.character(dat$d1[[v]]);a[is.na(a)]<-'Missing';b[is.na(b)]<-'Missing';lev<-sort(unique(c(a,b)))
 for(z in lev)rows[[length(rows)+1]]<-data.frame(variable=v,category=z,n2018=sum(a==z),n2024=sum(b==z),weight_share2018=sum(normal_weights(dat$d0)[a==z]),weight_share2024=sum(normal_weights(dat$d1)[b==z]),target_unseen_in_2018=sum(a==z)==0&&sum(b==z)>0)
}
write.csv(do.call(rbind,rows),'results/applied/extended_category_overlap.csv',row.names=FALSE)
cat('Exported aggregate cohort, score and missingness metadata\n')
