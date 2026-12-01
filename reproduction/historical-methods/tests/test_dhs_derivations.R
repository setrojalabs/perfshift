source('R/prepare_applied.R');old<-readRDS('data/local/cohorts_1_59_months.rds');new<-prepare_raw()
stopifnot(isTRUE(all.equal(old,new,check.attributes=TRUE)))
write.csv(data.frame(check='clean_regeneration_of_corrected_cohorts',identical=TRUE,n2018=nrow(new[[1]]),n2024=nrow(new[[2]])),'audit/corrected_cohort_regeneration.csv',row.names=FALSE)
cat('Standalone harmonization exactly reproduces both corrected cohorts\n')
