# Raw-data processing uses an audited dependency closure of pure harmonization
# functions. The frozen prior study is not an execution dependency.
prepare_raw <- function() {
 e<-new.env(parent=globalenv());sys.source('R/dhs_derivations.R',e)
 e$CFG<-list(universe=list(birth_window_months=60L,birth_model_most_recent_only=FALSE,postnatal_window_months=24L,postnatal_most_recent_only=TRUE))
 paths<-c(Sys.getenv('NDHS_BR_2018'),Sys.getenv('NDHS_BR_2024'))
 if(any(!nzchar(paths)))stop('Set NDHS_BR_2018 and NDHS_BR_2024 to authorized local DHS recode paths')
 out<-list();counts<-list()
 for(i in 1:2){year<-c(2018,2024)[i];header<-haven::read_dta(paths[i],n_max=0);needed<-names(header)[tolower(names(header))%in%tolower(unlist(e$RAW_CANDIDATES))];raw<-haven::read_dta(paths[i],col_select=tidyselect::all_of(needed));names(raw)<-tolower(names(raw));reg<-e$build_registry(raw,year);d<-e$derive_analysis_variables(raw,reg,year)
   # DHS birth-interval universe: the first birth and its co-twins have no
   # preceding pregnancy. Assign co-twins their common adjusted birth order.
   birth_order<-as.numeric(raw$bord);twin<-as.numeric(raw$b0);j<-is.finite(twin)&twin>1& twin<9
   birth_order[j]<-birth_order[j]-twin[j]+1
   birth_order[!is.finite(birth_order)|birth_order<1|birth_order>20]<-NA_real_
   d$parity_birth_num<-birth_order
   d$has_previous_birth<-factor(ifelse(is.na(birth_order),NA_character_,ifelse(birth_order>1,'Yes','No')),levels=c('No','Yes'))
   interval<-as.numeric(raw$b11)
   bad<-!is.finite(interval)|interval<=0|(is.finite(d$maternal_age_birth)&interval>12*d$maternal_age_birth)
   interval[bad]<-NA_real_
   d$preceding_interval_months<-ifelse(d$has_previous_birth=='Yes',interval,NA_real_)
   keep<-d$months_since_birth>=1&d$months_since_birth<60&!is.na(d$neonatal_death_month0)&is.finite(d$weight)&d$weight>0&!is.na(d$psu)&!is.na(d$strata)
   keep[is.na(keep)]<-FALSE;out[[i]]<-as.data.frame(d[keep,]);out[[i]]$y<-out[[i]]$neonatal_death_month0
   attr(out[[i]],'design_psus')<-unique(data.frame(strata=as.numeric(raw$v022),psu=as.numeric(raw$v021)))
   window<-!is.na(d$months_since_birth)&d$months_since_birth>=1&d$months_since_birth<60;outcome<-window&!is.na(d$neonatal_death_month0);weight<-outcome&is.finite(d$weight)&d$weight>0;design<-weight&!is.na(d$psu)&!is.na(d$strata)
   counts[[i]]<-data.frame(survey=year,raw_n=nrow(raw),window_1_59_n=sum(window),outcome_classified_n=sum(outcome),positive_weight_n=sum(weight),design_complete_n=sum(design),analytic_n=sum(keep),events=sum(out[[i]]$y),psus=length(unique(out[[i]]$psu)),strata=length(unique(out[[i]]$strata)),sha256=digest::digest(paths[i],algo='sha256',file=TRUE))
   write.csv(reg,paste0('audit/new_variable_registry_',year,'.csv'),row.names=FALSE)
 }
 write.csv(do.call(rbind,counts),'audit/new_cohort_flow.csv',row.names=FALSE)
 saveRDS(out,'data/local/cohorts_1_59_months.rds');out
}

feature_spec <- function(train,extended=FALSE) {
 cont<-c('maternal_age_birth','parity_birth_num','preceding_interval_months')
 cats<-c('child_sex','multiple_birth','has_previous_birth')
 if(extended)cats<-c(cats,'geography','education_interview','wealth_interview','residence_interview')
 list(cont=cont,cats=cats,med=vapply(train[cont],median,numeric(1),na.rm=TRUE),levels=lapply(train[cats],function(v)sort(unique(c(as.character(v),'Missing')))))
}
make_features <- function(d,sp,rich=FALSE) {
 z<-matrix(1,nrow(d),1,dimnames=list(NULL,'Intercept'))
 for(nm in sp$cont){v<-d[[nm]];miss<-!is.finite(v);v[miss]<-sp$med[nm];v<-v/c(maternal_age_birth=30,parity_birth_num=4,preceding_interval_months=36)[nm]
   z<-cbind(z,v,as.numeric(miss));colnames(z)[(ncol(z)-1):ncol(z)]<-c(nm,paste0(nm,'_missing'))
   if(rich){z<-cbind(z,v^2,v^3);colnames(z)[(ncol(z)-1):ncol(z)]<-paste0(nm,c('_sq','_cube'))}
 }
 for(nm in sp$cats){v<-as.character(d[[nm]]);v[is.na(v)|!v%in%sp$levels[[nm]]]<-'Missing';for(lev in sp$levels[[nm]][-1]){z<-cbind(z,as.numeric(v==lev));colnames(z)[ncol(z)]<-paste0(nm,'_',lev)}}
 if(rich){z<-cbind(z,z[,'maternal_age_birth']*z[,'parity_birth_num']);colnames(z)[ncol(z)]<-'age_parity'}
 z
}
split_development <- function(d,seed=20261101) {
 set.seed(seed);train<-logical(nrow(d));prob<-numeric(nrow(d))
 for(s in unique(d$strata)){j<-which(d$strata==s);ps<-unique(d$psu[j]);n<-length(ps);nt<-min(n-2,max(1,floor(.7*n)));if(nt<1)stop('Too few PSUs for training and evaluation')
 chosen<-sample(ps,nt);train[j]<-d$psu[j]%in%chosen;prob[j]<-(n-nt)/n}
 ev<-d[!train,];ev$weight<-ev$weight/prob[!train]
 attr(ev,'design_psus')<-unique(ev[c('strata','psu')]);tr<-d[train,];attr(tr,'design_psus')<-unique(tr[c('strata','psu')])
 list(train=tr,evaluation=ev,train_indicator=train,evaluation_probability=prob)
}
