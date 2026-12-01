source('R/decomposition.R');source('R/applied_extension.R')
d<-readRDS('data/local/applied_analysis.rds');files<-list.files('results/applied/bootstrap_final',pattern='^replicate_[0-9]+[.]rds$',full.names=TRUE)
if(length(files)!=1000L)stop('All 1000 bootstrap files are required')
boot<-lapply(files,readRDS);failure<-vapply(boot,function(z)nzchar(z$error),logical(1))
write.csv(data.frame(replicate=seq_along(boot),error=vapply(boot,`[[`,'','error')),'results/applied/bootstrap_failures.csv',row.names=FALSE)
b<-boot[!failure];if(length(b)<950)stop('Fewer than 950 usable bootstrap replicates')
df<-sum(vapply(list(d$d0,d$d1),design_df,0));crit<-qt(.975,df)
summarize<-function(point,rep,method,type){rows<-list();for(cmp in rownames(point))for(metric in colnames(point)){
  v<-vapply(rep,function(x)x[cmp,metric],0);est<-point[cmp,metric];se<-sd(v);qq<-quantile(v,c(.025,.975));qq90<-qt(.95,df)*se
  rows[[length(rows)+1]]<-data.frame(method=method,decomposition=type,component=cmp,metric=metric,estimate=est,se=se,lower=est-crit*se,upper=est+crit*se,percentile_lower=qq[1],percentile_upper=qq[2],bootstrap_bias=mean(v)-est,p_value=2*pt(-abs(est/se),df),lower90=est-qq90,upper90=est+qq90,df=df,replicates=length(v))}
 do.call(rbind,rows)}
out<-do.call(rbind,lapply(c('dr','om','ipw'),function(m)summarize(d$out[[m]]$components,lapply(b,function(z)z$components[[m]]),m,'two')))
out$p_holm_secondary<-NA_real_;j<-which(out$method=='dr'&out$component%in%c('case_mix','outcome')&out$metric!='auc');out$p_holm_secondary[j]<-p.adjust(out$p_value[j],'holm')
out$auc_equivalent_002<-ifelse(out$metric=='auc',out$lower90>-.02&out$upper90<.02,NA)
out$auc_tost_p_002<-ifelse(out$metric=='auc',pmax(pt((out$estimate+.02)/out$se,df,lower.tail=FALSE),pt((out$estimate-.02)/out$se,df)),NA)
write.csv(out,'results/applied/bootstrap_components.csv',row.names=FALSE)
point3<-readRDS('results/applied/three_factor_point.rds');three<-summarize(point3$components,lapply(b,`[[`,'three'),'tilt','three');write.csv(three,'results/applied/bootstrap_three_factor.csv',row.names=FALSE)
for(m in c('dr','om','ipw','three_factor')){
 point<-if(m=='three_factor')point3$components else d$out[[m]]$components
 reps<-if(m=='three_factor')lapply(b,function(z)z$three) else lapply(b,function(z)z$components[[m]])
 A<-t(vapply(reps,as.numeric,numeric(length(point))));labels<-as.vector(outer(rownames(point),colnames(point),paste,sep=':'));colnames(A)<-labels;cv<-cov(A)
 stopifnot(min(eigen(cv,symmetric=TRUE,only.values=TRUE)$values)>-1e-9)
 saveRDS(list(point=point,covariance=cv,replicates=nrow(A),degrees_of_freedom=df),paste0('results/applied/bootstrap_covariance_',m,'.rds'))
}
cells<-summarize(d$out$dr$cells,lapply(b,function(z)z$cells$dr),'dr','cells');write.csv(cells,'results/applied/bootstrap_cells.csv',row.names=FALSE)
# Familywise band over the six case-mix/outcome net-benefit contrasts.
j<-which(out$method=='dr'&out$component%in%c('case_mix','outcome')&grepl('^nb_',out$metric));sel<-out[j,]
Z<-sapply(seq_len(nrow(sel)),function(k)(vapply(b,function(z)z$components$dr[sel$component[k],sel$metric[k]],0)-sel$estimate[k])/sel$se[k])
crit_sim<-unname(quantile(apply(abs(Z),1,max),.95));sel$simultaneous_lower<-sel$estimate-crit_sim*sel$se;sel$simultaneous_upper<-sel$estimate+crit_sim*sel$se;sel$simultaneous_critical<-crit_sim
write.csv(sel,'results/applied/net_benefit_simultaneous.csv',row.names=FALSE)
# Aggregate descriptive and overlap summaries only; no participant rows exported.
X0<-d$X0;X1<-d$X1;w0<-normal_weights(d$d0);w1<-normal_weights(d$d1);r<-d$nu$e[seq_len(nrow(d$d0))]/(1-d$nu$e[seq_len(nrow(d$d0))]);wt<-w0*r;wt<-wt/sum(wt)
mn<-function(X,w)colSums(X*w);mu0<-mn(X0,w0);mu1<-mn(X1,w1);mut<-mn(X0,wt);sdpool<-sqrt((mn(X0^2,w0)-mu0^2+mn(X1^2,w1)-mu1^2)/2)
balance<-data.frame(feature=colnames(X0),mean0=mu0,mean1=mu1,transported_mean0=mut,smd=(mu1-mu0)/sdpool,transported_smd=(mu1-mut)/sdpool)
write.csv(balance,'results/applied/covariate_balance.csv',row.names=FALSE)
histrows<-list();breaks<-seq(0,1,by=.01)
for(t in 1:2){dd<-if(t==1)d$d0 else d$d1;w<-normal_weights(dd);g<-findInterval(dd$p,breaks,rightmost.closed=TRUE)
 for(k in 1:100)histrows[[length(histrows)+1]]<-data.frame(year=c(2018,2024)[t],lower=breaks[k],upper=breaks[k+1],n=sum(g==k),weighted_mass=sum(w[g==k]),weighted_events=sum(w[g==k]*dd$y[g==k]))}
write.csv(do.call(rbind,histrows),'results/applied/score_histogram.csv',row.names=FALSE)
jsonlite::write_json(list(attempted=length(boot),successful=length(b),failed=sum(failure),degrees_of_freedom=df,net_benefit_max_critical=crit_sim,interval='Wald using refitted PSU-bootstrap standard error and survey t critical value'), 'results/applied/bootstrap_summary.json',pretty=TRUE,auto_unbox=TRUE)
print(out[out$method=='dr'&out$metric%in%c('auc','slope','citl'),c('component','metric','estimate','lower','upper','auc_equivalent_002')])
