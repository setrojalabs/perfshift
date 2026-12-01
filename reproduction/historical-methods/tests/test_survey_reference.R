source('R/decomposition.R');d<-readRDS('data/local/applied_analysis.rds');rows<-list()
for(t in 1:2){x<-if(t==1)d$d0 else d$d1;frame<-design_psus(x);miss<-frame[!paste(frame$strata,frame$psu)%in%paste(x$strata,x$psu),,drop=FALSE];x$L<-qlogis(x$p);x$brier<-(x$y-x$p)^2;x$domain<-TRUE;x<-x[c('psu','strata','weight','y','L','brier','domain')]
 if(nrow(miss)){zero<-data.frame(psu=miss$psu,strata=miss$strata,weight=1,y=0,L=0,brier=0,domain=FALSE);x<-rbind(x,zero)}
 design<-survey::svydesign(ids=~psu,strata=~strata,weights=~weight,nest=TRUE,data=x);design<-subset(design,domain)
 means<-survey::svymean(~y+brier,design);cal<-survey::svyglm(y~L,design=design,family=quasibinomial(),control=glm.control(epsilon=1e-12,maxit=100));cit<-survey::svyglm(y~offset(L),design=design,family=quasibinomial(),control=glm.control(epsilon=1e-12,maxit=100))
 # Re-evaluate the IRLS information at the converged coefficients: glm retains
 # the previous iteration's working weights in its QR factorization.
 cal<-survey::svyglm(y~L,design=design,family=quasibinomial(),start=coef(cal),control=glm.control(epsilon=1e-12,maxit=100));cit<-survey::svyglm(y~offset(L),design=design,family=quasibinomial(),start=coef(cit),control=glm.control(epsilon=1e-12,maxit=100))
 refs<-c(prevalence=coef(means)[1],brier=coef(means)[2],calibration_intercept=coef(cal)[1],slope=coef(cal)[2],citl=coef(cit)[1]);names(refs)<-c('prevalence','brier','calibration_intercept','slope','citl')
 vars<-c(diag(vcov(means)),diag(vcov(cal)),diag(vcov(cit)));names(vars)<-names(refs);cell<-if(t==1)'00' else '11';idx<-match(names(refs),colnames(d$out$dr$cells))+(if(t==1)0 else 33)
 ours<-d$out$dr$cells[cell,names(refs)];ourv<-diag(d$out$dr$cell_covariance)[idx]
 for(i in seq_along(refs))rows[[length(rows)+1]]<-data.frame(period=c(2018,2024)[t],metric=names(refs)[i],estimate=ours[i],survey_estimate=refs[i],variance=ourv[i],survey_variance=vars[i],estimate_error=ours[i]-refs[i],variance_error=ourv[i]-vars[i])
}
out<-do.call(rbind,rows);write.csv(out,'audit/survey_package_reference_checks.csv',row.names=FALSE);stopifnot(max(abs(out$estimate_error))<1e-7,max(abs(out$variance_error))<1e-7);print(out);cat('Observed metric estimates and design variances agree with survey package\n')
cat('svyROC available:',requireNamespace('svyROC',quietly=TRUE),'\n')
