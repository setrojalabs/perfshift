source('R/metrics.R');set.seed(20261110);errors<-numeric(200)
for(i in 1:200){q<-rexp(20);q<-q/sum(q);p<-sample(c(.05,.2,.4,.7),20,TRUE);m<-runif(20,.05,.8);delta<-runif(20,-.02,.02);A<-q*m;Ad<-A+q*delta
 theta<-metric_law(p,A,q-A)$estimate['auc'];thetad<-metric_law(p,Ad,q-Ad)$estimate['auc'];mu<-sum(A);dm<-sum(Ad-A)
 Fmid<-vapply(p,function(z)sum(q*(p<z))+.5*sum(q*(p==z)),0);da<-sum(Fmid*(Ad-A))
 exact<-(da-(mu+theta*(1-2*mu))*dm+(theta-.5)*dm^2)/((mu+dm)*(1-mu-dm));errors[i]<-thetad-theta-exact
}
stopifnot(max(abs(errors))<1e-12);write.csv(data.frame(check='exact_auc_remainder',max_error=max(abs(errors)),cases=length(errors)),'audit/exact_auc_remainder_check.csv',row.names=FALSE)
q<-c(.25,.35,.4);p<-c(.05,.15,.45);m<-c(.02,.2,.7)
val<-vapply(c(0,log(1.3)),function(delta){mm<-plogis(qlogis(m)+delta);metric_law(p,q*mm,q*(1-mm))$estimate['auc']},0)
write.csv(data.frame(logit_shift=c(0,log(1.3)),auc=val),'audit/pure_level_auc_example.csv',row.names=FALSE)
cat('Exact AUC remainder identity verified; pure-level AUC values:',val,'\n')
