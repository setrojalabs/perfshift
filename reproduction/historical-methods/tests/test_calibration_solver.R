source('R/metrics.R');set.seed(20261110);err<-numeric(200)
for(i in 1:200){q<-rexp(20);q<-q/sum(q);p<-sample(c(.05,.2,.4,.7),20,TRUE);m<-runif(20,.05,.8);runif(20,-.02,.02)
 z<-cbind(1,qlogis(p));b<-calibration_root(z,q*m,q)
 ref<-glm.fit(z,m,weights=q,family=quasibinomial(),control=glm.control(epsilon=1e-11,maxit=100))$coefficients
 err[i]<-max(abs(b-ref))}
stopifnot(max(err)<1e-7);write.csv(data.frame(check='calibration_vs_binomial_glm',cases=200,max_error=max(err)),'audit/calibration_solver_check.csv',row.names=FALSE)
cat('Damped calibration roots agree with independent GLM fit\n')
