source('R/metrics.R')
p<-c(.1,.7);P<-c(.4,.6);mu<-.3;bounds<-calibration_moment_bounds(p,P,mu)
stopifnot(max(abs(bounds-mu*qlogis(p)))<1e-12)
A<-c(.31,-.01);tau<-sum(A*qlogis(p));stopifnot(tau<bounds[1],sum(A)==mu)
# The AUC can lie in its ordinary range even though calibration is infeasible.
mid<-c(.2,.7);auc<-(sum(A*mid)-mu^2/2)/(mu*(1-mu));stopifnot(auc>0,auc<1)
set.seed(245);for(i in 1:200){p<-sort(runif(8,.01,.9));P<-rexp(8);P<-P/sum(P);m<-runif(8,.02,.8);A<-P*m;mu<-sum(A);tau<-sum(A*qlogis(p));bounds<-calibration_moment_bounds(p,P,mu);stopifnot(tau>bounds[1],tau<bounds[2]);Z<-cbind(1,qlogis(p));b<-calibration_root(Z,A,P);stopifnot(max(abs(colSums(Z*(A-P*plogis(as.numeric(Z%*%b))))))<1e-8)}
write.csv(data.frame(check=c('two_support_bounds','signed_measure_infeasible_but_auc_in_range','positive_law_roots'),passed=TRUE,cases=c(1,1,200)),'audit/calibration_feasibility_checks.csv',row.names=FALSE)
cat('Calibration moment bounds and 200 interior roots verified\n')
