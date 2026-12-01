source('R/decomposition.R')
set.seed(102);n<-180;p<-sample(c(.05,.1,.2,.6),n,replace=TRUE);y<-rbinom(n,1,p);w<-rexp(n);w<-w/sum(w)
fit<-metric_law(p,w*y,w*(1-y));K<-outer(p,p,function(x,y)(x>y)+.5*(x==y))
exact<-as.numeric(t(w*y)%*%K%*%(w*(1-y)))/(sum(w*y)*sum(w*(1-y)))
stopifnot(abs(fit$estimate['auc']-exact)<1e-12)
q<-c(.25,.35,.40);p<-c(.05,.15,.45);m<-c(.02,.20,.70)
base<-metric_law(p,q*m,q*(1-m));eps<-1e-6
for(i in 1:3){dq<--q;dq[i]<-dq[i]+1;z<-metric_law(p,(q+eps*dq)*m,(q+eps*dq)*(1-m));num<-(z$estimate-base$estimate)/eps;ana<-colSums((base$ga*m+base$gb*(1-m))*dq);stopifnot(max(abs(num-ana))<2e-3)}
d0<-data.frame(weight=rep(1,600),psu=rep(1:60,each=10),strata=rep(1:6,each=100),p=plogis(rnorm(600,-2,.6)));d0$y<-rbinom(600,1,d0$p)
d1<-d0;d1$y<-rbinom(600,1,d1$p);d1$psu<-d1$psu+1000
nu<-list(e=rep(.5,1200),m0=c(d0$p,d1$p),m1=c(d0$p,d1$p))
r<-estimate_cells(d0,d1,nu)
stopifnot(max(abs(r$components['case_mix',]+r$components['outcome',]-r$components['delta',]))<1e-12)
stopifnot(min(eigen(r$covariance,symmetric=TRUE,only.values=TRUE)$values)>-1e-9)
cat('Metric, tie, gradient, covariance and decomposition identity tests passed.\n')
