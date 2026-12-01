source('R/cell_engine.R');source('R/three_factor.R');source('R/simulation_dgm.R');source('R/cell_fast.R')
w<-simulation_world();d<-sample_world(w,1400,seed=11220);sp<-simulation_specifications(w)
Rprof('audit/simulation_profile.out',interval=.01)
for(i in 1:3)for(s in sp){nu<-cell_nuisance(d,s$r,s$m);b<-cell_estimate(d,w$p,nu);cell_estimate(d,w$p,nu,method='om');cell_estimate(d,w$p,nu,method='ipw');cell_three_factor(d,w$p,nu,base=b)}
Rprof(NULL);print(head(summaryRprof('audit/simulation_profile.out')$by.self,20))
# Prebuilt sparse counts: exact representation of the same counts.
library(Matrix)
ds<-lapply(d,function(x){x$Ns<-as(x$N,'dgCMatrix');x$Ys<-as(x$Y,'dgCMatrix');x})
old_eval<-evaluate_coefficients
evaluate_coefficients<-function(ds,coef,K){lapply(1:2,function(t){d<-ds[[t]];u<-matrix(0,nrow(d$N),ncol(coef[[t]][[1]]$N));for(k in 1:K){j<-d$fold==k;c<-coef[[t]][[k]];u[j,]<-as.matrix(d$Ns[j,,drop=FALSE]%*%c$N+d$Ys[j,,drop=FALSE]%*%c$Y)};T<-sum(d$N*d$w);center<-colSums(u*d$w)/T;(u-rowSums(d$N)%o%center)*d$w/T})}
nu<-cell_nuisance(d,sp$flexible$r,sp$flexible$m)
t<-system.time(for(i in 1:5)b<-cell_estimate(ds,w$p,nu))[3];evaluate_coefficients<-old_eval
t0<-system.time(for(i in 1:5)a<-cell_estimate(d,w$p,nu))[3]
stopifnot(max(abs(a$covariance-b$covariance))<1e-10);print(c(dense=t0,sparse=t))
