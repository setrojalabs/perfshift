# Exact frequency aggregation of the individual-record sandwich. This deliberately
# omits within-PSU covariance while retaining all nuisance-score contributions.
cell_iid_covariance <- function(ds,p,nu) {
 J<-length(p);pseudo<-list();ratio<-list()
 for(t in 1:2){d<-ds[[t]];ns<-ys<-list();ww<-vv<-fold<-c()
  for(k in 1:5){j<-d$fold==k;events<-colSums(d$Y[j,,drop=FALSE]*d$w[j]);controls<-colSums((d$N[j,,drop=FALSE]-d$Y[j,,drop=FALSE])*d$w[j]);e2<-colSums(d$Y[j,,drop=FALSE]*d$w[j]^2);c2<-colSums((d$N[j,,drop=FALSE]-d$Y[j,,drop=FALSE])*d$w[j]^2)
   ns[[k]]<-rbind(diag(J),diag(J));ys[[k]]<-rbind(diag(J),matrix(0,J,J));ww<-c(ww,events,controls);vv<-c(vv,e2,c2);fold<-c(fold,rep(k,2*J))}
  pseudo[[t]]<-list(N=do.call(rbind,ns),Y=do.call(rbind,ys),w=ww,strata=rep(1,length(ww)),fold=fold);ratio[[t]]<-ifelse(ww>0,vv/ww^2,0)
 }
 if(exists('cache_cell_design',mode='function'))pseudo<-cache_cell_design(pseudo)
 fit<-cell_estimate(pseudo,p,nu);allcv<-matrix(0,44,44)
 for(t in 1:2){U<-do.call(cbind,lapply(fit$psu_influence,`[[`,t));allcv<-allcv+crossprod(U,U*ratio[[t]])}
 C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5));T<-kronecker(C,diag(11));cv<-T%*%allcv%*%t(T)
 list(covariance=cv,se=matrix(sqrt(pmax(0,diag(cv))),3,byrow=TRUE,dimnames=dimnames(fit$components)))
}
