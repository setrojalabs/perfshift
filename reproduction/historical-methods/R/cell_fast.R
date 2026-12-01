# Algebraic regrouping of PSU influences. Each nuisance training score contributes
# to every other evaluation fold; combine its support coefficients before
# multiplying by PSU counts. No statistical approximation is introduced.
new_coefficients <- function(J,M,K) lapply(1:2,function(t)lapply(1:K,function(k)list(N=matrix(0,J,M),Y=matrix(0,J,M))))
cache_cell_design <- function(ds,K=5) lapply(ds,function(d){
 d$cache<-list(size=rowSums(d$N),strata=lapply(unique(d$strata),function(s)which(d$strata==s)))
 d$cache$folds<-lapply(1:K,function(k){j<-which(d$fold==k);N<-Matrix::Matrix(d$N[j,,drop=FALSE],sparse=TRUE);Y<-Matrix::Matrix(d$Y[j,,drop=FALSE],sparse=TRUE);list(j=j,N=N,Y=Y,NY=cbind(N,Y))})
 d$cache$weights<-d$w;d$cache$weighted<-lapply(1:K,function(k){j<-d$cache$folds[[k]]$j;list(N=colSums(d$N[j,,drop=FALSE]*d$w[j]),Y=colSums(d$Y[j,,drop=FALSE]*d$w[j]))});d})
cell_nuisance <- function(ds,Xr,Xm,K=5) {
 weighted<-lapply(ds,function(d){if(!is.null(d$cache)&&identical(d$cache$weights,d$w))d$cache$weighted else lapply(1:K,function(k){j<-d$fold==k;list(N=colSums(d$N[j,,drop=FALSE]*d$w[j]),Y=colSums(d$Y[j,,drop=FALSE]*d$w[j]))})})
 totals<-lapply(weighted,function(x)list(N=Reduce(`+`,lapply(x,`[[`,'N')),Y=Reduce(`+`,lapply(x,`[[`,'Y'))))
 stats<-lapply(1:2,function(t){T<-sum(totals[[t]]$N);lapply(weighted[[t]],function(x)list(N=x$N/T,Y=x$Y/T))})
 nq<-fits<-list()
 for(k in 1:K){s<-lapply(1:2,function(t){tr<-weighted[[t]][-k];N<-Reduce(`+`,lapply(tr,`[[`,'N'));Y<-Reduce(`+`,lapply(tr,`[[`,'Y'));T<-sum(N);list(N=N/T,Y=Y/T,fraction=T/sum(totals[[t]]$N))})
  fr<-cell_glm(s[[1]]$N+s[[2]]$N,s[[2]]$N,Xr);fm<-lapply(1:2,function(t)cell_glm(s[[t]]$N,s[[t]]$Y,Xm[[t]]))
  nq[[k]]<-list(r=exp(pmax(-20,pmin(20,as.numeric(fr$X%*%fr$coef)))),m=lapply(fm,`[[`,'mu'));fits[[k]]<-list(r=fr,m=fm,training=s)
 }
 list(nu=nq,stats=stats,fits=fits)
}
evaluate_coefficients <- function(ds,coef,K) {
 U<-lapply(1:2,function(t){d<-ds[[t]];u<-matrix(0,nrow(d$N),ncol(coef[[t]][[1]]$N))
  if(is.null(d$cache)){for(k in 1:K){j<-d$fold==k;c<-coef[[t]][[k]];u[j,]<-d$N[j,,drop=FALSE]%*%c$N+d$Y[j,,drop=FALSE]%*%c$Y};size<-rowSums(d$N)}
  else {for(k in 1:K){z<-d$cache$folds[[k]];c<-coef[[t]][[k]];u[z$j,]<-if(!is.null(z$NY))as.matrix(z$NY%*%rbind(c$N,c$Y)) else as.matrix(z$N%*%c$N+z$Y%*%c$Y)};size<-d$cache$size}
  T<-sum(size*d$w);center<-colSums(u*d$w)/T;(u-size%o%center)*d$w/T})
 U
}
contrast_covariance <- function(ds,scores,C,M) {
 cv<-matrix(0,nrow(C)*M,nrow(C)*M)
 for(t in 1:2){u<-matrix(0,nrow(ds[[t]]$N),nrow(C)*M)
  for(i in seq_len(nrow(C))){j<-((i-1)*M+1):(i*M);for(k in seq_len(ncol(C)))if(C[i,k]!=0)u[,j]<-u[,j]+C[i,k]*scores[[k]][[t]]}
  indices<-if(is.null(ds[[t]]$cache))lapply(unique(ds[[t]]$strata),function(s)which(ds[[t]]$strata==s)) else ds[[t]]$cache$strata
  for(j in indices){z<-u[j,,drop=FALSE];n<-nrow(z);if(n<2)stop('Lonely simulation stratum');z<-sweep(z,2,colMeans(z));cv<-cv+n/(n-1)*crossprod(z)}
 }
 cv
}
cell_estimate <- function(ds,p,nuis,adjust_nuisance=TRUE,method='dr',K=5) {
 J<-length(p);est<-allU<-list();st<-nuis$stats
 for(a in 1:2)for(b in 1:2){nm<-paste0(a-1,b-1);P<-Reduce(`+`,lapply(st[[a]],`[[`,'N'));A<-numeric(J)
  if(a==b)A<-Reduce(`+`,lapply(st[[a]],`[[`,'Y')) else for(k in 1:K){m<-nuis$nu[[k]]$m[[b]];r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r
   if(method=='dr')A<-A+st[[a]][[k]]$N*m+r*(st[[b]][[k]]$Y-st[[b]][[k]]$N*m)
   if(method=='om')A<-A+st[[a]][[k]]$N*m
   if(method=='ipw')A<-A+r*st[[b]][[k]]$Y
  }
  if(a!=b&&method=='ipw'){P<-Reduce(`+`,lapply(1:K,function(k){r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r;r*st[[b]][[k]]$N}));norm_ipw<-sum(P);A<-A/norm_ipw;P<-P/norm_ipw}
  mt<-metric_law(p,A,P-A);est[[nm]]<-mt$estimate;h<-mt$ga-mt$gb;M<-ncol(h);cf<-new_coefficients(J,M,K)
  for(k in 1:K){m<-nuis$nu[[k]]$m[[b]];r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r
   if(a==b){cf[[a]][[k]]$N<-mt$gb;cf[[a]][[k]]$Y<-h;next}
   fm<-nuis$fits[[k]]$m[[b]];fr<-nuis$fits[[k]]$r;train<-nuis$fits[[k]]$training
   Gm<-Gr<-NULL
   if(method%in%c('dr','om')){
    cf[[a]][[k]]$N<-cf[[a]][[k]]$N+mt$gb+h*m
    Gm<-crossprod(fm$X,h*((st[[a]][[k]]$N-if(method=='dr')r*st[[b]][[k]]$N else 0)*m*(1-m)))
   }
   if(method=='dr'){
    cf[[b]][[k]]$Y<-cf[[b]][[k]]$Y+h*r;cf[[b]][[k]]$N<-cf[[b]][[k]]$N-h*(r*m)
    Gr<-crossprod(fr$X,h*((if(a==2)1 else -1)*r*(st[[b]][[k]]$Y-st[[b]][[k]]$N*m)))
   }
   if(method=='ipw'){
    center<-colSums(mt$ga*A+mt$gb*(P-A));gB<-sweep(mt$gb,2,center)
    cf[[b]][[k]]$Y<-cf[[b]][[k]]$Y+h*r/norm_ipw;cf[[b]][[k]]$N<-cf[[b]][[k]]$N+gB*r/norm_ipw
    Gr<-crossprod(fr$X,(h*st[[b]][[k]]$Y+gB*st[[b]][[k]]$N)*((if(a==2)1 else -1)*r/norm_ipw))
   }
   if(adjust_nuisance){
    if(!is.null(Gm)){cy<-fm$X%*%(fm$inv%*%Gm)/train[[b]]$fraction;cn<--cy*m
     for(kk in setdiff(1:K,k)){cf[[b]][[kk]]$Y<-cf[[b]][[kk]]$Y+cy;cf[[b]][[kk]]$N<-cf[[b]][[kk]]$N+cn}}
    if(!is.null(Gr))for(t in 1:2){score<-fr$X*(t-1-fr$mu);score<-sweep(score,2,colSums(score*train[[t]]$N));cn<-score%*%(fr$inv%*%Gr)/train[[t]]$fraction
     for(kk in setdiff(1:K,k))cf[[t]][[kk]]$N<-cf[[t]][[kk]]$N+cn}
   }
  }
  allU[[nm]]<-evaluate_coefficients(ds,cf,K)
 }
 E<-do.call(rbind,est);C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5));co<-C%*%E
 cv<-contrast_covariance(ds,allU,C,ncol(E))
 list(cells=E,components=co,se=matrix(sqrt(pmax(0,diag(cv))),nrow=3,byrow=TRUE,dimnames=dimnames(co)),covariance=cv,psu_influence=allU)
}
cell_three_factor <- function(ds,p,nuis,base=NULL,K=5) {
 if(is.null(base))base<-cell_estimate(ds,p,nuis)
 est<-list('000'=base$cells['00',],'011'=base$cells['01',],'100'=base$cells['10',],'111'=base$cells['11',])
 scores<-list('000'=base$psu_influence[['00']],'011'=base$psu_influence[['01']],'100'=base$psu_influence[['10']],'111'=base$psu_influence[['11']])
 for(a in 1:2)for(l in 1:2){s<-3-l;nm<-paste0(a-1,l-1,s-1);N<-lapply(nuis$stats[[a]],`[[`,'N');ms<-lapply(nuis$nu,function(z)z$m[[s]]);ml<-lapply(nuis$nu,function(z)z$m[[l]])
  target<-sum(vapply(1:K,function(k)sum(N[[k]]*ml[[k]]),numeric(1)))
  root<-uniroot(function(c)sum(vapply(1:K,function(k)sum(N[[k]]*plogis(qlogis(ms[[k]])+c)),numeric(1)))-target,c(-40,40),tol=1e-12)$root
  z<-lapply(ms,function(m)plogis(qlogis(m)+root));A<-Reduce(`+`,lapply(1:K,function(k)N[[k]]*z[[k]]));P<-Reduce(`+`,N)
  mt<-metric_law(p,A,P-A);est[[nm]]<-mt$estimate;h<-mt$ga-mt$gb;M<-ncol(h);cf<-new_coefficients(length(p),M,K)
  D<-Reduce(`+`,lapply(1:K,function(k)N[[k]]*z[[k]]*(1-z[[k]])));hb<-colSums(h*D)/sum(D)
  for(k in 1:K){direct<-mt$gb+h*z[[k]]-(z[[k]]-ml[[k]])%o%hb;cf[[a]][[k]]$N<-cf[[a]][[k]]$N+direct
   fs<-nuis$fits[[k]]$m[[s]];fl<-nuis$fits[[k]]$m[[l]];tr<-nuis$fits[[k]]$training
   Gs<-crossprod(fs$X,sweep(h,2,hb)*(N[[k]]*z[[k]]*(1-z[[k]])));Gl<-crossprod(fl$X,(N[[k]]*ml[[k]]*(1-ml[[k]]))%o%hb)
   for(t in c(s,l)){f<-nuis$fits[[k]]$m[[t]];G<-if(t==s)Gs else Gl;cy<-f$X%*%(f$inv%*%G)/tr[[t]]$fraction;cn<--cy*f$mu
    for(kk in setdiff(1:K,k)){cf[[t]][[kk]]$Y<-cf[[t]][[kk]]$Y+cy;cf[[t]][[kk]]$N<-cf[[t]][[kk]]$N+cn}}
  }
  scores[[nm]]<-evaluate_coefficients(ds,cf,K)
 }
 C<-shapley_three();E<-do.call(rbind,est[colnames(C)]);co<-C%*%E;cv<-contrast_covariance(ds,scores[colnames(C)],C,ncol(E))
 list(cells=E,components=co,se=matrix(sqrt(pmax(0,diag(cv))),nrow=3,byrow=TRUE,dimnames=dimnames(co)),covariance=cv,psu_influence=scores)
}
