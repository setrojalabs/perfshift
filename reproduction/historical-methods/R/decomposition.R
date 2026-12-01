# Participant-level points. DR linearization below is the direct orthogonal
# formula and requires both nuisances consistent. Applied inferential results
# use full nuisance-refitting bootstrap/jackknife. Comparator uncertainty is
# intentionally left unavailable here; simulation cell_engine.R supplies its
# separate, full parametric nuisance-aware covariance.
source('R/metrics.R')
assign_psu_folds <- function(d,K=5,seed=1) {
 set.seed(seed);id<-interaction(d$strata,d$psu,drop=TRUE);u<-!duplicated(id);keys<-as.character(id[u]);st<-d$strata[u];f<-integer(length(keys))
 for(s in unique(st)){j<-which(st==s);f[j]<-sample(rep(seq_len(K),length.out=length(j)))}
 f[match(as.character(id),keys)]
}
fit_probability <- function(X,y,w,Xnew,learner='glm') {
 if(learner=='ranger') {
   z<-as.data.frame(X[,-1,drop=FALSE]); names(z)<-paste0('v',seq_len(ncol(z)));z$y<-factor(y,levels=0:1)
   fit<-ranger::ranger(y~.,data=z,case.weights=w,probability=TRUE,num.trees=300,min.node.size=30,num.threads=1,seed=727)
   zn<-as.data.frame(Xnew[,-1,drop=FALSE]);names(zn)<-names(z)[-ncol(z)]
   pr<-predict(fit,zn)$predictions[,2]
 } else {
   fit<-suppressWarnings(glm.fit(X,y,weights=w/mean(w),family=quasibinomial(),control=glm.control(maxit=80)))
   if(!fit$converged)stop('Nuisance logistic model did not converge')
   b<-fit$coefficients;b[is.na(b)]<-0;pr<-plogis(as.numeric(Xnew%*%b))
 }
 pmin(1-1e-6,pmax(1e-6,pr))
}
fit_nuisance <- function(d0,d1,X0,X1,K=5,seed=1,learner='glm') {
 f0<-assign_psu_folds(d0,K,seed);f1<-assign_psu_folds(d1,K,seed+1)
 X<-rbind(X0,X1);n0<-nrow(d0);n1<-nrow(d1);fs<-c(f0,f1)
 e<-m0<-m1<-rep(NA_real_,n0+n1)
 for(k in seq_len(K)) {
  j0<-which(f0!=k);j1<-which(f1!=k);test<-which(fs==k)
  w0<-normal_weights(d0[j0,]);w1<-normal_weights(d1[j1,])
  e[test]<-fit_probability(rbind(X0[j0,,drop=FALSE],X1[j1,,drop=FALSE]),c(rep(0,length(j0)),rep(1,length(j1))),c(w0,w1),X[test,,drop=FALSE],learner)
  m0[test]<-fit_probability(X0[j0,,drop=FALSE],d0$y[j0],d0$weight[j0],X[test,,drop=FALSE],learner)
  m1[test]<-fit_probability(X1[j1,,drop=FALSE],d1$y[j1],d1$weight[j1],X[test,,drop=FALSE],learner)
 }
 list(e=e,m0=m0,m1=m1,fold0=f0,fold1=f1)
}

estimate_cells <- function(d0,d1,nu,method='dr',thresholds=c(.02,.045,.10),trim=NULL) {
 d<-rbind(d0,d1);n0<-nrow(d0);n1<-nrow(d1);inds<-list(seq_len(n0),n0+seq_len(n1));ws<-list(normal_weights(d0),normal_weights(d1))
 ratio<-nu$e/(1-nu$e)
 if(!is.null(trim)){lim<-quantile(ratio,trim);ratio<-pmin(lim[2],pmax(lim[1],ratio))}
 est<-list();infl<-list()
 for(a in 0:1)for(b in 0:1){ia<-inds[[a+1]];ib<-inds[[b+1]];wa<-ws[[a+1]];wb<-ws[[b+1]];nm<-paste0(a,b)
  A<-B<-numeric(nrow(d));m<-nu[[paste0('m',b)]];r<-if(a==1)ratio else 1/ratio
  if(a==b){A[ia]<-wa*d$y[ia];B[ia]<-wa*(1-d$y[ia])}
  else if(method=='ipw'){v<-wb*r[ib];v<-v/sum(v);A[ib]<-v*d$y[ib];B[ib]<-v*(1-d$y[ib])}
  else {A[ia]<-wa*m[ia];B[ia]<-wa*(1-m[ia]);if(method=='dr'){v<-wb*r[ib]*(d$y[ib]-m[ib]);A[ib]<-v;B[ib]<--v}}
  mt<-metric_law(d$p,A,B,thresholds);est[[nm]]<-mt$estimate
  H<-matrix(0,nrow(d),length(mt$estimate));colnames(H)<-names(mt$estimate)
  if(a==b)H[ia,]<-mt$ga[ia,,drop=FALSE]*d$y[ia]+mt$gb[ia,,drop=FALSE]*(1-d$y[ia])
  else {H[ia,]<-mt$ga[ia,,drop=FALSE]*m[ia]+mt$gb[ia,,drop=FALSE]*(1-m[ia]);if(method=='dr')H[ib,]<-(mt$ga[ib,,drop=FALSE]-mt$gb[ib,,drop=FALSE])*(r[ib]*(d$y[ib]-m[ib]))}
  for(t in 1:2){j<-inds[[t]];H[j,]<-sweep(H[j,,drop=FALSE],2,colSums(H[j,,drop=FALSE]*ws[[t]]))}
  infl[[nm]]<-H
 }
 C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5),cm_first=c(-1,0,1,0),cm_second=c(0,-1,0,1),os_first=c(-1,1,0,0),os_second=c(0,0,-1,1))
 # Loop order above: 00,01,10,11.
 E<-do.call(rbind,est);com<-C%*%E
 if(method!='dr')return(list(cells=E,components=com,se=matrix(NA_real_,nrow(C),ncol(E),dimnames=dimnames(com)),covariance=NULL,cell_covariance=NULL,influence=NULL,ratio=ratio,method=method,inference_note='Use full nuisance-refitting bootstrap for this comparator; no analytic uncertainty is supplied by the participant-level point routine.'))
 Hcells<-do.call(cbind,infl);covcell<-psu_covariance(Hcells[inds[[1]],,drop=FALSE],d0)+psu_covariance(Hcells[inds[[2]],,drop=FALSE],d1)
 nm<-length(est[[1]]);T<-kronecker(C,diag(nm));cv<-T%*%covcell%*%t(T);se<-matrix(sqrt(pmax(0,diag(cv))),nrow=nrow(C),byrow=TRUE,dimnames=dimnames(com))
 list(cells=E,components=com,se=se,covariance=cv,cell_covariance=covcell,influence=infl,ratio=ratio,method=method,inference_note='Direct orthogonal linearization: both-nuisance consistency required. Primary applied uncertainty uses full nuisance-refitting bootstrap, not this approximation.')
}

rescale_bootstrap <- function(d,seed) {
 set.seed(seed);mult<-numeric(nrow(d))
 frame<-design_psus(d)
 for(s in unique(d$strata)){j<-which(d$strata==s);ps<-frame$psu[frame$strata==s];n<-length(ps)
  if(n==1){mult[j]<-1;next}
  counts<-tabulate(sample.int(n,n-1,replace=TRUE),nbins=n)*n/(n-1)
  mult[j]<-counts[match(d$psu[j],ps)]
 }
 d$weight<-d$weight*mult;d
}
