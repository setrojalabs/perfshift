# Exact aggregation for discrete case-mix simulation. Each row is one PSU.
# N and Y are numbers of births and deaths at each covariate support point.
source('R/metrics.R')
cell_glm <- function(N,Y,X) {
  use<-N>0;X<-X[,qr(X[use,,drop=FALSE])$pivot[seq_len(qr(X[use,,drop=FALSE])$rank)],drop=FALSE]
  z<-suppressWarnings(glm.fit(X[use,,drop=FALSE],Y[use]/N[use],weights=N[use],family=quasibinomial(),control=glm.control(maxit=40,epsilon=1e-9)))
  if(!z$converged||any(!is.finite(z$coefficients)))stop('Cell nuisance model failed')
  mu<-plogis(as.numeric(X%*%z$coefficients));M<-crossprod(X,X*(N*mu*(1-mu)))
  list(mu=mu,X=X,inv=solve(M),coef=z$coefficients)
}
cell_nuisance <- function(ds,Xr,Xm,K=5) {
  nq<-list();stats<-list();fits<-list()
  for(t in 1:2){d<-ds[[t]];T<-sum(d$N*d$w);stats[[t]]<-lapply(1:K,function(k)list(N=colSums(d$N[d$fold==k,,drop=FALSE]*d$w[d$fold==k])/T,Y=colSums(d$Y[d$fold==k,,drop=FALSE]*d$w[d$fold==k])/T));}
  for(k in 1:K){s<-lapply(1:2,function(t){d<-ds[[t]];j<-d$fold!=k;N<-colSums(d$N[j,,drop=FALSE]*d$w[j]);Y<-colSums(d$Y[j,,drop=FALSE]*d$w[j]);T<-sum(N);list(N=N/T,Y=Y/T,fraction=T/sum(d$N*d$w))})
    fr<-cell_glm(s[[1]]$N+s[[2]]$N,s[[2]]$N,Xr)
    fm<-lapply(1:2,function(t)cell_glm(s[[t]]$N,s[[t]]$Y,Xm[[t]]))
    nq[[k]]<-list(r=exp(pmax(-20,pmin(20,as.numeric(fr$X%*%fr$coef)))),m=lapply(fm,`[[`,'mu'))
    fits[[k]]<-list(r=fr,m=fm,training=s)
  }
  list(nu=nq,stats=stats,fits=fits)
}
cell_estimate <- function(ds,p,nuis,adjust_nuisance=TRUE,method='dr',K=5) {
  J<-length(p);est<-list();allU<-list()
  for(a in 1:2)for(b in 1:2){nm<-paste0(a-1,b-1);st<-nuis$stats;P<-Reduce(`+`,lapply(st[[a]],`[[`,'N'));A<-numeric(J)
    if(a==b) A<-Reduce(`+`,lapply(st[[a]],`[[`,'Y')) else for(k in 1:K){m<-nuis$nu[[k]]$m[[b]];r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r
      if(method=='dr')A<-A+st[[a]][[k]]$N*m+r*(st[[b]][[k]]$Y-st[[b]][[k]]$N*m)
      if(method=='om')A<-A+st[[a]][[k]]$N*m
      if(method=='ipw')A<-A+r*st[[b]][[k]]$Y
    }
    if(a!=b&&method=='ipw'){P<-Reduce(`+`,lapply(1:K,function(k){r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r;r*st[[b]][[k]]$N}));norm_ipw<-sum(P);A<-A/norm_ipw;P<-P/norm_ipw}
    mt<-metric_law(p,A,P-A);est[[nm]]<-mt$estimate;h<-mt$ga-mt$gb;M<-ncol(h)
    U<-lapply(ds,function(d)matrix(0,nrow(d$N),M))
    for(k in 1:K){m<-nuis$nu[[k]]$m[[b]];r<-if(a==2)nuis$nu[[k]]$r else 1/nuis$nu[[k]]$r
      if(a==b){j<-ds[[a]]$fold==k;U[[a]][j,]<-ds[[a]]$Y[j,,drop=FALSE]%*%h+ds[[a]]$N[j,,drop=FALSE]%*%mt$gb}
      else if(method=='dr'){
       ja<-ds[[a]]$fold==k;jb<-ds[[b]]$fold==k
       U[[a]][ja,]<-U[[a]][ja,,drop=FALSE]+ds[[a]]$N[ja,,drop=FALSE]%*%(mt$gb+h*m)
       U[[b]][jb,]<-U[[b]][jb,,drop=FALSE]+(ds[[b]]$Y[jb,,drop=FALSE]-sweep(ds[[b]]$N[jb,,drop=FALSE],2,m,'*'))%*%(h*r)
       if(adjust_nuisance){fm<-nuis$fits[[k]]$m[[b]];fr<-nuis$fits[[k]]$r;train<-nuis$fits[[k]]$training
        Gm<-crossprod(fm$X,h*((st[[a]][[k]]$N-r*st[[b]][[k]]$N)*m*(1-m)))
        Gr<-crossprod(fr$X,h*((if(a==2)1 else -1)*r*(st[[b]][[k]]$Y-st[[b]][[k]]$N*m)))
        j<-ds[[b]]$fold!=k;U[[b]][j,]<-U[[b]][j,,drop=FALSE]+(ds[[b]]$Y[j,,drop=FALSE]-sweep(ds[[b]]$N[j,,drop=FALSE],2,m,'*'))%*%fm$X%*%fm$inv%*%Gm/train[[b]]$fraction
        for(t in 1:2){j<-ds[[t]]$fold!=k;score<-fr$X*(t-1-fr$mu);mean_score<-colSums(score*train[[t]]$N);score<-sweep(score,2,mean_score)
          U[[t]][j,]<-U[[t]][j,,drop=FALSE]+ds[[t]]$N[j,,drop=FALSE]%*%score%*%fr$inv%*%Gr/train[[t]]$fraction}
       }
      } else if(method=='om') {
       ja<-ds[[a]]$fold==k;U[[a]][ja,]<-U[[a]][ja,,drop=FALSE]+ds[[a]]$N[ja,,drop=FALSE]%*%(mt$gb+h*m)
       if(adjust_nuisance){fm<-nuis$fits[[k]]$m[[b]];train<-nuis$fits[[k]]$training;Gm<-crossprod(fm$X,h*(st[[a]][[k]]$N*m*(1-m)));j<-ds[[b]]$fold!=k
        U[[b]][j,]<-U[[b]][j,,drop=FALSE]+(ds[[b]]$Y[j,,drop=FALSE]-sweep(ds[[b]]$N[j,,drop=FALSE],2,m,'*'))%*%fm$X%*%fm$inv%*%Gm/train[[b]]$fraction}
      } else if(method=='ipw') {
       center<-colSums(mt$ga*A+mt$gb*(P-A));gB<-sweep(mt$gb,2,center);jb<-ds[[b]]$fold==k
       U[[b]][jb,]<-U[[b]][jb,,drop=FALSE]+ds[[b]]$Y[jb,,drop=FALSE]%*%(h*r/norm_ipw)+ds[[b]]$N[jb,,drop=FALSE]%*%(gB*r/norm_ipw)
       if(adjust_nuisance){fr<-nuis$fits[[k]]$r;train<-nuis$fits[[k]]$training;Gr<-crossprod(fr$X,(h*st[[b]][[k]]$Y+gB*st[[b]][[k]]$N)*((if(a==2)1 else -1)*r/norm_ipw))
        for(t in 1:2){j<-ds[[t]]$fold!=k;score<-fr$X*(t-1-fr$mu);mean_score<-colSums(score*train[[t]]$N);score<-sweep(score,2,mean_score)
         U[[t]][j,]<-U[[t]][j,,drop=FALSE]+ds[[t]]$N[j,,drop=FALSE]%*%score%*%fr$inv%*%Gr/train[[t]]$fraction}}
      }
    }
    for(t in 1:2){d<-ds[[t]];T<-sum(d$N*d$w);perbirth<-colSums(U[[t]]*d$w)/T;U[[t]]<-(U[[t]]-rowSums(d$N)%o%perbirth)*d$w/T}
    allU[[nm]]<-U
  }
  E<-do.call(rbind,est);C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5));co<-C%*%E
  covcell<-matrix(0,4*ncol(E),4*ncol(E))
  for(t in 1:2){U<-do.call(cbind,lapply(allU,`[[`,t));for(s in unique(ds[[t]]$strata)){z<-U[ds[[t]]$strata==s,,drop=FALSE];n<-nrow(z);if(n<2)stop('Lonely simulation stratum');z<-sweep(z,2,colMeans(z));covcell<-covcell+n/(n-1)*crossprod(z)}}
  T<-kronecker(C,diag(ncol(E)));cv<-T%*%covcell%*%t(T)
  list(cells=E,components=co,se=matrix(sqrt(pmax(0,diag(cv))),nrow=3,byrow=TRUE,dimnames=dimnames(co)),covariance=cv,psu_influence=allU)
}
