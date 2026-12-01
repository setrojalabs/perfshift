shapley_three <- function() {
  cells<-c('000','001','010','011','100','101','110','111');B<-do.call(rbind,strsplit(cells,''));B<-matrix(as.integer(B),8,3)
  C<-matrix(0,3,8,dimnames=list(c('case_mix','level','structure'),cells))
  for(j in 1:3)for(i in 1:8)if(B[i,j]==0){v<-B[i,];s<-sum(v);v[j]<-1;ii<-match(paste0(v,collapse=''),cells);w<-factorial(s)*factorial(2-s)/factorial(3);C[j,i]<-C[j,i]-w;C[j,ii]<-C[j,ii]+w}
  C
}
cell_three_factor <- function(ds,p,nuis,base=NULL,K=5) {
  if(is.null(base))base<-cell_estimate(ds,p,nuis)
  est<-list('000'=base$cells['00',],'011'=base$cells['01',],'100'=base$cells['10',],'111'=base$cells['11',])
  scores<-list('000'=base$psu_influence[['00']],'011'=base$psu_influence[['01']],'100'=base$psu_influence[['10']],'111'=base$psu_influence[['11']])
  for(a in 1:2)for(l in 1:2){s<-3-l;nm<-paste0(a-1,l-1,s-1);N<-lapply(nuis$stats[[a]],`[[`,'N');ms<-lapply(nuis$nu,function(z)z$m[[s]]);ml<-lapply(nuis$nu,function(z)z$m[[l]])
    target<-sum(vapply(1:K,function(k)sum(N[[k]]*ml[[k]]),numeric(1)))
    root<-uniroot(function(c)sum(vapply(1:K,function(k)sum(N[[k]]*plogis(qlogis(ms[[k]])+c)),numeric(1)))-target,c(-40,40),tol=1e-12)$root
    z<-lapply(ms,function(m)plogis(qlogis(m)+root));A<-Reduce(`+`,lapply(1:K,function(k)N[[k]]*z[[k]]));P<-Reduce(`+`,N)
    mt<-metric_law(p,A,P-A);est[[nm]]<-mt$estimate;h<-mt$ga-mt$gb;M<-ncol(h)
    D<-Reduce(`+`,lapply(1:K,function(k)N[[k]]*z[[k]]*(1-z[[k]])));hb<-colSums(h*D)/sum(D)
    U<-lapply(ds,function(d)matrix(0,nrow(d$N),M))
    for(k in 1:K){j<-ds[[a]]$fold==k;direct<-mt$gb+h*z[[k]]-(z[[k]]-ml[[k]])%o%hb
      U[[a]][j,]<-U[[a]][j,,drop=FALSE]+ds[[a]]$N[j,,drop=FALSE]%*%direct
      fs<-nuis$fits[[k]]$m[[s]];fl<-nuis$fits[[k]]$m[[l]];tr<-nuis$fits[[k]]$training
      Gs<-crossprod(fs$X,sweep(h,2,hb)*(N[[k]]*z[[k]]*(1-z[[k]])))
      Gl<-crossprod(fl$X,(N[[k]]*ml[[k]]*(1-ml[[k]]))%o%hb)
      for(t in c(s,l)){j<-ds[[t]]$fold!=k;f<-nuis$fits[[k]]$m[[t]];G<-if(t==s)Gs else Gl
       U[[t]][j,]<-U[[t]][j,,drop=FALSE]+(ds[[t]]$Y[j,,drop=FALSE]-sweep(ds[[t]]$N[j,,drop=FALSE],2,f$mu,'*'))%*%f$X%*%f$inv%*%G/tr[[t]]$fraction}
    }
    for(t in 1:2){d<-ds[[t]];T<-sum(d$N*d$w);cen<-colSums(U[[t]]*d$w)/T;U[[t]]<-(U[[t]]-rowSums(d$N)%o%cen)*d$w/T};scores[[nm]]<-U
  }
  C<-shapley_three();E<-do.call(rbind,est[colnames(C)]);allcv<-matrix(0,8*ncol(E),8*ncol(E))
  for(t in 1:2){U<-do.call(cbind,lapply(scores[colnames(C)],`[[`,t));for(s in unique(ds[[t]]$strata)){z<-U[ds[[t]]$strata==s,,drop=FALSE];n<-nrow(z);z<-sweep(z,2,colMeans(z));allcv<-allcv+n/(n-1)*crossprod(z)}}
  T<-kronecker(C,diag(ncol(E)));cv<-T%*%allcv%*%t(T);co<-C%*%E
  list(cells=E,components=co,se=matrix(sqrt(pmax(0,diag(cv))),nrow=3,byrow=TRUE,dimnames=dimnames(co)),covariance=cv,psu_influence=scores)
}
three_truth <- function(world) {
 p<-world$p;m<-world$m;q<-world$q;E<-list()
 for(a in 1:2)for(l in 1:2)for(s in 1:2){c<-if(l==s)0 else uniroot(function(c)sum(q[[a]]*(plogis(qlogis(m[[s]])+c)-m[[l]])),c(-40,40),tol=1e-12)$root;z<-plogis(qlogis(m[[s]])+c);E[[paste0(a-1,l-1,s-1)]]<-metric_law(p,q[[a]]*z,q[[a]]*(1-z))$estimate}
 C<-shapley_three();C%*%do.call(rbind,E[colnames(C)])
}
