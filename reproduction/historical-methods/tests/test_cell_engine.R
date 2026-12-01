source('R/cell_engine.R')
set.seed(913);V<-as.matrix(expand.grid(x1=0:1,x2=0:1,x3=0:1));J<-nrow(V);p<-plogis(-1+.8*V[,1]-.5*V[,2]+.3*V[,3]);X<-cbind(1,V[,1:2]);ds<-list()
for(t in 1:2){N<-t(replicate(80,as.vector(rmultinom(1,30,rep(1,J)))));Y<-matrix(rbinom(length(N),N,rep(plogis(qlogis(p)+.2*(t-1)),each=nrow(N))),nrow(N));ds[[t]]<-list(N=N,Y=Y,w=runif(80,.5,2),strata=rep(1:4,each=20),fold=rep(1:5,16))}
errs<-list()
for(method in c('dr','om','ipw')) {
nu<-cell_nuisance(ds,X,list(X,X));base<-cell_estimate(ds,p,nu,method=method)
for(t in 1:2)for(i in c(1,5,11)){pert<-ds;eps<-1e-4;pert[[t]]$w[i]<-pert[[t]]$w[i]*exp(eps);z<-cell_estimate(pert,p,cell_nuisance(pert,X,list(X,X)),method=method)
 for(cell in c('00','01','10','11')){num<-(z$cells[cell,]-base$cells[cell,])/eps;ana<-base$psu_influence[[cell]][[t]][i,];errs[[length(errs)+1]]<-data.frame(method,survey=t,psu=i,cell,metric=names(num),numeric=num,analytic=ana,error=num-ana)}
}
}
err<-do.call(rbind,errs);write.csv(err,'audit/cell_sandwich_derivative_check.csv',row.names=FALSE);print(aggregate(abs(error)~metric,err,max));stopifnot(max(abs(err$error))<1e-4)
cat('Full nuisance-adjusted PSU influence derivatives passed.\n')
