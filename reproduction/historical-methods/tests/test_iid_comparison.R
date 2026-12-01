source('tests/test_cell_engine.R');source('R/iid_comparison.R')
# With one observation per PSU, stratum correction apart, the cluster and
# independently aggregated individual meat agree exactly when strata are ignored.
one<-ds
for(t in 1:2){d<-ds[[t]];nr<-list();yr<-list();wr<-fr<-c()
 for(i in seq_len(nrow(d$N)))for(j in 1:ncol(d$N))if(d$N[i,j]>0){z<-matrix(0,d$N[i,j],ncol(d$N));z[,j]<-1;y<-z;y[,j]<-c(rep(1,d$Y[i,j]),rep(0,d$N[i,j]-d$Y[i,j]));nr[[length(nr)+1]]<-z;yr[[length(yr)+1]]<-y;wr<-c(wr,rep(d$w[i],nrow(z)));fr<-c(fr,rep(d$fold[i],nrow(z)))}
 one[[t]]<-list(N=do.call(rbind,nr),Y=do.call(rbind,yr),w=wr,fold=fr,strata=rep(1,length(wr)))
}
z<-cell_estimate(one,p,nu);iid<-cell_iid_covariance(ds,p,nu);N<-nrow(one[[1]]$N);stopifnot(max(abs(z$covariance*(N-1)/N-iid$covariance))<1e-9)
cat('IID comparator agrees with fully expanded individual-record sandwich.\n')
