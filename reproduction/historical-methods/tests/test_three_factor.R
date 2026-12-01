source('tests/test_cell_engine.R');source('R/three_factor.R');source('R/simulation_dgm.R')
base<-cell_three_factor(ds,p,nu);err<-list()
for(t in 1:2)for(i in c(1,5)){z<-ds;eps<-1e-4;z[[t]]$w[i]<-z[[t]]$w[i]*exp(eps);fit<-cell_three_factor(z,p,cell_nuisance(z,X,list(X,X)))
 for(cell in c('001','010','101','110')){num<-(fit$cells[cell,]-base$cells[cell,])/eps;ana<-base$psu_influence[[cell]][[t]][i,];err[[length(err)+1]]<-data.frame(survey=t,psu=i,cell,metric=names(num),numeric=num,analytic=ana,error=num-ana)}
}
err<-do.call(rbind,err);write.csv(err,'audit/three_factor_derivative_check.csv',row.names=FALSE);stopifnot(max(abs(err$error))<1e-4)
for(s in c('S0','S1','S2','S6')){w<-simulation_world(s);tr<-three_truth(w);if(s=='S0'||s=='S6')stopifnot(max(abs(tr))<1e-8);if(s=='S1')stopifnot(max(abs(tr[c('level','structure'),]))<1e-8);if(s=='S2')stopifnot(max(abs(tr[c('case_mix','structure'),]))<1e-8)}
stopifnot(max(abs(colSums(base$components)-(base$cells['111',]-base$cells['000',])))<1e-10)
cat('Three-factor derivative, exact-additivity and null-player tests passed.\n')
