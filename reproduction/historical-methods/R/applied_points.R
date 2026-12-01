# Point-only path used in replicate calculations that provide their own variance.
estimate_cells_point <- function(d0,d1,nu,method='dr',thresholds=c(.02,.045,.10)) {
 d<-rbind(d0,d1);inds<-list(seq_len(nrow(d0)),nrow(d0)+seq_len(nrow(d1)));ws<-list(normal_weights(d0),normal_weights(d1));ratio<-nu$e/(1-nu$e);est<-list()
 for(a in 0:1)for(b in 0:1){ia<-inds[[a+1]];ib<-inds[[b+1]];wa<-ws[[a+1]];wb<-ws[[b+1]];A<-B<-numeric(nrow(d));m<-nu[[paste0('m',b)]];r<-if(a==1)ratio else 1/ratio
  if(a==b){A[ia]<-wa*d$y[ia];B[ia]<-wa*(1-d$y[ia])}
  else if(method=='ipw'){v<-wb*r[ib];v<-v/sum(v);A[ib]<-v*d$y[ib];B[ib]<-v*(1-d$y[ib])}
  else {A[ia]<-wa*m[ia];B[ia]<-wa*(1-m[ia]);if(method=='dr'){v<-wb*r[ib]*(d$y[ib]-m[ib]);A[ib]<-v;B[ib]<--v}}
  est[[paste0(a,b)]]<-metric_law(d$p,A,B,thresholds)$estimate
 }
 E<-do.call(rbind,est);C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5),cm_first=c(-1,0,1,0),cm_second=c(0,-1,0,1),os_first=c(-1,1,0,0),os_second=c(0,0,-1,1))
 list(cells=E,components=C%*%E)
}
