source('R/three_factor.R')
applied_three_factor <- function(d0,d1,nu,base=NULL) {
 if(is.null(base))base<-estimate_cells(d0,d1,nu)
 est<-list('000'=base$cells['00',],'011'=base$cells['01',],'100'=base$cells['10',],'111'=base$cells['11',])
 ds<-list(d0,d1);ix<-list(seq_len(nrow(d0)),nrow(d0)+seq_len(nrow(d1)))
 for(a in 1:2)for(l in 1:2){s<-3-l;j<-ix[[a]];w<-normal_weights(ds[[a]]);ms<-nu[[paste0('m',s-1)]][j];ml<-nu[[paste0('m',l-1)]][j]
 c<-uniroot(function(c)sum(w*(plogis(qlogis(ms)+c)-ml)),c(-40,40),tol=1e-12)$root;z<-plogis(qlogis(ms)+c)
 est[[paste0(a-1,l-1,s-1)]]<-metric_law(ds[[a]]$p,w*z,w*(1-z))$estimate}
 C<-shapley_three();E<-do.call(rbind,est[colnames(C)]);list(cells=E,components=C%*%E)
}
