# Metrics of a possibly signed augmented empirical law of (score, outcome).
# The target covariate measure has mass one. A and B are case/control masses.
metric_law <- function(p,A,B,thresholds=c(.02,.045,.10),query=p) {
  P<-A+B; mu<-sum(A); nu<-sum(B); out<-c(); ga<-gb<-list()
  if(!is.finite(mu)||mu<=0||nu<=0) stop('Augmented prevalence is outside (0,1)')
  ux<-sort(unique(p)); g<-match(p,ux)
  aa<-as.numeric(rowsum(A,g,reorder=TRUE)); bb<-as.numeric(rowsum(B,g,reorder=TRUE))
  ca<-cumsum(aa); cb<-cumsum(bb)
  k<-findInterval(query,ux); eq<-match(query,ux); tie<-!is.na(eq)
  blo<-c(0,cb)[k+1]; ahi<-mu-c(0,ca)[k+1]
  blo[tie]<-blo[tie]-.5*bb[eq[tie]]
  ahi[tie]<-ahi[tie]+.5*aa[eq[tie]]
  bs<-cb-.5*bb; value<-sum(aa*bs)/(mu*nu)
  out['auc']<-value; ga$auc<-blo/(mu*nu)-value/mu;gb$auc<-ahi/(mu*nu)-value/nu
  out['prevalence']<-mu;ga$prevalence<-rep(1,length(query));gb$prevalence<-rep(0,length(query))
  br<-sum(A*(1-p)^2+B*p^2);out['brier']<-br
  ga$brier<-(1-query)^2;gb$brier<-query^2
  out['scaled_brier']<-1-br/(mu*(1-mu));ga$scaled_brier<--(1-query)^2/(mu*(1-mu))+br*(1-2*mu)/(mu*(1-mu))^2;gb$scaled_brier<--query^2/(mu*(1-mu))
  meanp<-sum(P*p);out['oe']<-mu/meanp;ga$oe<-(1-out['oe']*query)/meanp;gb$oe<--out['oe']*query/meanp
  L<-qlogis(pmin(1-1e-8,pmax(1e-8,p)));Lq<-qlogis(pmin(1-1e-8,pmax(1e-8,query)))
  cit<-uniroot(function(a) sum(A-P*plogis(a+L)),c(-40,40),tol=1e-12)$root
  cp<-plogis(cit+L); cpq<-plogis(cit+Lq); den<-sum(P*cp*(1-cp))
  out['citl']<-cit;ga$citl<-(1-cpq)/den;gb$citl<--cpq/den
  Z<-cbind(1,L);b<-calibration_root(Z,A,P)
  pr<-plogis(as.numeric(Z%*%b));M<-crossprod(Z,Z*(P*pr*(1-pr)))
  Zq<-cbind(1,Lq);pq<-plogis(as.numeric(Zq%*%b));D<-Zq%*%solve(M)
  out['calibration_intercept']<-b[1];out['slope']<-b[2]
  ga$calibration_intercept<-D[,1]*(1-pq);gb$calibration_intercept<--D[,1]*pq
  ga$slope<-D[,2]*(1-pq);gb$slope<--D[,2]*pq
  for(t in thresholds){nm<-paste0('nb_',format(t,trim=TRUE));v<-as.numeric(query>=t);out[nm]<-sum((p>=t)*(A-t/(1-t)*B));ga[[nm]]<-v;gb[[nm]]<--v*t/(1-t)}
  list(estimate=out,ga=do.call(cbind,ga),gb=do.call(cbind,gb))
}

calibration_root <- function(Z,A,P) {
 # A can be signed, so glm's binomial outcome checks do not apply. P is the
 # nonnegative covariate law. Damped Newton solves the concave score objective.
 b<-c(qlogis(sum(A)/sum(P)),0)
 objective<-function(b){eta<-as.numeric(Z%*%b);sum(A*eta-P*(pmax(eta,0)+log1p(exp(-abs(eta)))))}
 for(it in 1:80){eta<-as.numeric(Z%*%b);pr<-plogis(eta);s<-colSums(Z*(A-P*pr));if(max(abs(s))<1e-11)break
  M<-crossprod(Z,Z*(P*pr*(1-pr)));step<-tryCatch(solve(M,s),error=function(e)rep(NA_real_,2));if(any(!is.finite(step)))break
  if(max(abs(step))>5)step<-step*5/max(abs(step));scale<-1;value<-objective(b)
  while(scale>2^-25&&objective(b+scale*step)<value-1e-13)scale<-scale/2
  b<-b+scale*step;if(max(abs(b))>100)break
 }
 s<-colSums(Z*(A-P*plogis(as.numeric(Z%*%b))))
 if(any(!is.finite(b))||max(abs(s))>1e-8||max(abs(b))>100)stop('Calibration estimating equation failed')
 b
}

normal_weights <- function(d) d$weight/sum(d$weight)
calibration_moment_bounds <- function(p,P,mu) {
  if(any(!is.finite(p)|p<=0|p>=1)||any(!is.finite(P)|P<0)||abs(sum(P)-1)>1e-8||!is.finite(mu)||mu<=0||mu>=1)stop('Invalid inputs for calibration feasibility')
  L<-qlogis(p)
  fill<-function(decreasing){o<-order(L,decreasing=decreasing);mass<-P[o];before<-c(0,head(cumsum(mass),-1));sum(pmin(mass,pmax(0,mu-before))*L[o])}
  c(lower=fill(FALSE),upper=fill(TRUE))
}
design_psus <- function(d) {
  frame<-attr(d,'design_psus',exact=TRUE)
  if(is.null(frame))frame<-unique(d[c('strata','psu')])
  frame
}
design_df <- function(d) {f<-design_psus(d);nrow(f)-length(unique(f$strata))}
psu_covariance <- function(H,d) {
  z<-H*normal_weights(d);ids<-interaction(d$strata,d$psu,drop=TRUE)
  tot<-rowsum(z,ids,reorder=FALSE);st<-d$strata[match(rownames(tot),as.character(ids))]
  frame<-design_psus(d);key<-paste(d$strata,d$psu,sep=':');missing<-!paste(frame$strata,frame$psu,sep=':')%in%key
  if(any(missing)){tot<-rbind(tot,matrix(0,sum(missing),ncol(H)));st<-c(st,frame$strata[missing])}
  ans<-matrix(0,ncol(H),ncol(H))
  for(s in unique(st)) {v<-tot[st==s,,drop=FALSE];n<-nrow(v)
    if(n>1){v<-sweep(v,2,colMeans(v));ans<-ans+n/(n-1)*crossprod(v)}
    else {v<-sweep(v,2,colMeans(tot));ans<-ans+crossprod(v)}
  }
  ans
}
