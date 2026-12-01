# Discrete support permits exact population truths, including logistic-normal
# marginalization. Forty strata and independent PSU samples in the two periods.
normal_quadrature <- function(n=31) {A<-matrix(0,n,n);for(i in 1:(n-1))A[i,i+1]<-A[i+1,i]<-sqrt(i);e<-eigen(A,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
simulation_world <- function(scenario='S4',icc=.05,prevalence=.045,locked='correct') {
 V<-as.matrix(expand.grid(age=0:1,education=0:1,parity=0:1,interval=0:1,multiple=0:1,facility=0:1,wealth=0:1,anc=0:1));J<-nrow(V);H<-40
 quad<-normal_quadrature();sigma<-sqrt(icc*pi^2/(3*(1-icc)))
 marginal<-function(eta)as.numeric(plogis(outer(eta,sigma*quad$x,'+'))%*%quad$w)
 base<-qlogis(c(.32,.55,.38,.25,.04,.45,.4,.6));qh<-list()
 shift<-if(scenario%in%c('S1','S4','S5'))c(0,.6,.3,0,0,.7,.3,.2)*(if(scenario=='S5')2.5 else 1) else rep(0,8)
 for(t in 1:2){Q<-matrix(0,H,J);for(h in 1:H){u<-(h-20.5)/20;probs<-plogis(base+u*c(.5,.8,-.4,.3,.1,1,.8,.5)+(t-1)*shift);Q[h,]<-exp(V%*%log(probs)+(1-V)%*%log(1-probs))};qh[[t]]<-Q}
 q<-lapply(qh,colMeans);eta<-as.numeric(V%*%c(.3,-.35,.4,.6,1.3,-.4,-.25,-.2)+.6*V[,3]*V[,4]-.4*V[,2]*V[,6])
 intercept<-uniroot(function(a)sum(q[[1]]*marginal(a+eta))-prevalence,c(-15,5),tol=1e-12)$root
 eta0<-intercept+eta;m0<-marginal(eta0);L0<-qlogis(m0)
 L1<-L0
 if(scenario=='S2')L1<-L0+log(1.3)
 if(scenario=='S3'){v<-.8*L0+.4*V[,2]*V[,6];a<-uniroot(function(a)sum(q[[1]]*plogis(a+v))-sum(q[[1]]*m0),c(-10,10),tol=1e-12)$root;L1<-a+v}
 if(scenario%in%c('S4','S5'))L1<-.85*L0+log(1.2)+.3*V[,2]*V[,6]
 m1<-plogis(L1);eta1<-L1
 for(it in 1:30){z<-plogis(outer(eta1,sigma*quad$x,'+'));step<-(as.numeric(z%*%quad$w)-m1)/as.numeric((z*(1-z))%*%quad$w);eta1<-eta1-step;if(max(abs(step))<1e-11)break}
 p<-m0
 if(locked=='misspecified'){g<-apply(V[,-6,drop=FALSE],1,paste,collapse='');p<-ave(q[[1]]*m0,g,FUN=sum)/ave(q[[1]],g,FUN=sum)}
 E<-rbind('00'=metric_law(p,q[[1]]*m0,q[[1]]*(1-m0))$estimate,'01'=metric_law(p,q[[1]]*m1,q[[1]]*(1-m1))$estimate,'10'=metric_law(p,q[[2]]*m0,q[[2]]*(1-m0))$estimate,'11'=metric_law(p,q[[2]]*m1,q[[2]]*(1-m1))$estimate)
 C<-rbind(delta=c(-1,0,0,1),case_mix=c(-.5,-.5,.5,.5),outcome=c(-.5,.5,-.5,.5))
 list(V=V,qh=qh,q=q,m=list(m0,m1),eta=list(eta0,eta1),p=p,sigma=sigma,scenario=scenario,icc=icc,prevalence=prevalence,locked=locked,truth=C%*%E,truth_cells=E)
}
sample_world <- function(world,npsu=400,seed=1,K=5) {
 if(length(seed)>1)assign('.Random.seed',seed,envir=.GlobalEnv) else set.seed(seed,kind="L'Ecuyer-CMRG");out<-list();J<-nrow(world$V)
 for(t in 1:2){allocation<-rep(npsu/40,40)
  if(t==2&&world$scenario=='S6'){alloc<-rep(c(1,3),each=20);allocation<-pmax(2,floor(npsu*alloc/sum(alloc)));allocation[40]<-allocation[40]+npsu-sum(allocation)}
  h<-rep(1:40,allocation);n<-length(h);N<-Y<-matrix(0,n,J);fold<-integer(n)
  for(s in 1:40){j<-which(h==s);fold[j]<-sample(rep(1:K,length.out=length(j)))}
  u<-rnorm(n,sd=world$sigma)
  for(i in 1:n){q<-world$qh[[t]][h[i],];common<-sample.int(J,1,prob=q);q<-.8*q;q[common]<-q[common]+.2;N[i,]<-rmultinom(1,25,q);Y[i,]<-rbinom(J,N[i,],plogis(world$eta[[t]]+u[i]))}
  out[[t]]<-list(N=N,Y=Y,w=1/allocation[h],strata=h,fold=fold)
 }
 out
}
simulation_specifications <- function(world) {
 V<-world$V;Xr<-cbind(1,log(world$q[[2]]/world$q[[1]]));Xm<-lapply(world$m,function(m)cbind(1,qlogis(m)))
 wrong<-cbind(1,V[,c(1,3,4,5),drop=FALSE]);flex<-model.matrix(~(.)^2,data=as.data.frame(V))
 list(both_correct=list(r=Xr,m=Xm),ratio_wrong=list(r=wrong,m=Xm),outcome_wrong=list(r=Xr,m=list(wrong,wrong)),both_wrong=list(r=wrong,m=list(wrong,wrong)),flexible=list(r=flex,m=list(flex,flex)))
}
