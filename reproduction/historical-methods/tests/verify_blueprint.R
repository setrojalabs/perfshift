# Exact, deterministic checks of the proposed AUC one-step formula.
# No participant data or fitted empirical models are used.
p <- c(.05, .15, .45)
q <- c(.25,.35,.40)
m <- c(.02,.20,.70)
mt <- c(.20,.20,.20)
K <- outer(p,p,function(x,y) (x>y)+.5*(x==y))
auc <- function(m) as.numeric(t(q*m)%*%K%*%(q*(1-m)))/(sum(q*m)*(1-sum(q*m)))
mu <- sum(q*mt); den <- mu*(1-mu)
a <- as.numeric(K%*%(q*(1-mt))-t(K)%*%(q*mt))
one_step <- auc(mt)+sum(q*(m-mt)*(a-auc(mt)*(1-2*mu)))/den
# A correct density ratio makes the augmented case/control measures exact.
A <- q*mt+q*(m-mt); B <- q*(1-mt)-q*(m-mt)
augmented <- as.numeric(t(A)%*%K%*%B)/(sum(A)*sum(B))
res <- data.frame(check=c('true_AUC','blueprint_one_step_correct_ratio_wrong_outcome','augmented_measure_AUC'),value=c(auc(m),one_step,augmented))
write.csv(res,'audit/auc_double_robustness_counterexample.csv',row.names=FALSE)
stopifnot(abs(one_step-auc(m))>1e-6,abs(augmented-auc(m))<1e-12)
# Derivative of the full metric with respect to the target covariate law.
N<-as.numeric(t(q*m)%*%K%*%(q*(1-m))); mu<-sum(q*m);D<-mu*(1-mu)
g <- .5*(m*as.numeric(K%*%(q*(1-m)))+(1-m)*as.numeric(t(K)%*%(q*m)))
IFq <- 2*(g-N)/D-auc(m)*(1-2*mu)*(m-mu)/D
eps <- 1e-6
metric <- function(v) as.numeric(t(v*m)%*%K%*%(v*(1-m)))/(sum(v*m)*(1-sum(v*m)))
numeric <- vapply(seq_along(q),function(i){z<-q;z<-(1-eps)*q;z[i]<-z[i]+eps;(metric(z)-metric(q))/eps},numeric(1))
stopifnot(max(abs(numeric-IFq))<1e-5)
write.csv(data.frame(atom=seq_along(q),analytic=IFq,numeric=numeric,error=numeric-IFq),'audit/auc_influence_function_check.csv',row.names=FALSE)
print(res)
cat('Exact counterexample and Gateaux derivative checks passed.\n')
