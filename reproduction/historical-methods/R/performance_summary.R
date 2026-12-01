performance_one <- function(x,se,truth,attempted=length(x),df=Inf,zero_tolerance=1e-10) {
 point_ok<-is.finite(x);xx<-x[point_ok];np<-length(xx)
 interval_ok<-point_ok&is.finite(se)&se>=0;yy<-x[interval_ok];ss<-se[interval_ok];n<-length(yy);crit<-qt(.975,df)
 # Solver/contrast roundoff is distinguished from sampling uncertainty. Do not
 # discard a valid point estimate merely because its estimated variance is zero.
 cover<-abs(yy-truth)<=crit*ss+zero_tolerance;positive<-ss>zero_tolerance
 emp<-if(np>1)sd(xx) else NA_real_;bias<-if(np)mean(xx)-truth else NA_real_;mse<-if(np)mean((xx-truth)^2) else NA_real_
 cov<-if(n)mean(cover) else NA_real_;model<-if(n)sqrt(mean(ss^2)) else NA_real_
 data.frame(truth,attempted,point_completed=np,completed=n,zero_se_count=sum(!positive),comparison_tolerance=zero_tolerance,bias,bias_mcse=emp/sqrt(np),standardized_bias=if(is.finite(emp)&&emp>zero_tolerance)100*bias/emp else NA_real_,empirical_se=emp,model_se=model,relative_se_error=if(is.finite(emp)&&emp>zero_tolerance)100*(model/emp-1) else NA_real_,coverage=cov,coverage_mcse=if(n)sqrt(cov*(1-cov)/n) else NA_real_,positive_se_coverage=if(any(positive))mean(cover[positive]) else NA_real_,unconditional_coverage=sum(cover)/attempted,mse,mse_mcse=if(np>1)sd((xx-truth)^2)/sqrt(np) else NA_real_,mean_ci_width=if(n)mean(2*crit*ss) else NA_real_,null_rejection=if(abs(truth)<1e-8&&n)mean(abs(yy)>crit*ss+zero_tolerance) else NA_real_)
}
