for (f in list.files('R', full.names=TRUE)) source(f)
set.seed(4201)
rows <- list()
for (n in c(1000L, 2000L, 5000L, 20000L, 100000L)) {
  p <- runif(n); y <- rbinom(n,1,.3); w <- rexp(n); w <- w/sum(w)
  a <- w*y; b <- w*(1-y)
  for (algorithm in c('sorted', if(n<=2000L)'quadratic')) {
    fun <- if(algorithm=='sorted') function() .auc(p,a,b) else
      function() sum(outer(p,p,function(x,y)(x>y)+.5*(x==y))*outer(a,b))/sum(a)/sum(b)
    value <- fun(); inner <- if(algorithm=='sorted') max(5L,ceiling(250000/n)) else 5L
    times <- replicate(7L,{
      start<-proc.time()[['elapsed']]
      for(k in seq_len(inner)) fun()
      (proc.time()[['elapsed']]-start)/inner
    })
    rows[[length(rows)+1L]] <- data.frame(n=n,algorithm=algorithm,seconds=median(times),
      minimum=min(times),maximum=max(times),value=value)
  }
}
write.csv(do.call(rbind,rows),'reproduction/results/auc_timings.csv',row.names=FALSE)
writeLines(c(capture.output(sessionInfo()), 'Seven timing batches; sorted inner calls max(5,ceiling(250000/n)); quadratic five calls; no bridge benchmark.'),
           'reproduction/results/benchmark_environment.txt')
