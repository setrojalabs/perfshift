# Execute from the release root. Seeds index survey pairs reused by nuisance
# configurations. Period 0 is coupled across dependence scenarios by design.
args <- commandArgs(TRUE)
M <- if (length(args)) as.integer(args[1]) else 500L
workers <- if (length(args) > 1) as.integer(args[2]) else 4L
root <- normalizePath('.', winslash = '/')
pkg <- root
out <- if (length(args) > 2L) args[3] else file.path(root, 'reproduction', 'results')
if (is.na(M) || M < 1L || is.na(workers) || workers < 1L)
  stop('Iterations and worker count must be positive integers')
dir.create(file.path(out, 'raw'), showWarnings = FALSE, recursive = TRUE)
source_files <- list.files(file.path(pkg, 'R'), full.names = TRUE)
for (f in source_files) source(f)

dgm <- function(seed, relation, J = 20L, size = 18L) {
  set.seed(seed)
  psu <- rep(seq_len(2 * J), each = size)
  strata <- rep(rep(1:2, each = J), each = size)
  N <- length(psu)
  ux <- runif(2 * J); uy <- runif(2 * J)
  lapply(0:1, function(t) {
    a <- if (t == 0 || relation != 'independent') ux else runif(2 * J)
    b <- if (t == 0 || relation == 'positive') uy else if (relation == 'negative') 1 - uy else runif(2 * J)
    vx <- ifelse(runif(N) < .60, a[psu], runif(N))
    vy <- ifelse(runif(N) < .60, b[psu], runif(N))
    px <- .20 + .35 * (strata - 1) + .12 * t
    x <- as.integer(vx < px)
    m <- plogis(-1.4 + 1.1 * x + .25 * t)
    data.frame(psu = psu, strata = strata, weight = ifelse(strata == 1, 1, 2),
      x = x, y = as.integer(vy < m), risk = plogis(-1.4 + 1.1 * x))
  })
}
truth <- function() {
  E <- matrix(NA_real_, 4, 2, dimnames = list(c('00','01','10','11'), c('auc','brier')))
  p <- plogis(-1.4 + 1.1 * 0:1)
  for (a in 0:1) for (b in 0:1) {
    px <- (1 / 3) * (.20 + .12 * a) + (2 / 3) * (.55 + .12 * a)
    P <- c(1 - px, px); m <- plogis(-1.4 + 1.1 * 0:1 + .25 * b)
    A <- P * m; B <- P * (1 - m)
    E[paste0(a,b), ] <- c(.auc(p,A,B), sum(A*(1-p)^2+B*p^2))
  }
  rbind(E, .contrast() %*% E)
}
target <- truth(); write.csv(target, file.path(out, 'population_truth.csv'))
grid <- expand.grid(relation = c('independent','positive','negative'),
                    nuisance = c('both_correct','risk_correct','ratio_correct','both_wrong'),
                    stringsAsFactors = FALSE)
write.csv(grid, file.path(out, 'scenario_grid.csv'), row.names = FALSE)

run_one <- function(job) {
  g <- grid[job$scenario, ]; seed <- 370000L + job$iteration
  data <- dgm(seed, g$relation)
  des <- lapply(data, function(d) survey::svydesign(~psu, strata=~strata, weights=~weight, data=d, nest=TRUE))
  if (g$relation == 'independent') {
    rp <- lapply(des, survey::as.svrepdesign, type='JKn', mse=TRUE)
    sd <- perfshift_design(rp[[1]], rp[[2]], fold_unit='psu')
  } else sd <- perfshift_design(des[[1]], des[[2]], relation='linked', link='psu')
  risk <- if (g$nuisance %in% c('both_correct','risk_correct')) ~x else ~1
  ratio <- if (g$nuisance %in% c('both_correct','ratio_correct')) ~x else ~1
  start <- proc.time()[['elapsed']]
  ans <- tryCatch({
    fit <- perfshift_fit(sd, ~risk, ~y, risk, ratio, folds=2, seed=1000L+job$iteration)
    dec <- perfshift_decompose(fit)
    inf <- suppressWarnings(perfshift_infer(dec))
    tab <- inf$table
    tab$truth <- mapply(function(term,metric) target[term,metric],tab$term,tab$metric)
    tab$covered <- tab$lower <= tab$truth & tab$upper >= tab$truth
    tab$failed_replicates <- nrow(inf$failures)
    # Baseline with the cross-period covariance deliberately omitted, for the
    # total Brier contrast only. Point estimates are identical.
    v <- sum(vapply(des, function(d) {
      d$variables$loss <- (d$variables$y-d$variables$risk)^2
      as.numeric(stats::vcov(survey::svymean(~loss,d)))
    }, numeric(1)))
    i <- which(tab$term=='delta' & tab$metric=='brier')
    tab$independent_se <- NA_real_; tab$independent_covered <- NA
    tab$independent_se[i] <- sqrt(v)
    q <- qt(.975, min(vapply(des,survey::degf,numeric(1))))
    tab$independent_covered[i] <- abs(tab$estimate[i]-tab$truth[i]) <= q*sqrt(v)
    list(table=tab, failure_log=inf$failures, error=NULL)
  },error=function(e) list(table=NULL, failure_log=NULL,error=conditionMessage(e)))
  ans$scenario <- job$scenario; ans$iteration <- job$iteration; ans$seed <- seed
  ans$elapsed <- proc.time()[['elapsed']] - start
  saveRDS(ans, file.path(out,'raw',sprintf('s%02d_r%04d.rds',job$scenario,job$iteration)))
  c(scenario=job$scenario,iteration=job$iteration,seconds=ans$elapsed,error=as.integer(!is.null(ans$error)))
}

jobs <- unlist(lapply(seq_len(nrow(grid)), function(s) lapply(seq_len(M), function(i) list(scenario=s,iteration=i))), recursive=FALSE)
jobs <- Filter(function(z) !file.exists(file.path(out,'raw',sprintf('s%02d_r%04d.rds',z$scenario,z$iteration))),jobs)
cat('Pending fits:',length(jobs),' workers:',workers,'\n'); flush.console()
if (length(jobs)) {
  cl <- parallel::makePSOCKcluster(workers)
  parallel::clusterExport(cl,c('source_files','out','grid','target','dgm','run_one'),envir=environment())
  parallel::clusterEvalQ(cl,{for(f in source_files)source(f);NULL})
  # Chunked checkpoints make interruption/resumption exact.
  chunks <- split(jobs, ceiling(seq_along(jobs)/48))
  for (ch in chunks) {
    done <- parallel::parLapplyLB(cl,ch,run_one)
    cat('Completed chunk:',length(done),'fits; total files',length(list.files(file.path(out,'raw'))),'\n'); flush.console()
  }
  parallel::stopCluster(cl)
}
files <- unlist(lapply(seq_len(nrow(grid)), function(s)
  file.path(out, 'raw', sprintf('s%02d_r%04d.rds', s, seq_len(M)))))
stopifnot(all(file.exists(files)))
res <- lapply(files,readRDS)
rows <- lapply(res,function(r) if(!is.null(r$table)) cbind(scenario=r$scenario,iteration=r$iteration,r$table))
all <- do.call(rbind,rows)
write.csv(all,file.path(out,'replication_results.csv'),row.names=FALSE)
fail <- do.call(rbind,lapply(res,function(r) data.frame(scenario=r$scenario,iteration=r$iteration,seed=r$seed,seconds=r$elapsed,
      error=if(is.null(r$error))'' else r$error,failed_replicates=if(is.null(r$table))NA else r$table$failed_replicates[1])))
write.csv(fail,file.path(out,'execution_log.csv'),row.names=FALSE)
failure_log <- do.call(rbind, lapply(res, function(r) {
  if (is.null(r$failure_log) || !nrow(r$failure_log)) return(NULL)
  cbind(scenario=r$scenario, iteration=r$iteration, seed=r$seed, r$failure_log)
}))
if (is.null(failure_log)) failure_log <- data.frame(scenario=integer(),
  iteration=integer(), seed=integer(), group=character(), replicate=integer(),
  message=character())
write.csv(failure_log, file.path(out, 'failure_log.csv'), row.names=FALSE)
keys <- interaction(all$scenario,all$term,all$metric,drop=TRUE)
summary <- do.call(rbind,lapply(split(all,keys),function(z) {
  finite<-is.finite(z$lower); n<-sum(finite); cover<-mean(z$covered[finite]);
  data.frame(scenario=z$scenario[1],relation=grid$relation[z$scenario[1]],nuisance=grid$nuisance[z$scenario[1]],
    term=z$term[1],metric=z$metric[1],attempted=M,point_estimates=nrow(z),valid_intervals=n,
    truth=z$truth[1],bias=mean(z$estimate-z$truth),bias_mcse=sd(z$estimate)/sqrt(nrow(z)),
    empirical_sd=sd(z$estimate),mean_se=mean(z$se[finite]),coverage=cover,
    coverage_mcse=if(n>0)sqrt(cover*(1-cover)/n) else NA,
    independent_coverage=if(any(!is.na(z$independent_covered)))mean(z$independent_covered,na.rm=TRUE) else NA,
    independent_mean_se=if(any(is.finite(z$independent_se)))mean(z$independent_se,na.rm=TRUE) else NA)
}))
write.csv(summary,file.path(out,'performance_summary.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat('Finished:',length(res),'analyses,',sum(nzchar(fail$error)),'point failures\n')
