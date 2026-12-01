test_that('supplied JKn weights reproduce automatic JKn with full refitting', {
  ds <- pair(); a <- perfshift_decompose(fit_pair(ds, folds = 1))
  ia <- perfshift_infer(a)
  rp <- lapply(ds, survey::as.svrepdesign, type = 'JKn', mse = TRUE)
  sd <- perfshift_design(rp[[1]], rp[[2]])
  b <- perfshift_decompose(perfshift_fit(sd, ~risk, ~y, ~x, folds = 1))
  ib <- perfshift_infer(b)
  expect_equal(ia$covariance, ib$covariance, tolerance = 1e-12)
  expect_equal(nrow(ia$replicates[[1]]), 20L)
  expect_equal(nrow(ia$replicates[[2]]), 20L)
  expect_equal(nrow(ia$failures), 0L)
})

test_that('replicate scale and centering agree with survey reference', {
  ds <- pair(); rp <- lapply(ds, survey::as.svrepdesign, type = 'JKn', mse = FALSE)
  dec <- perfshift_decompose(perfshift_fit(perfshift_design(rp[[1]], rp[[2]]), ~risk, ~y, ~x, folds = 1), 'brier')
  z <- perfshift_infer(dec)
  fun <- function(w, data) sum(w * (data$y - data$risk)^2) / sum(w)
  v <- sum(vapply(rp, function(d) as.numeric(stats::vcov(survey::withReplicates(d, fun))), numeric(1)))
  expect_equal(unname(z$covariance['delta:brier', 'delta:brier']), v, tolerance = 1e-12)
})

test_that('linked resampling preserves exact cancellation for duplicated waves', {
  ds <- pair(); sd <- perfshift_design(ds[[1]], ds[[1]], relation = 'linked', link = 'psu')
  dec <- perfshift_decompose(perfshift_fit(sd, ~risk, ~y, ~x))
  z <- perfshift_infer(dec)
  expect_equal(unname(dec$components['delta', ]), c(0, 0))
  expect_lt(z$covariance['delta:brier', 'delta:brier'], 1e-25)
  expect_true(identical(dec$fit$folds[[1]], dec$fit$folds[[2]]))
})

test_that('joint covariance matches a paired cluster contrast reference', {
  ds <- pair(linked = TRUE); dec <- perfshift_decompose(fit_pair(ds, 'linked', 1), 'brier')
  z <- perfshift_infer(dec); a <- ds[[1]]$variables; b <- ds[[2]]$variables
  a$lossdiff <- (b$y - b$risk)^2 - (a$y - a$risk)^2
  ref <- survey::svydesign(~psu, strata = ~strata, weights = ~weight, data = a, nest = TRUE)
  r <- survey::as.svrepdesign(ref, type = 'JKn', mse = TRUE)
  expect_equal(unname(z$covariance['delta:brier', 'delta:brier']), as.numeric(stats::vcov(survey::svymean(~lossdiff, r))), tolerance = 1e-12)
})

test_that('bootstrap reproducibility does not modify caller RNG', {
  d <- perfshift_decompose(fit_pair()); set.seed(77); before <- .Random.seed
  a <- perfshift_infer(d, method = 'bootstrap', B = 12, seed = 5)
  expect_identical(.Random.seed, before)
  b <- perfshift_infer(d, method = 'bootstrap', B = 12, seed = 5)
  expect_equal(a$replicates, b$replicates)
})

test_that('failures are retained and prevent partial-ensemble intervals', {
  ds <- pair(); rp <- lapply(ds, survey::as.svrepdesign, type = 'JKn', mse = TRUE)
  W <- as.matrix(stats::weights(rp[[1]], 'analysis')); W[, 1] <- 0
  rp[[1]]$repweights <- W; rp[[1]]$combined.weights <- TRUE
  dec <- perfshift_decompose(perfshift_fit(perfshift_design(rp[[1]], rp[[2]]), ~risk, ~y, ~x, folds = 1))
  expect_warning(z <- perfshift_infer(dec), 'failed')
  expect_equal(nrow(z$failures), 1L)
  expect_true(all(is.na(z$table$lower)))
  expect_true(all(is.na(z$replicates[[1]][1, ])))
})

test_that('unsupported dependence declarations fail explicitly', {
  ds <- pair(); expect_error(perfshift_design(ds[[1]], ds[[2]], 'linked'), 'shared PSU')
  ds[[2]]$variables$psu[1] <- 200
  expect_error(perfshift_design(ds[[1]], ds[[2]], 'linked', link = 'psu'), 'one-to-one')
  rp <- survey::as.svrepdesign(pair()[[1]])
  expect_error(perfshift_fit(perfshift_design(rp, rp), ~risk, ~y, ~x), 'fold_unit')
})

test_that('reporting and equivalence preserve scale and margins', {
  z <- perfshift_infer(perfshift_decompose(fit_pair(), 'brier'))
  e <- perfshift_equivalence(z, c(brier = .1))
  expect_equal(nrow(e), 3L)
  expect_equal(e$equivalent, e$equivalence_lower > -.1 & e$equivalence_upper < .1)
  expect_match(perfshift_report(z)$diagnostics$harmonization_status, 'unverified')
  expect_error(perfshift_equivalence(z, c(auc = .1)), 'match')
})

test_that('Fay weights and independent unequal replicate counts use agency scales', {
  ds <- pair()
  for (i in 1:2) {
    v <- ds[[i]]$variables
    v$strata <- ceiling(v$psu / 2)
    ds[[i]] <- survey::svydesign(~psu, strata=~strata, weights=~weight, data=v, nest=TRUE)
  }
  a <- survey::as.svrepdesign(ds[[1]], type='Fay', fay.rho=.3, mse=TRUE)
  b <- survey::as.svrepdesign(ds[[2]], type='JKn', mse=TRUE)
  dec <- perfshift_decompose(perfshift_fit(perfshift_design(a,b), ~risk, ~y, ~x, folds=1), 'brier')
  inf <- perfshift_infer(dec)
  fun <- function(w,data) sum(w*(data$y-data$risk)^2)/sum(w)
  ref <- sum(vapply(list(a,b),function(d) as.numeric(stats::vcov(survey::withReplicates(d,fun))),numeric(1)))
  expect_equal(unname(inf$covariance['delta:brier','delta:brier']),ref,tolerance=1e-12)
  expect_false(nrow(inf$replicates[[1]])==nrow(inf$replicates[[2]]))
})

test_that('cluster folds never split PSUs and measurement changes are visible', {
  f <- fit_pair()
  for(i in 1:2) expect_true(all(vapply(split(f$folds[[i]],f$design$info[[i]]$key),function(x)length(unique(x)),integer(1))==1L))
  h <- data.frame(variable='y',source0='y',source1='y',definition0='event',definition1='event',instrument0='A',instrument1='B')
  d <- pair(); sd <- perfshift_design(d[[1]],d[[2]],harmonize=h)
  r <- perfshift_report(perfshift_decompose(perfshift_fit(sd,~risk,~y,~x)))
  expect_match(r$diagnostics$harmonization_status,'measurement changes')
  d[[1]]$variables$record_id <- seq_len(nrow(d[[1]]$variables))
  d[[2]]$variables$record_id <- seq_len(nrow(d[[2]]$variables))
  expect_error(perfshift_design(d[[1]],d[[2]],fold_unit='record_id'),'cannot split')
})
