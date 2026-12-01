test_that('sorted AUC agrees with a separate quadratic oracle including ties', {
  p <- c(.1, .5, .5, .9); a <- c(.02, -.01, .2, .15); b <- c(.3, .2, -.1, .24)
  K <- outer(p, p, function(x, y) (x > y) + .5 * (x == y))
  expect_equal(perfshift:::.auc(p, a, b), sum(K * outer(a, b)) / sum(a) / sum(b), tolerance = 1e-14)
})

test_that('observed cells agree with direct weighted Brier and AUC calculations', {
  fit <- fit_pair(); dec <- perfshift_decompose(fit)
  for (t in 1:2) {
    d <- fit$design$info[[t]]$data; w <- d$weight / sum(d$weight)
    K <- outer(d$risk, d$risk, function(x, y) (x > y) + .5 * (x == y))
    auc <- sum(K * outer(w * d$y, w * (1 - d$y))) / sum(w * d$y) / sum(w * (1 - d$y))
    expect_equal(unname(dec$cells[c('00', '11')[t], 'auc']), auc)
    expect_equal(unname(dec$cells[c('00', '11')[t], 'brier']), sum(w * (d$y - d$risk)^2))
  }
})

test_that('Shapley sums and path identities hold exactly', {
  dec <- perfshift_decompose(fit_pair(), c('auc', 'brier', 'prevalence', 'oe', 'citl', 'cal_slope', 'cal_intercept', 'scaled_brier'))
  z <- dec$components
  expect_equal(z['case_mix', ] + z['outcome', ], z['delta', ], tolerance = 1e-14)
  expect_equal(z['cm_second', ] - z['cm_first', ], z['interaction', ], tolerance = 1e-14)
  expect_equal(z['case_mix', ] - z['outcome', ], z['contrast', ], tolerance = 1e-14)
  expect_true(all(perfshift_diagnose(dec)$feasibility$calibration_feasible))
})

test_that('population augmented mass has the product-error identity', {
  pa <- c(.15, .25, .60); pb <- c(.5, .3, .2); m <- c(.1, .4, .7)
  mt <- c(.2, .3, .6); r <- c(.4, .9, 2.8)
  augmented <- pa * mt + pb * r * (m - mt)
  expect_equal(augmented - pa * m, pb * (pa / pb - r) * (mt - m))
  expect_equal(pa * mt + pb * (pa / pb) * (m - mt), pa * m)
  expect_equal(pa * m + pb * r * (m - m), pa * m)
})

test_that('period swapping exchanges cell labels and negates contributions', {
  ds <- pair(); f <- fit_pair(ds, folds = 1); g <- fit_pair(rev(ds), folds = 1)
  a <- perfshift_decompose(f); b <- perfshift_decompose(g)
  expect_equal(unname(a$cells), unname(b$cells[c('11', '10', '01', '00'), ]), tolerance = 1e-8)
  expect_equal(a$components[c('case_mix', 'outcome'), ], -b$components[c('case_mix', 'outcome'), ], tolerance = 1e-8)
})

test_that('positive weight rescaling does not alter estimands', {
  ds <- pair(); f <- fit_pair(ds, folds = 1)
  ds[[1]]$prob <- ds[[1]]$prob / 7
  g <- fit_pair(ds, folds = 1)
  expect_equal(perfshift_decompose(f)$cells, perfshift_decompose(g)$cells, tolerance = 1e-10)
})

test_that('custom metrics and net benefit use the declared measures', {
  spec <- perfshift_metric('custom_brier', function(score, cases, controls) sum(cases * (1 - score)^2 + controls * score^2))
  x <- perfshift_decompose(fit_pair(), c(list('brier', spec), net_benefit(c(.1, .2))))
  expect_equal(unname(x$cells[, 1]), unname(x$cells[, 2]))
  expect_true(all(c('nb_0.1', 'nb_0.2') %in% colnames(x$cells)))
})

test_that('invalid outcomes, scores and singular calibration are rejected', {
  ds <- pair(); ds[[1]]$variables$y[1] <- 2
  expect_error(fit_pair(ds), 'binary')
  ds <- pair(); ds[[1]]$variables$risk[1] <- 0
  expect_error(fit_pair(ds), 'strictly')
  expect_error(perfshift:::.calibration(rep(.5, 3), c(.1, .1, .2), c(.2, .2, .2)), 'feasibility')
  expect_error(perfshift_metric('', identity), 'nonempty')
})
