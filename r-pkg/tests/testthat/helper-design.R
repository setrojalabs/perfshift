pair <- function(linked = FALSE, seed = 12) {
  d <- perfshift_example(psus = 10, size = 18, linked = linked, seed = seed)
  lapply(d, function(x) survey::svydesign(~psu, strata = ~strata,
                                        weights = ~weight, data = x, nest = TRUE))
}
fit_pair <- function(d = pair(), relation = 'independent', folds = 2) {
  sd <- perfshift_design(d[[1]], d[[2]], relation = relation,
                     link = if (relation == 'linked') 'psu' else NULL)
  perfshift_fit(sd, ~risk, ~y, ~x, folds = folds)
}
