# Copyright (C) 2026 Sunday A. Adetunji and Oluwatimileyin C. Adetunji
# SPDX-License-Identifier: GPL-3.0-only

.with_seed <- function(seed, fun) {
  existed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (existed) old <- get('.Random.seed', envir = .GlobalEnv)
  on.exit(if (existed) assign('.Random.seed', old, envir = .GlobalEnv) else
    if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE))
      rm('.Random.seed', envir = .GlobalEnv))
  set.seed(seed)
  fun()
}

.column <- function(x, data) {
  if (inherits(x, 'formula')) {
    z <- stats::model.frame(x, data, na.action = stats::na.fail)
    if (ncol(z) != 1L) stop('Expected a single-variable formula')
    z[[1L]]
  } else if (is.character(x) && length(x) == 1L && x %in% names(data)) {
    data[[x]]
  } else stop('Supply a column name or one-variable formula')
}

.unit_key <- function(strata, unit) paste0(nchar(strata), ':', strata, ':', unit)

#' Pair two survey designs
#' @param round_a,round_b A survey.design or svyrep.design object.
#' @param relation Independent, linked ordinary designs, or joint_replicates.
#'   The latter declares that both replicate matrices are one valid joint plan
#'   with corresponding columns and identical variance metadata.
#' @param link Shared PSU column, required for linked ordinary designs.
#' @param fold_unit Optional column used for cluster cross-fitting. Required
#'   for replicate-only designs when folds exceed one. It must identify every
#'   first-stage dependence unit, not just individuals within a PSU.
#' @param harmonize Optional data frame recording variable, source0, source1,
#'   definition0, definition1, instrument0 and instrument1.
#' @return A perfshift_design object retaining both survey designs.
#' @examples
#' library(survey)
#' dat <- perfshift_example()
#' des <- lapply(dat, function(d) svydesign(~psu, strata = ~strata,
#'   weights = ~weight, data = d, nest = TRUE))
#' dsn <- perfshift_design(des[[1]], des[[2]])
#' fit <- perfshift_fit(dsn, ~risk, ~y, ~x)
#' dec <- perfshift_decompose(fit, c("auc", "brier"))
#' perfshift_report(dec)
#' @export
perfshift_design <- function(round_a, round_b, relation = c('independent', 'linked', 'joint_replicates'),
                         link = NULL, fold_unit = NULL, harmonize = NULL) {
  relation <- match.arg(relation)
  designs <- list(round_a, round_b)
  info <- lapply(designs, function(d) {
    if (!inherits(d, 'survey.design') && !inherits(d, 'svyrep.design'))
      stop('Inputs must be survey.design or svyrep.design objects')
    if (is.null(d$variables)) stop('In-memory survey designs are required')
    rep <- inherits(d, 'svyrep.design')
    w <- as.numeric(stats::weights(d, type = 'sampling'))
    if (length(w) != nrow(d$variables) || any(!is.finite(w) | w <= 0))
      stop('Full-sample weights must be finite and positive')
    if (!rep && ncol(d$cluster) > 1L)
      stop('Convert multistage designs to valid replicate weights upstream')
    strata <- if (rep) rep('replicate', length(w)) else as.character(d$strata[, 1L])
    unit <- if (!is.null(fold_unit)) as.character(.column(fold_unit, d$variables)) else
      if (!rep) as.character(d$cluster[, 1L]) else NULL
    if (!is.null(unit) && (anyNA(unit) || anyNA(strata))) stop('Missing design identifiers')
    key <- if (is.null(unit)) NULL else .unit_key(strata, unit)
    psukey <- if (rep) NULL else .unit_key(strata, as.character(d$cluster[, 1L]))
    if (!rep && !is.null(fold_unit) && any(vapply(split(key, psukey),
        function(z) length(unique(z)) > 1L, logical(1))))
      stop('fold_unit cannot split a survey PSU')
    list(data = d$variables, weights = w, strata = strata, unit = unit,
         key = as.character(key), psukey = psukey, replicate = rep)
  })
  if (relation == 'joint_replicates') {
    if (!all(vapply(info, `[[`, logical(1), 'replicate')) || is.null(link))
      stop('Joint replication requires two svyrep.design objects and a global shared dependence-unit key via link')
    d0 <- designs[[1]]; d1 <- designs[[2]]
    if (ncol(d0$repweights) != ncol(d1$repweights) ||
        !isTRUE(all.equal(d0$scale, d1$scale)) ||
        !isTRUE(all.equal(d0$rscales, d1$rscales)) ||
        !identical(isTRUE(d0$mse), isTRUE(d1$mse)))
      stop('Joint replicate matrices must have the same column count, scale, rscales and mse convention')
    for (t in 1:2) {
      unit <- as.character(.column(link, info[[t]]$data))
      if (anyNA(unit)) stop('Missing joint dependence-unit key')
      info[[t]]$unit <- unit; info[[t]]$key <- .unit_key('joint', unit)
    }
  }
  if (relation == 'linked') {
    if (is.null(link)) stop('Linked samples require a shared PSU column via link')
    if (any(vapply(info, `[[`, logical(1), 'replicate')))
      stop('Linked replicate-only designs are not supported in this release')
    for (t in 1:2) {
      pop <- designs[[t]]$fpc$popsize
      if (!is.null(pop) && any(is.finite(pop)))
        stop('Linked inference currently requires with-replacement first-stage designs')
      unit <- as.character(.column(link, info[[t]]$data))
      if (anyNA(unit)) stop('Missing shared PSU identifiers')
      # The link must map one-to-one to the survey PSU, within each stratum.
      tab <- unique(data.frame(original = info[[t]]$psukey,
                  shared = .unit_key(info[[t]]$strata, unit)))
      if (anyDuplicated(tab$original) || anyDuplicated(tab$shared))
        stop('link must identify survey PSUs one-to-one within strata')
      info[[t]]$unit <- unit
      info[[t]]$key <- .unit_key(info[[t]]$strata, unit)
    }
    if (!setequal(info[[1]]$key, info[[2]]$key))
      stop('Linked inference requires identical observed PSU frames in both periods')
    if (any(table(unique(data.frame(s = info[[1]]$strata,
                                   k = info[[1]]$key))$s) < 2L))
      stop('Linked inference needs at least two PSUs per stratum')
  }
  if (!is.null(harmonize)) {
    req <- c('variable', 'source0', 'source1', 'definition0', 'definition1',
             'instrument0', 'instrument1')
    if (!is.data.frame(harmonize) || !all(req %in% names(harmonize)))
      stop('harmonize must contain: ', paste(req, collapse = ', '))
    if (anyNA(harmonize[req])) stop('Harmonization entries cannot be missing')
  }
  structure(list(designs = designs, info = info, relation = relation,
                 link = link, fold_unit = fold_unit, harmonize = harmonize),
            class = 'perfshift_design')
}

.folds <- function(info, K) {
  if (K == 1L) return(rep(1L, nrow(info$data)))
  if (!length(info$key)) stop('Specify fold_unit for replicate-only cross-fitting, or use folds = 1')
  frame <- unique(data.frame(key = info$key, strata = info$strata))
  if (nrow(frame) < 2L * K) stop('Need at least twice as many PSUs as folds')
  # Randomize units within strata, then cycle across the full ordered frame.
  # This distributes small strata across folds without splitting a PSU.
  o <- order(frame$strata, stats::runif(nrow(frame)))
  f <- integer(nrow(frame)); f[o] <- rep(seq_len(K), length.out = nrow(frame))
  f[match(info$key, frame$key)]
}

.logistic <- function(X, y, w, newX) {
  beta <- cpp_regression(X, y, w, TRUE)
  stats::plogis(as.numeric(newX %*% beta))
}

.refit <- function(fit, weights) {
  if (any(vapply(weights, function(w) any(!is.finite(w) | w < 0) || sum(w) <= 0, logical(1))))
    stop('Invalid replicate weights')
  n <- fit$n; ids <- list(seq_len(n[1]), n[1] + seq_len(n[2]))
  f <- unlist(fit$folds); y <- fit$y; X <- fit$X; Z <- fit$Z
  m <- list(numeric(sum(n)), numeric(sum(n))); e <- numeric(sum(n))
  for (k in seq_len(fit$K)) {
    train <- lapply(1:2, function(t) if (fit$K == 1L) ids[[t]] else ids[[t]][fit$folds[[t]] != k])
    test <- if (fit$K == 1L) seq_len(sum(n)) else which(f == k)
    ws <- lapply(1:2, function(t) { w <- weights[[t]][match(train[[t]], ids[[t]])]; w / sum(w) })
    tr <- unlist(train)
    ratio_fit <- if (is.null(fit$ratio_learner)) .logistic else fit$ratio_learner
    risk_fit <- if (is.null(fit$risk_learner)) .logistic else fit$risk_learner
    prediction <- ratio_fit(Z[tr, , drop = FALSE], rep(0:1, lengths(train)),
                            unlist(ws), Z[test, , drop = FALSE])
    if (!is.numeric(prediction) || length(prediction)!=length(test))
      stop('Ratio learner must return one probability per prediction row')
    e[test] <- prediction
    for (t in 1:2) {
      prediction <- risk_fit(X[train[[t]], , drop = FALSE],
        y[train[[t]]], ws[[t]], X[test, , drop = FALSE])
      if (!is.numeric(prediction) || length(prediction)!=length(test))
        stop('Risk learner must return one probability per prediction row')
      m[[t]][test] <- prediction
    }
  }
  if (any(!is.finite(e) | e <= 0 | e >= 1)) stop('Density odds are not finite and positive')
  if (any(!is.finite(unlist(m)) | unlist(m) < 0 | unlist(m) > 1)) stop('Risk learner must return probabilities in [0,1]')
  list(m = m, ratio = e / (1 - e), weights = lapply(weights, function(w) w / sum(w)))
}

#' Fit survey-weighted nuisance models
#' @param design A perfshift_design object.
#' @param score Fixed risk-score column, one-variable formula, or function of a data frame.
#' @param outcome Binary 0/1 outcome column or one-variable formula.
#' @param casemix One-sided outcome-risk model formula.
#' @param ratio One-sided density-ratio formula, defaulting to casemix.
#' @param folds Number of PSU folds. One disables cross-fitting. Fold labels
#'   are held fixed during all variance replicates.
#' @param seed Integer random seed. The caller's RNG state is restored.
#' @param external_score Must be TRUE; uncertainty from training the score is outside the scope.
#' @param risk_learner,ratio_learner Optional functions of X, y, weights and newX,
#'   returning probabilities. Each call must refit using the supplied weights.
#'   A callback does not establish learner-specific asymptotic validity.
#' @return A perfshift_fit object with design, model matrices, folds and nuisances.
#' @export
perfshift_fit <- function(design, score, outcome, casemix, ratio = casemix,
                      folds = 2L, seed = 1L, external_score = TRUE,
                      risk_learner = NULL, ratio_learner = NULL) {
  if (!inherits(design, 'perfshift_design')) stop('Use perfshift_design first')
  if (!isTRUE(external_score)) stop('Supply scores fixed independently of evaluation samples')
  if (length(folds) != 1L || !is.finite(folds) || folds < 1 || folds != as.integer(folds))
    stop('folds must be a positive integer')
  ds <- lapply(design$info, `[[`, 'data'); n <- vapply(ds, nrow, integer(1))
  y <- unlist(lapply(ds, function(d) .column(outcome, d)), use.names = FALSE)
  p <- unlist(lapply(ds, function(d) if (is.function(score)) score(d) else .column(score, d)), use.names = FALSE)
  if (!is.numeric(y) || anyNA(y) || any(!y %in% 0:1)) stop('Outcome must be numeric binary 0/1 without missing values')
  if (!is.numeric(p) || length(p) != sum(n) || any(!is.finite(p) | p <= 0 | p >= 1))
    stop('Scores must be finite probabilities strictly inside (0,1)')
  covars <- unique(c(all.vars(casemix), all.vars(ratio)))
  if (!all(vapply(ds, function(d) all(covars %in% names(d)), logical(1))))
    stop('Nuisance variables are missing from one period')
  all <- if (length(covars)) rbind(ds[[1]][covars], ds[[2]][covars]) else
    data.frame(.row = seq_len(sum(n)))
  matrix_for <- function(form) {
    if (!inherits(form, 'formula') || length(form) != 2L) stop('Use one-sided nuisance formulas')
    mf <- stats::model.frame(form, all, na.action = stats::na.fail)
    stats::model.matrix(form, mf)
  }
  X <- matrix_for(casemix); Z <- matrix_for(ratio)
  fs <- .with_seed(seed, function() {
    if (design$relation == 'joint_replicates') {
      key <- unlist(lapply(design$info, `[[`, 'key'))
      f <- .folds(list(key=key,strata=rep('joint',sum(n)),data=data.frame(row=seq_len(sum(n)))),folds)
      return(list(f[seq_len(n[1])], f[n[1]+seq_len(n[2])]))
    }
    a <- .folds(design$info[[1]], folds)
    b <- if (design$relation == 'linked') a[match(design$info[[2]]$key, design$info[[1]]$key)] else .folds(design$info[[2]], folds)
    list(a, b)
  })
  fit <- list(design = design, p = p, y = y, X = X, Z = Z, n = n,
              K = as.integer(folds), folds = fs, seed = seed,
              casemix = casemix, ratio_formula = ratio, external_score = TRUE,
              risk_learner = risk_learner, ratio_learner = ratio_learner)
  fit$nuisance <- .refit(fit, lapply(design$info, `[[`, 'weights'))
  structure(fit, class = 'perfshift_fit')
}
