# Copyright (C) 2026 Sunday A. Adetunji and Oluwatimileyin C. Adetunji
# SPDX-License-Identifier: GPL-3.0-only

#' Unit-weight or weighted cohort interface
#' @param wave0,wave1 Data frames with harmonized variables.
#' @param psu,strata,weights Column names; NULL assigns independent row PSUs,
#'   a single stratum or unit weights, respectively.
#' @param relation Independent or linked identical observed cluster frames.
#' @return A perfshift_design object.
#' @export
perfshift_cohort <- function(wave0, wave1, psu = NULL, strata = NULL,
                            weights = NULL, relation = c('independent', 'linked')) {
  relation <- match.arg(relation)
  if (relation == 'linked' && is.null(psu)) stop('Linked cohorts require explicit shared cluster identifiers')
  designs <- lapply(list(wave0, wave1), function(d) {
    d$.perfshift_psu <- if (is.null(psu)) seq_len(nrow(d)) else d[[psu]]
    d$.perfshift_stratum <- if (is.null(strata)) 1L else d[[strata]]
    d$.perfshift_weight <- if (is.null(weights)) 1 else d[[weights]]
    survey::svydesign(~.perfshift_psu, strata = ~.perfshift_stratum,
                      weights = ~.perfshift_weight, data = d, nest = TRUE)
  })
  perfshift_design(designs[[1]], designs[[2]], relation = relation,
                  link = if (relation == 'linked') '.perfshift_psu' else NULL)
}

#' Exact attribution for a declared coalition game
#' @param game Numeric vector of length 2^d in integer bit-mask order.
#' @return One Shapley contribution per factor. A game is descriptive unless
#'   separately justified by causal identification assumptions.
#' @export
perfshift_shapley <- function(game) cpp_shapley(game)

#' Moment-preserving nonnegative projection
#' @param mass Nonnegative covariate masses, allowing zero donor-only support.
#' @param baseline Interior baseline conditional risks.
#' @param cases Signed augmented case masses.
#' @param basis Matrix containing every required case-moment function.
#' @param tolerance Maximum absolute moment error.
#' @return Diagnostic list. On failure cases and controls are NULL; failure
#'   is not a certificate of infeasibility. No last iterate is used as a law.
#' @export
perfshift_project <- function(mass, baseline, cases, basis, tolerance = 1e-9) {
  basis <- as.matrix(basis)
  target <- as.numeric(crossprod(cases, basis))
  z <- cpp_project(mass, baseline, basis, target, tol = tolerance)
  if (!isTRUE(z$converged)) { z$cases <- NULL; z$controls <- NULL }
  z
}

.three_contrast <- function() {
  out <- t(vapply(seq_len(8), function(j) {
    e <- numeric(8); e[j] <- 1
    c(e[8]-e[1], cpp_three_factor(e))
  }, numeric(4)))
  out <- t(out)
  dimnames(out) <- list(c('delta', 'case_mix', 'outcome', 'prediction_rule'),
                        c('000','001','010','011','100','101','110','111'))
  out
}

.projection_basis <- function(scores, P, names) {
  basis <- matrix(1, length(P), 1)
  known <- c('auc','brier','scaled_brier','prevalence','oe','citl','cal_slope','cal_intercept','logloss','pr_auc')
  if (any(!names %in% known)) stop('Custom metrics require an explicitly declared projection basis via perfshift_project')
  for (p in scores) {
    if ('auc' %in% names) {
      g <- match(p, sort(unique(p))); mass <- as.numeric(rowsum(P, g))
      basis <- cbind(basis, (cumsum(mass)-mass/2)[g])
    }
    if (any(c('brier','scaled_brier') %in% names)) basis <- cbind(basis, p)
    if (any(c('cal_slope','cal_intercept','logloss') %in% names)) basis <- cbind(basis, stats::qlogis(p))
    if ('pr_auc' %in% names) {
      vals <- sort(unique(p))
      for (v in head(vals, -1L)) basis <- cbind(basis, as.numeric(p == v))
    }
  }
  basis
}

.extended_cells <- function(fit, nuisance, specs) {
  N <- sum(fit$n); period <- rep(1:2, fit$n)
  scores <- list(fit$p); if (!is.null(fit$p1)) scores[[2]] <- fit$p1
  ext <- fit$extension
  fold <- unlist(fit$folds); groups <- if (ext$foldwise) seq_len(fit$K) else 0L
  omega <- if (ext$overlap) nuisance$ratio/(1+nuisance$ratio)^2 else rep(1, N)
  averages <- list(); laws <- list(); diagnostics <- list()
  for (k in groups) {
    w <- unlist(nuisance$weights) * if (k == 0L) 1 else as.numeric(fold == k)
    ws <- lapply(1:2, function(a) { z <- w * (period == a); if (sum(z) <= 0) stop('Empty evaluation fold'); z/sum(z) })
    E <- matrix(NA_real_, 4*length(scores), length(specs)); rows <- character(); row <- 0L
    for (a in 1:2) for (b in 1:2) {
      normalizer <- sum(ws[[a]]*omega); P <- ws[[a]]*omega/normalizer
      A <- if (a == b) P*fit$y else P*nuisance$m[[b]] +
        ws[[b]]*omega/normalizer*(if (a == 2) nuisance$ratio else 1/nuisance$ratio)*(fit$y-nuisance$m[[b]])
      B <- P-A
      projection <- 'not_requested'
      if (ext$project) {
        z <- perfshift_project(P, nuisance$m[[b]], A, .projection_basis(scores, P, names(specs)))
        if (!isTRUE(z$converged)) stop('Projection has no certified solution in cell ', a-1, b-1, ': ', z$status)
        A <- z$cases; B <- z$controls; projection <- z$status
      }
      if (sum(A) <= 0 || sum(B) <= 0) stop('Augmented class mass outside (0,1)')
      for (c in seq_along(scores)) {
        row <- row+1L; label <- paste0(a-1L,b-1L,if (length(scores)==2) c-1L else '')
        rows[row] <- label
        E[row, ] <- vapply(specs, function(s) {
          v <- s$fun(scores[[c]], A, B)
          if (length(v) != 1L || !is.finite(v)) stop('Metric is not finite')
          v
        }, numeric(1))
        key <- paste0(k, ':', label)
        laws[[key]] <- list(cases = A, controls = B, score = scores[[c]])
        diagnostics[[key]] <- list(projection = projection, case_mass = sum(A),
          negative_mass = -sum(pmin(A,0))-sum(pmin(B,0)))
      }
    }
    dimnames(E) <- list(rows, names(specs)); averages[[length(averages)+1L]] <- E
  }
  list(cells = Reduce(`+`, averages)/length(averages), laws = laws,
       extension_diagnostics = diagnostics)
}
