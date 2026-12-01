.auc <- function(p, A, B) cpp_auc(p, A, B)$estimate

.calibration <- function(p, A, B) cpp_calibration(p, A, B)

#' Specify net benefit thresholds
#' @param thresholds Numeric vector strictly between zero and one.
#' @return A named list of perfshift_metric specifications.
#' @export
net_benefit <- function(thresholds) {
  if (!is.numeric(thresholds) || any(!is.finite(thresholds) | thresholds <= 0 | thresholds >= 1))
    stop('Thresholds must lie in (0,1)')
  lapply(thresholds, function(t) perfshift_metric(paste0('nb_', format(t, trim = TRUE)),
    local({ threshold <- t; function(score, cases, controls)
      sum((score >= threshold) * (cases - threshold / (1 - threshold) * controls)) })))
}

#' Define a functional of augmented case and control measures
#' @param name Unique metric name.
#' @param fun Function with arguments score, cases and controls, returning one finite number.
#' @return A perfshift_metric object. The user is responsible for smoothness and interpretation.
#' @export
perfshift_metric <- function(name, fun) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name) || !is.function(fun))
    stop('Supply a nonempty metric name and a function')
  structure(list(name = name, fun = fun), class = 'perfshift_metric')
}

.metric_specs <- function(metrics) {
  if (is.character(metrics)) metrics <- as.list(metrics)
  if (inherits(metrics, 'perfshift_metric')) metrics <- list(metrics)
  built <- c('auc', 'logloss', 'pr_auc', 'brier', 'scaled_brier', 'prevalence', 'oe', 'citl', 'cal_slope', 'cal_intercept')
  out <- lapply(metrics, function(m) {
    if (inherits(m, 'perfshift_metric')) return(m)
    if (!is.character(m) || length(m) != 1L || !m %in% built) stop('Unknown metric specification')
    perfshift_metric(m, local({ nm <- m; function(score, cases, controls) {
      p <- score; A <- cases; B <- controls; P <- A + B; mu <- sum(A)
      switch(nm, auc = .auc(p, A, B), prevalence = mu,
        logloss = -sum(A * log(p) + B * log1p(-p)),
        pr_auc = cpp_pr_auc(p, A, B),
        brier = sum(A * (1 - p)^2 + B * p^2),
        scaled_brier = 1 - sum(A * (1 - p)^2 + B * p^2) / (mu * (1 - mu)),
        oe = mu / sum(P * p),
        citl = stats::uniroot(function(a) sum(A - P * stats::plogis(a + stats::qlogis(p))), c(-50, 50), tol = 1e-10)$root,
        cal_intercept = .calibration(p, A, B)[1L],
        cal_slope = .calibration(p, A, B)[2L])
    }}))
  })
  names(out) <- vapply(out, `[[`, character(1), 'name')
  if (anyDuplicated(names(out)) || !length(out)) stop('Metrics must have distinct names')
  out
}

.cells <- function(fit, nuisance, specs) {
  if (!is.null(fit$extension)) return(.extended_cells(fit, nuisance, specs))
  n <- fit$n; ids <- list(seq_len(n[1]), n[1] + seq_len(n[2]))
  laws <- list(); E <- matrix(NA_real_, 4L, length(specs),
                           dimnames = list(c('00', '01', '10', '11'), names(specs)))
  for (a in 1:2) for (b in 1:2) {
    nm <- paste0(a - 1L, b - 1L); ia <- ids[[a]]; ib <- ids[[b]]
    A <- B <- numeric(sum(n)); wa <- nuisance$weights[[a]]; wb <- nuisance$weights[[b]]
    if (a == b) {
      A[ia] <- wa * fit$y[ia]; B[ia] <- wa * (1 - fit$y[ia])
    } else {
      m <- nuisance$m[[b]]
      r <- if (a == 2L) nuisance$ratio else 1 / nuisance$ratio
      A[ia] <- wa * m[ia]; B[ia] <- wa * (1 - m[ia])
      residual <- wb * r[ib] * (fit$y[ib] - m[ib])
      A[ib] <- residual; B[ib] <- -residual
    }
    if (sum(A) <= 0 || sum(B) <= 0 || !is.finite(sum(A) + sum(B)))
      stop('Augmented class mass outside (0,1) in cell ', nm)
    E[nm, ] <- vapply(specs, function(s) {
      val <- s$fun(fit$p, A, B)
      if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) stop('Metric must return one finite number')
      val
    }, numeric(1))
    laws[[nm]] <- list(cases = A, controls = B)
  }
  list(cells = E, laws = laws)
}

.contrast <- function(fit = NULL) {
  if (!is.null(fit$p1)) return(.three_contrast())
  rbind(delta = c(-1, 0, 0, 1),
  case_mix = c(-.5, -.5, .5, .5), outcome = c(-.5, .5, -.5, .5),
  interaction = c(1, -1, -1, 1), contrast = c(0, -1, 1, 0),
  cm_first = c(-1, 0, 1, 0), cm_second = c(0, -1, 0, 1),
  outcome_first = c(-1, 1, 0, 0), outcome_second = c(0, 0, -1, 1))
}

#' Decompose four hybrid population metrics
#' @param fit A perfshift_fit object.
#' @param metrics Character vector or list of built-in names and perfshift_metric objects.
#' @param score1 Optional updated fixed rule column/formula/function, evaluated
#'   in both samples; adds the prediction-rule contribution.
#' @param overlap_weight Use the estimated common tilt e(V)(1-e(V)). The target
#'   then depends on membership-model correctness.
#' @param project_nonnegative Match the metric family's moments with an
#'   optional nonnegative KL projection. Infeasible or uncertified solves fail.
#' @param foldwise Average complete held-out-fold metrics, including only
#'   within-fold rank pairs.
#' @return A perfshift_decomposition with cells, components and augmented measures.
#' @export
perfshift_decompose <- function(fit, metrics = c('auc', 'brier'), score1 = NULL,
                                overlap_weight = FALSE, project_nonnegative = FALSE, foldwise = FALSE) {
  if (!inherits(fit, 'perfshift_fit')) stop('Use perfshift_fit first')
  if (!is.null(score1)) {
    fit$p1 <- unlist(lapply(fit$design$info, function(z)
      if (is.function(score1)) score1(z$data) else .column(score1, z$data)), use.names = FALSE)
    if (length(fit$p1) != sum(fit$n) || any(!is.finite(fit$p1) | fit$p1 <= 0 | fit$p1 >= 1))
      stop('Updated scores must lie in (0,1) in both evaluation samples')
  }
  if (!is.null(score1) || overlap_weight || project_nonnegative || foldwise)
    fit$extension <- list(overlap = overlap_weight, project = project_nonnegative, foldwise = foldwise)
  specs <- .metric_specs(metrics); out <- .cells(fit, fit$nuisance, specs)
  structure(c(out, list(components = .contrast(fit) %*% out$cells, fit = fit,
                        metrics = specs)), class = 'perfshift_decomposition')
}
