#' Diagnose augmented measures and overlap
#' @param object A perfshift_decomposition or perfshift_inference object.
#' @return A list containing overlap, effective sample sizes, balance,
#'   calibration feasibility, negative mass, and harmonization status.
#' @export
perfshift_diagnose <- function(object) {
  d <- if (inherits(object, 'perfshift_inference')) object$decomposition else object
  if (!inherits(d, 'perfshift_decomposition')) stop('Use perfshift_decompose first')
  fit <- d$fit; nu <- fit$nuisance; n <- fit$n
  ix <- list(seq_len(n[1]), n[1] + seq_len(n[2]))
  ess <- function(w) sum(w)^2 / sum(w^2)
  overlap <- data.frame(period = 0:1,
    minimum_ratio = vapply(ix, function(i) min(nu$ratio[i]), numeric(1)),
    maximum_ratio = vapply(ix, function(i) max(nu$ratio[i]), numeric(1)),
    survey_ess = vapply(nu$weights, ess, numeric(1)),
    transported_ess = c(ess(nu$weights[[1]] * nu$ratio[ix[[1]]]),
                        ess(nu$weights[[2]] / nu$ratio[ix[[2]]])))
  balance <- do.call(rbind, lapply(1:2, function(a) {
    b <- 3L - a; w <- nu$weights[[b]] * (if (a == 2) nu$ratio[ix[[b]]] else 1 / nu$ratio[ix[[b]]])
    w <- w / sum(w)
    target <- colSums(fit$Z[ix[[a]], , drop = FALSE] * nu$weights[[a]])
    data.frame(target_period = a - 1L, variable = colnames(fit$Z),
      target_mean = target, source_mean = colSums(fit$Z[ix[[b]], , drop = FALSE] * nu$weights[[b]]),
      transported_mean = colSums(fit$Z[ix[[b]], , drop = FALSE] * w), row.names = NULL)
  }))
  feasibility <- do.call(rbind, lapply(names(d$laws), function(nm) {
    z <- d$laws[[nm]]
    p <- if (is.null(z$score)) fit$p else z$score
    ok <- tryCatch({ .calibration(p, z$cases, z$controls); TRUE }, error = function(e) FALSE)
    data.frame(cell = nm, case_mass = sum(z$cases), control_mass = sum(z$controls),
      negative_case_mass = -sum(z$cases[z$cases < 0]),
      negative_control_mass = -sum(z$controls[z$controls < 0]), calibration_feasible = ok)
  }))
  h <- fit$design$harmonize
  status <- if (is.null(h)) 'Not supplied; measurement comparability is unverified' else
    if (any(h$definition0 != h$definition1 | h$instrument0 != h$instrument1))
      'Declared measurement changes can enter the outcome-mechanism contribution' else
      'Definitions and instruments declared identical by the analyst'
  tails <- if (inherits(object, 'perfshift_inference')) lapply(object$replicates, function(x)
    apply(x, 2, stats::quantile, c(.01, .5, .99), na.rm = TRUE)) else NULL
  list(overlap = overlap, balance = balance, feasibility = feasibility,
       harmonization_status = status, harmonize = h, replicate_quantiles = tails)
}

#' Produce a minimum reporting record
#' @param object A perfshift_decomposition or perfshift_inference object.
#' @return A list of estimates, diagnostics, design metadata and failures.
#' @export
perfshift_report <- function(object) {
  inference <- inherits(object, 'perfshift_inference')
  d <- if (inference) object$decomposition else object
  if (!inherits(d, 'perfshift_decomposition')) stop('Use perfshift_decompose first')
  vals <- c(.flatten(d$cells), .flatten(d$components))
  tab <- if (inference) object$table else data.frame(term = sub(':.*$', '', names(vals)),
    metric = sub('^[^:]*:', '', names(vals)), estimate = as.numeric(vals), row.names = NULL)
  structure(list(estimates = tab, diagnostics = perfshift_diagnose(object),
    design = list(relation = d$fit$design$relation, observations = d$fit$n,
      folds = d$fit$K, fixed_score = TRUE, inference = if (inference) object$method else 'not computed',
      df = if (inference) object$df else NA_real_),
    failures = if (inference) object$failures else NULL,
    interpretation = 'Descriptive population attribution conditional on measured covariates; not a causal effect.'),
    class = 'perfshift_report')
}

#' @export
print.perfshift_report <- function(x, ...) {
  print(x$estimates, row.names = FALSE, ...)
  cat('\n', x$diagnostics$harmonization_status, '\n', x$interpretation, '\n', sep = '')
  invisible(x)
}

#' @export
print.perfshift_decomposition <- function(x, ...) {
  print(x$components, ...); invisible(x)
}

#' @export
print.perfshift_inference <- function(x, ...) {
  print(x$table[x$table$term %in% c('delta', 'case_mix', 'outcome', 'prediction_rule', 'interaction'), ], row.names = FALSE, ...)
  cat(nrow(x$failures), 'failed replicates\n'); invisible(x)
}

#' Plot decomposition intervals
#' @param x A perfshift_inference object.
#' @param metric One fitted metric name.
#' @param ... Further arguments passed to plot.
#' @return The plotted rows, invisibly.
#' @export
plot.perfshift_inference <- function(x, metric = 'auc', ...) {
  z <- x$table[x$table$metric == metric & x$table$term %in% c('delta', 'case_mix', 'outcome', 'prediction_rule', 'interaction'), ]
  if (!nrow(z) || any(!is.finite(z$lower + z$upper))) stop('Finite intervals are required')
  graphics::plot(z$estimate, seq_len(nrow(z)), xlim = range(z$lower, z$upper, 0),
    yaxt = 'n', ylab = '', xlab = paste('Change in', metric), pch = 19, ...)
  graphics::axis(2, seq_len(nrow(z)), z$term, las = 1)
  graphics::segments(z$lower, seq_len(nrow(z)), z$upper, seq_len(nrow(z)))
  graphics::abline(v = 0, lty = 2, col = 'gray50')
  invisible(z)
}

#' Generate a reproducible synthetic survey pair
#' @param psus Number of PSUs per stratum (two strata).
#' @param size Number of observations per PSU and period.
#' @param linked Whether PSU latent covariates are shared between periods.
#' @param seed Integer seed.
#' @return A list of two synthetic data frames with psu, strata, weight, x, y and risk.
#' @export
perfshift_example <- function(psus = 16L, size = 12L, linked = FALSE, seed = 11L) {
  if (psus < 2 || size < 2) stop('psus and size must be at least two')
  .with_seed(seed, function() {
    strata <- rep(rep(1:2, each = psus), each = size)
    psu <- rep(seq_len(2 * psus), each = size)
    base <- stats::runif(2 * psus)
    lapply(0:1, function(t) {
      u <- if (linked || t == 0L) base else stats::runif(2 * psus)
      px <- .20 + .40 * u[psu] + .12 * t
      x <- stats::rbinom(length(psu), 1, px)
      m <- stats::plogis(-1.4 + 1.1 * x + .25 * t)
      data.frame(psu = psu, strata = strata, weight = ifelse(strata == 1, 1, 2),
                 x = x, y = stats::rbinom(length(psu), 1, m),
                 risk = stats::plogis(-1.4 + 1.1 * x))
    })
  })
}
