.flatten <- function(x) {
  v <- as.vector(t(x))
  names(v) <- as.vector(t(outer(rownames(x), colnames(x), paste, sep = ':')))
  v
}

.replicate_plan <- function(design, method, B) {
  lapply(design$designs, function(d) {
    if (inherits(d, 'svyrep.design')) return(d)
    if (method == 'bootstrap') survey::as.svrepdesign(d, type = 'subbootstrap', replicates = B, mse = FALSE)
    else survey::as.svrepdesign(d, type = 'auto', mse = TRUE)
  })
}

.linked_plan <- function(design, method, B) {
  info <- design$info[[1]]
  frame <- unique(data.frame(key = info$key, strata = info$strata))
  ns <- table(frame$strata)
  if (method == 'jackknife') {
    M <- matrix(1, nrow(frame), nrow(frame)); rs <- numeric(nrow(frame))
    for (j in seq_len(nrow(frame))) {
      group <- which(frame$strata == frame$strata[j]); n <- length(group)
      M[group, j] <- n / (n - 1); M[j, j] <- 0; rs[j] <- (n - 1) / n
    }
    scale <- 1; mse <- TRUE
  } else {
    M <- matrix(0, nrow(frame), B)
    for (b in seq_len(B)) for (s in names(ns)) {
      j <- which(frame$strata == s); n <- length(j)
      M[j, b] <- tabulate(sample.int(n, n - 1, replace = TRUE), nbins = n) * n / (n - 1)
    }
    rs <- rep(1, B); scale <- 1 / (B - 1); mse <- FALSE
  }
  list(weights = lapply(design$info, function(z) M[match(z$key, frame$key), , drop = FALSE] * z$weights),
       scale = scale, rscales = rs, mse = mse, df = nrow(frame) - length(ns))
}

#' Design-based inference with nuisance refitting
#' @param decomposition A perfshift_decomposition object.
#' @param method "auto" uses supplied weights or a PSU jackknife. Bootstrap
#'   uses a rescaled PSU bootstrap for ordinary designs. Supplied replicate
#'   designs always retain their own variance metadata.
#' @param B Number of bootstrap replicates, ignored for supplied weights or the jackknife.
#' @param level Confidence level.
#' @param seed Integer seed; RNG state is restored on exit.
#' @param joint_df Required positive design degrees of freedom for a supplied
#'   joint replicate plan. Matching column numbers alone do not justify pairing.
#' @return A perfshift_inference object containing a report, joint covariance,
#'   replicate estimates and all failure messages. Any failed replicate makes
#'   all confidence intervals unavailable; failures are never discarded.
#' @export
perfshift_infer <- function(decomposition, method = c('auto', 'jackknife', 'bootstrap'),
                        B = 499L, level = .95, seed = 2L, joint_df = NULL) {
  if (!inherits(decomposition, 'perfshift_decomposition')) stop('Use perfshift_decompose first')
  method <- match.arg(method)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop('Invalid confidence level')
  if (length(B) != 1L || !is.finite(B) || B < 2 || B != as.integer(B)) stop('B must be an integer at least two')
  fit <- decomposition$fit; design <- fit$design
  full <- c(.flatten(decomposition$cells), .flatten(decomposition$components))
  failures <- list(); plans <- list(); reps <- list()
  calc <- function(ws, group, index) tryCatch({
    nu <- .refit(fit, ws); cells <- .cells(fit, nu, decomposition$metrics)$cells
    c(.flatten(cells), .flatten(.contrast(fit) %*% cells))
  }, error = function(e) {
    failures[[length(failures) + 1L]] <<- data.frame(group = group, replicate = index,
                                                  message = conditionMessage(e))
    rep(NA_real_, length(full))
  })
  original <- lapply(design$info, `[[`, 'weights')
  .with_seed(seed, function() {
    if (design$relation == 'joint_replicates') {
      if (length(joint_df) != 1L || !is.finite(joint_df) || joint_df <= 0)
        stop('Supply positive joint_df from the joint sampling/replication design')
      W <- lapply(design$designs, function(d) as.matrix(stats::weights(d,type='analysis')))
      if (any(vapply(W,function(w) any(!is.finite(w) | w<0),logical(1)))) stop('Invalid joint replicate weights')
      rr <- t(vapply(seq_len(ncol(W[[1]])),function(j)
        calc(lapply(W,function(w) w[,j]),'supplied_joint',j),full))
      d <- design$designs[[1]]
      plans[[1L]] <<- list(scale=d$scale,rscales=d$rscales,mse=isTRUE(d$mse),df=joint_df)
      reps[[1L]] <<- rr
    } else if (design$relation == 'linked') {
      how <- if (method == 'bootstrap') 'bootstrap' else 'jackknife'
      plan <- .linked_plan(design, how, B)
      R <- ncol(plan$weights[[1]])
      rr <- t(vapply(seq_len(R), function(j) calc(lapply(plan$weights, function(w) w[, j]), 'joint', j), full))
      plans[[1L]] <<- plan[c('scale', 'rscales', 'mse', 'df')]
      reps[[1L]] <<- rr
    } else {
      rp <- .replicate_plan(design, method, B)
      # Independent surveys are perturbed separately, never paired by column.
      for (t in 1:2) {
        W <- as.matrix(stats::weights(rp[[t]], type = 'analysis'))
        if (any(!is.finite(W) | W < 0)) stop('Replicate weights must be finite and nonnegative')
        rr <- t(vapply(seq_len(ncol(W)), function(j) {
          ws <- original; ws[[t]] <- W[, j]; calc(ws, paste0('period', t - 1L), j)
        }, full))
        plans[[t]] <<- list(scale = rp[[t]]$scale, rscales = rp[[t]]$rscales,
                            mse = isTRUE(rp[[t]]$mse), df = survey::degf(rp[[t]]))
        reps[[t]] <<- rr
      }
    }
  })
  for (i in seq_along(reps)) colnames(reps[[i]]) <- names(full)
  failed <- if (length(failures)) do.call(rbind, failures) else
    data.frame(group = character(), replicate = integer(), message = character())
  df <- if (design$relation != 'independent') plans[[1]]$df else
    min(vapply(plans, `[[`, numeric(1), 'df'))
  cv <- matrix(NA_real_, length(full), length(full), dimnames = list(names(full), names(full)))
  if (!nrow(failed)) {
    cv <- Reduce(`+`, lapply(seq_along(reps), function(i) {
      z <- plans[[i]]
      survey::svrVar(reps[[i]], scale = z$scale, rscales = z$rscales,
                     mse = z$mse, coef = full, na.action = 'na.fail')
    }))
    dimnames(cv) <- list(names(full), names(full))
  } else warning(nrow(failed), ' variance replicates failed; intervals withheld. Inspect $failures.', call. = FALSE)
  if (!is.finite(df) || df <= 0) stop('Positive finite survey degrees of freedom required')
  se <- sqrt(pmax(0, diag(cv))); critical <- stats::qt(1 - (1 - level) / 2, df)
  se[is.finite(se) & se <= 1e-14] <- NA_real_
  tab <- data.frame(term = sub(':.*$', '', names(full)), metric = sub('^[^:]*:', '', names(full)),
                    estimate = as.numeric(full), se = as.numeric(se),
                    lower = as.numeric(full - critical * se), upper = as.numeric(full + critical * se),
                    df = df, level = level, row.names = NULL)
  structure(list(decomposition = decomposition, table = tab, covariance = cv,
                 replicates = reps, plans = plans, failures = failed, seed = seed,
                 method = method, df = df, level = level), class = 'perfshift_inference')
}

#' Equivalence tests on the metric scale
#' @param inference A perfshift_inference object.
#' @param margin Named positive vector giving the margin for each metric.
#' @param alpha One-sided test size.
#' @return Data frame with two one-sided tests and a 1-2*alpha interval.
#' @export
perfshift_equivalence <- function(inference, margin, alpha = .05) {
  if (!inherits(inference, 'perfshift_inference')) stop('Use perfshift_infer first')
  if (is.null(names(margin)) || anyDuplicated(names(margin)) || any(!is.finite(margin) | margin <= 0))
    stop('Supply distinct named positive metric margins')
  if (!is.finite(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= .5) stop('Invalid alpha')
  z <- inference$table
  if (!all(names(margin) %in% z$metric)) stop('Margin name does not match a fitted metric')
  z <- z[z$metric %in% names(margin) & z$term %in% c('delta', 'case_mix', 'outcome', 'prediction_rule'), ]
  z$margin <- unname(margin[z$metric]); q <- stats::qt(1 - alpha, z$df)
  z$equivalence_lower <- z$estimate - q * z$se; z$equivalence_upper <- z$estimate + q * z$se
  z$p_lower <- stats::pt((z$estimate + z$margin) / z$se, z$df, lower.tail = FALSE)
  z$p_upper <- stats::pt((z$estimate - z$margin) / z$se, z$df)
  z$p_value <- pmax(z$p_lower, z$p_upper)
  z$equivalent <- z$p_value < alpha
  z
}
