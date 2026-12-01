#' Extract fitted decomposition coefficients
#' @param object A decomposition or inference object.
#' @param ... Reserved for compatibility.
#' @return A coefficient matrix, covariance matrix, confidence-interval matrix,
#'   or printed report, according to the generic.
#' @name perfshift_accessors
NULL

#' @rdname perfshift_accessors
#' @export
coef.perfshift_decomposition <- function(object, ...) object$components

#' @rdname perfshift_accessors
#' @export
coef.perfshift_inference <- function(object, ...) {
  stats::setNames(object$table$estimate, paste(object$table$term, object$table$metric, sep=':'))
}

#' @rdname perfshift_accessors
#' @export
vcov.perfshift_inference <- function(object, ...) object$covariance

#' @rdname perfshift_accessors
#' @param parm Optional names or indices of estimands.
#' @param level Confidence level.
#' @export
confint.perfshift_inference <- function(object, parm, level=.95, ...) {
  if (length(level)!=1L || !is.finite(level) || level<=0 || level>=1) stop('Invalid confidence level')
  x <- stats::coef(object); se <- object$table$se
  q <- stats::qt(1-(1-level)/2,object$df)
  z <- cbind(lower=x-q*se,upper=x+q*se)
  if (!missing(parm)) z <- z[parm,,drop=FALSE]
  z
}

#' @rdname perfshift_accessors
#' @export
summary.perfshift_decomposition <- function(object, ...) perfshift_report(object)

#' @rdname perfshift_accessors
#' @export
summary.perfshift_inference <- function(object, ...) perfshift_report(object)
