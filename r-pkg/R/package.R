#' perfshift: prediction performance attribution for surveys
#'
#' Binary prediction performance is evaluated on four hybrid laws formed from
#' the covariate distribution of one period and outcome risk of another.
#' Normalized survey weights and augmented signed case and control measures give
#' a two-factor Shapley attribution. The attribution is descriptive.
#'
#' @details This release uses finite-dimensional logistic nuisance
#'   models. Full nuisance refitting is required for replicate inference.
#'   Independent replicates are evaluated separately by period; linked designs
#'   require identical observed PSU frames and with-replacement first-stage
#'   sampling. General rotating panels, negative replicate weights, prediction
#'   model development uncertainty and continuous or survival outcomes are
#'   outside the supported scope.
#' @importFrom utils head
#' @keywords internal
"_PACKAGE"
