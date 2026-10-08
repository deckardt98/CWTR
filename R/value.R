#' Evaluate a learned rule on independent clusters
#'
#' Estimates the mean outcome under a fixed learned rule using new clusters.
#' AIPW combines the predicted outcome under the recommended treatment with
#' an inverse-probability-weighted residual correction. IPW uses observed
#' outcomes only. Both normalize by the sum of baseline target weights.
#'
#' @param fit A fitted [cwtr()] rule, trained independently of `newdata`.
#' @param newdata Evaluation data with one row per cluster, observed treatment
#'   and mean outcome, and the baseline variables used by the rule and nuisances.
#' @param treatment,outcome Names of the treatment and cluster-mean outcome columns.
#' @param propensity Known probability of the fitted rule's positive treatment,
#'   as a scalar, column name, or vector. `NULL` estimates propensity within
#'   the evaluation sample using cluster cross-fitting.
#' @param nuisance External evaluation-sample predictions from [cwtr_nuisance()].
#' @param method `"AIPW"` (default) or `"IPW"`. ODRL's fitting criterion is
#'   not a policy-value estimator; either evaluator can assess an ODRL rule.
#' @param target `"cluster"` or `"individual"`. Evaluation weights can differ
#'   from fitting weights because they answer a separate welfare question.
#' @param size Cluster-size column or vector for the individual target. Defaults
#'   to the size column recorded in `fit`, when available.
#' @param weights Custom nonnegative baseline weights, as a column, scalar, or vector.
#' @param conf_level Confidence level for an approximate normal interval.
#' @param folds,fold_id Evaluation-sample nuisance folds, as in [cwtr()].
#' @param propensity_bounds Bounds for internally estimated probabilities,
#'   as in [cwtr()].
#'
#' @details
#' The standard error uses independent clusters as observations and accounts
#' for the estimated weight normalizer. The influence values are
#' `w / mean(w) * (response - estimate)`, where `response` is the IPW or
#' augmented outcome under the recommended treatment. AIPW normal intervals
#' require sufficient overlap, finite variance, and nuisance estimation
#' conditions for an asymptotically linear estimator. IPW standard errors
#' and intervals are returned only when known assignment probabilities are
#' supplied through `propensity`. Estimated propensities require additional
#' variance and bias treatment; use AIPW for evaluation in that setting.
#'
#' Cluster identifiers shared with the training data are rejected when
#' available. Identifiers should be unique across the study's clusters.
#' The analyst must ensure independence when identifiers are omitted. Reserve
#' these clusters before tuning or selecting a rule; repeated selection on
#' their outcomes changes the interpretation of the interval.
#'
#' @return A `cwtr_value` list with `estimate`, `std_error`, `conf_low`,
#'   `conf_high`, `influence`, augmented `response`, `action`, `weights`,
#'   nuisance predictions, effective weight sample size, and cluster count.
#'   Outcomes remain on their original scale when `fit$maximize` is `FALSE`.
#' @export
#' @examples
#' dat <- cwtr_simulate(120, seed = 8)$clusters
#' parts <- cwtr_split(dat, cluster = "id", seed = 9)
#' fit <- cwtr(outcome ~ x1 + x2, parts$train, propensity = 0.5)
#' cwtr_value(fit, parts$test, propensity = 0.5)
cwtr_value <- function(fit, newdata, treatment = "treatment", outcome = "outcome",
                        propensity = NULL, nuisance = NULL, method = "AIPW",
                        target = "cluster", size = NULL, weights = NULL,
                        conf_level = 0.95, folds = 5, fold_id = NULL,
                        propensity_bounds = c(0.01, 0.99)) {
  if (!inherits(fit, "cwtr_fit")) .cwtr_stop("`fit` must be a fitted `cwtr()` rule.")
  if (!is.data.frame(newdata) || nrow(newdata) < 2L || anyDuplicated(names(newdata)))
    .cwtr_stop("Evaluation needs at least two independent cluster rows and unique column names.")
  method <- match.arg(toupper(method), c("AIPW", "IPW"))
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) .cwtr_stop("`conf_level` must lie strictly between 0 and 1.")
  if (!is.null(fit$cluster) && fit$cluster %in% names(newdata)) {
    ids <- newdata[[fit$cluster]]
    if (anyNA(ids) || anyDuplicated(ids)) .cwtr_stop("Evaluation needs unique nonmissing cluster identifiers.")
    if (any(ids %in% fit$cluster_ids))
      .cwtr_stop("Evaluation clusters overlap the training clusters. Reserve independent clusters with `cwtr_split()`.")
  } else if (identical(newdata, fit$training_data)) {
    .cwtr_stop("Evaluate on independent clusters, not the training data.")
  }
  n <- nrow(newdata)
  a <- .cwtr_treatment(.cwtr_column(newdata, treatment, "treatment"), map = fit$treatment_map)$action
  y <- .cwtr_numeric(.cwtr_column(newdata, outcome, "outcome"), n, "outcome")
  if (is.null(size)) size <- fit$size
  w <- .cwtr_weights(newdata, target, size, weights)
  p <- if (is.null(propensity)) NULL else .cwtr_input(propensity, newdata, "propensity", TRUE)
  x <- .cwtr_new_design(newdata, fit$nuisance_blueprint)
  nuis <- .cwtr_resolve_nuisance(x, a, y, method, p, nuisance, folds, fold_id,
    seed = fit$control$seed, propensity_bounds = propensity_bounds)
  action <- predict(fit, newdata, type = "action")
  match <- a == action
  pa <- ifelse(a == 1, nuis$pi, 1 - nuis$pi)
  response <- if (method == "IPW") match * y / pa else {
    mu <- ifelse(action == 1, nuis$mu1, nuis$mu0)
    mu + match * (y - mu) / pa
  }
  if (any(!is.finite(response))) .cwtr_stop("Evaluation scores overflowed. Check outcome and propensity scales.")
  relative_weight <- w$w / max(w$w)
  normalized_weight <- relative_weight / mean(relative_weight)
  estimate <- sum(relative_weight * response) / sum(relative_weight)
  influence <- normalized_weight * (response - estimate)
  std_error <- stats::sd(influence) / sqrt(n)
  inference <- "cluster influence approximation"
  if (method == "IPW" && nuis$diagnostics$propensity_source != "known") {
    std_error <- NA_real_
    inference <- "IPW uncertainty requires known assignment probabilities; use AIPW with estimated propensities"
  }
  quantile <- stats::qnorm((1 + conf_level) / 2)
  structure(list(estimate = estimate, std_error = std_error,
    conf_low = estimate - quantile * std_error,
    conf_high = estimate + quantile * std_error, conf_level = conf_level,
    method = method, target = w$target, n = n, matched = sum(match), inference = inference,
    effective_n = sum(relative_weight)^2 / sum(relative_weight^2),
    influence = influence, response = response, action = action, weights = w$w,
    nuisance = nuis, maximize = fit$maximize), class = "cwtr_value")
}

#' Print a policy value estimate
#' @param x An object from [cwtr_value()].
#' @param ... Reserved for compatibility with R generics.
#' @return The input invisibly.
#' @export
print.cwtr_value <- function(x, ...) {
  cat(x$method, "policy value |", x$target, "target |", x$n, "independent clusters\n")
  cat("Estimate ", format(x$estimate, digits = 4), " | standard error ",
    format(x$std_error, digits = 3), "\n", sep = "")
  if (is.finite(x$std_error)) cat(format(100 * x$conf_level), "% interval [", format(x$conf_low, digits = 4),
    ", ", format(x$conf_high, digits = 4), "]\n", sep = "") else cat(x$inference, "\n")
  invisible(x)
}
