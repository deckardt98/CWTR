#' Evaluate a learned rule on independent clusters
#'
#' Estimates the mean outcome a population would have if it followed the
#' fitted rule. Use clusters set aside before fitting or choosing the rule.
#' By default, AIPW combines predicted outcomes with a correction from observed
#' outcomes. The returned estimate and interval use the original outcome units.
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
#' @return A `cwtr_value` list. `estimate` is the estimated mean outcome under
#'   the rule, `std_error` measures its uncertainty, and `conf_low` and
#'   `conf_high` give the interval endpoints. The list also retains the
#'   cluster contributions (`response`), influence values, recommended actions,
#'   weights, nuisance predictions, and cluster count. Outcomes remain on
#'   their original scale when `fit$maximize` is `FALSE`.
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
  if (!inherits(fit, "cwtr_fit")) {
    .cwtr_stop("`fit` must be a fitted `cwtr()` rule.")
  }
  if (!is.data.frame(newdata) || nrow(newdata) < 2L || anyDuplicated(names(newdata))) {
    .cwtr_stop("Evaluation needs at least two independent cluster rows and unique column names.")
  }
  method <- match.arg(toupper(method), c("AIPW", "IPW"))
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    .cwtr_stop("`conf_level` must lie strictly between 0 and 1.")
  }

  # 1. Check that these evaluation clusters were not used to learn the rule.
  if (!is.null(fit$cluster) && fit$cluster %in% names(newdata)) {
    evaluation_ids <- newdata[[fit$cluster]]
    if (anyNA(evaluation_ids) || anyDuplicated(evaluation_ids)) {
      .cwtr_stop("Evaluation needs unique nonmissing cluster identifiers.")
    }
    if (any(evaluation_ids %in% fit$cluster_ids)) {
      .cwtr_stop(
        "Evaluation clusters overlap the training clusters. ",
        "Reserve independent clusters with `cwtr_split()`."
      )
    }
  } else if (identical(newdata, fit$training_data)) {
    .cwtr_stop("Evaluate on independent clusters, not the training data.")
  }

  # 2. Read observed outcomes, keeping the treatment coding from the fitted rule.
  n_clusters <- nrow(newdata)
  observed_treatment <- .cwtr_column(newdata, treatment, "treatment")
  treatment_info <- .cwtr_treatment(observed_treatment, map = fit$treatment_map)
  observed_action <- treatment_info$action
  observed_outcome <- .cwtr_numeric(
    .cwtr_column(newdata, outcome, "outcome"), n_clusters, "outcome"
  )
  if (is.null(size)) {
    size <- fit$size
  }
  population <- .cwtr_weights(newdata, target, size, weights)
  known_propensity <- NULL
  if (!is.null(propensity)) {
    known_propensity <- .cwtr_input(propensity, newdata, "propensity", scalar = TRUE)
  }

  # 3. Fit nuisance models within the evaluation sample, leaving whole folds out.
  # The learned policy stays fixed throughout evaluation.
  features <- .cwtr_new_design(newdata, fit$nuisance_blueprint)
  nuisance_fit <- .cwtr_resolve_nuisance(
    x = features,
    a = observed_action,
    y = observed_outcome,
    method = method,
    propensity = known_propensity,
    nuisance = nuisance,
    folds = folds,
    fold_id = fold_id,
    seed = fit$control$seed,
    propensity_bounds = propensity_bounds
  )
  recommended_action <- predict(fit, newdata, type = "action")
  follows_rule <- observed_action == recommended_action
  observed_probability <- ifelse(
    observed_action == 1, nuisance_fit$pi, 1 - nuisance_fit$pi
  )

  # 4. Compute each cluster's contribution to the value of this fixed rule.
  # IPW uses matching observed treatments. AIPW adds a predicted mean for
  # every cluster and corrects it where treatment agrees with the rule.
  if (method == "IPW") {
    response <- follows_rule * observed_outcome / observed_probability
  } else {
    recommended_mean <- ifelse(
      recommended_action == 1, nuisance_fit$mu1, nuisance_fit$mu0
    )
    outcome_residual <- observed_outcome - recommended_mean
    correction <- follows_rule * outcome_residual / observed_probability
    response <- recommended_mean + correction
  }
  if (any(!is.finite(response))) {
    .cwtr_stop("Evaluation scores overflowed. Check outcome and propensity scales.")
  }

  # 5. Average across the chosen population and measure uncertainty by cluster.
  # A common weight rescaling cancels from the estimate and avoids overflow.
  relative_weight <- population$w / max(population$w)
  normalized_weight <- relative_weight / mean(relative_weight)
  estimate <- sum(relative_weight * response) / sum(relative_weight)
  influence <- normalized_weight * (response - estimate)
  std_error <- stats::sd(influence) / sqrt(n_clusters)
  inference <- "cluster influence approximation"

  # Estimating the propensity also affects an IPW estimator's uncertainty.
  # The simple influence calculation above applies to IPW with known allocation.
  if (method == "IPW" && nuisance_fit$diagnostics$propensity_source != "known") {
    std_error <- NA_real_
    inference <- paste(
      "IPW uncertainty requires known assignment probabilities;",
      "use AIPW with estimated propensities"
    )
  }
  normal_quantile <- stats::qnorm((1 + conf_level) / 2)
  effective_n <- sum(relative_weight)^2 / sum(relative_weight^2)

  value <- list(
    estimate = estimate,
    std_error = std_error,
    conf_low = estimate - normal_quantile * std_error,
    conf_high = estimate + normal_quantile * std_error,
    conf_level = conf_level,
    method = method,
    target = population$target,
    n = n_clusters,
    matched = sum(follows_rule),
    inference = inference,
    effective_n = effective_n,
    influence = influence,
    response = response,
    action = recommended_action,
    weights = population$w,
    nuisance = nuisance_fit,
    maximize = fit$maximize
  )
  structure(value, class = "cwtr_value")
}

#' Print a policy value estimate
#' @param x An object from [cwtr_value()].
#' @param ... Reserved for compatibility with R generics.
#' @return The input invisibly.
#' @export
print.cwtr_value <- function(x, ...) {
  cat(x$method, "policy value |", x$target, "target |", x$n, "independent clusters\n")
  cat(
    "Estimate ", format(x$estimate, digits = 4),
    " | standard error ", format(x$std_error, digits = 3), "\n",
    sep = ""
  )
  if (is.finite(x$std_error)) {
    cat(
      format(100 * x$conf_level), "% interval [",
      format(x$conf_low, digits = 4), ", ", format(x$conf_high, digits = 4), "]\n",
      sep = ""
    )
  } else {
    cat(x$inference, "\n")
  }
  invisible(x)
}
