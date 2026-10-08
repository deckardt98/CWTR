#' Learn a cluster-wide treatment rule
#'
#' Learns one common treatment from each cluster's baseline profile. Each
#' row of `data` must represent one cluster, and the outcome must be its
#' mean member outcome. Start with [cwtr_aggregate()] when data contain
#' individual member records. The default ODRL method uses a marginal
#' outcome regression and a treatment propensity regression, cross-fitted
#' across clusters, followed by a shallow treatment tree.
#'
#' @param formula A two-sided formula, such as `outcome ~ x1 + x2`, specifying
#'   the cluster mean outcome and baseline variables available when assigning
#'   treatment. Transformations and interactions are supported. Use explicit
#'   covariates when data also contain outcome-derived or simulation-truth columns.
#' @param data A complete data frame with one row per independent cluster.
#' @param treatment Name of the binary common-treatment column.
#' @param method `"ODRL"`, `"AIPW"`, or `"IPW"`, ignoring case.
#' @param learner `"tree"`, `"kernel"`, `"linear"`, or `"neural"`.
#'   Trees and one-variable thresholds use native enumeration. Multivariable
#'   affine rules require the optional package **highs**. The kernel learner
#'   solves a bounded Gaussian RKHS problem; the neural learner has a bounded
#'   output during fitting. See [cwtr_control()] for controls and limits.
#' @param cluster Optional cluster identifier column. Identifiers must be
#'   unique. A column named `id` is used automatically when present.
#' @param target `"cluster"` gives equal weight to clusters; `"individual"`
#'   weights each cluster by its size. The default is `"cluster"`.
#' @param size Cluster-size column name or numeric vector, required for the
#'   individual target. Cluster size must be determined before treatment.
#' @param weights Optional custom nonnegative baseline weights, supplied as
#'   a column name, scalar, or vector. Use with `target = "cluster"`.
#' @param propensity Known positive-treatment probability, as a scalar,
#'   column name, or vector. Set to the allocation probability for a trial.
#'   `NULL` estimates propensity by logistic regression. Known probabilities
#'   are preserved without clipping.
#' @param nuisance Optional external predictions from [cwtr_nuisance()].
#'   Missing components are estimated as needed. All predictions use the
#'   original outcome scale.
#' @param nuisance_formula Optional one-sided baseline formula for nuisance
#'   models. Its default is the policy formula's covariates. It can include
#'   additional confounders while the decision rule remains simple.
#' @param folds Number of nuisance folds, default 5. The effective count is
#'   reduced for small samples when required to keep both treatment arms in
#'   training complements; it is reported in the fitted object.
#' @param fold_id Optional fold identifier for every cluster. The same folds
#'   can be reused when comparing methods and welfare weights.
#' @param positive Positive treatment level for factor or character treatment.
#'   Defaults to the second factor level or second sorted character value.
#'   Numeric treatment uses 1 as positive and either 0 or -1 as negative.
#' @param maximize Whether larger outcomes are preferred. Set to `FALSE` for
#'   costs or adverse outcomes. Value evaluation remains on the original scale.
#' @param propensity_bounds Limits for estimated probabilities, default
#'   `c(0.01, 0.99)`. Set to `NULL` for no clipping. External and known
#'   probabilities are never clipped. Clipping counts are recorded.
#' @param control Computational settings from [cwtr_control()].
#'
#' @details
#' IPW constructs a score from inverse-probability-weighted observed rewards.
#' AIPW augments this score with arm-specific outcome predictions. ODRL
#' multiplies the treatment residual by the marginal outcome residual and
#' avoids inverse weights. All methods aggregate outcomes before applying
#' their classification loss. ODRL additionally emphasizes profiles with
#' greater treatment overlap, so its best restricted rule can differ from
#' AIPW's when assignment probabilities vary.
#'
#' Default nuisance models are linear outcome regressions and logistic
#' propensity regression. Cross-fitting removes each prediction's cluster
#' from nuisance training. It does not ensure correct model specification.
#' For observational data, include sufficient baseline information for
#' treatment exchangeability and use external flexible predictions when
#' needed. Policy predictions are decisions, not treatment-effect estimates.
#'
#' The fitted criterion is a training objective. Evaluate policy value on
#' independent clusters with [cwtr_value()]. Choose policy controls before
#' final evaluation or use an additional development split for tuning.
#'
#' @return A `cwtr_fit` object with `policy`, aligned `nuisance` predictions,
#'   `score` (raw and scaled scores, labels, and magnitudes), `training`,
#'   `treatment_map`, `target`, `control`, and prediction blueprints.
#'   Use [predict.cwtr_fit()], [summary.cwtr_fit()], and [fitted.cwtr_fit()].
#' @export
#' @examples
#' dat <- cwtr_simulate(80, seed = 4)$clusters
#' fit <- cwtr(outcome ~ x1 + x2, data = dat, propensity = 0.5)
#' predict(fit, dat[1:5, ])
#' summary(fit)
#' aipw <- cwtr(outcome ~ x1 + x2, dat, method = "AIPW", propensity = 0.5)
cwtr <- function(formula, data, treatment = "treatment", method = "ODRL",
                  learner = c("tree", "kernel", "linear", "neural"),
                  cluster = NULL, target = "cluster", size = NULL, weights = NULL,
                  propensity = NULL, nuisance = NULL, nuisance_formula = NULL,
                  folds = 5, fold_id = NULL, positive = NULL, maximize = TRUE,
                  propensity_bounds = c(0.01, 0.99), control = cwtr_control()) {
  call <- match.call()
  started <- proc.time()[["elapsed"]]
  if (!is.data.frame(data) || nrow(data) < 2L || anyDuplicated(names(data)))
    .cwtr_stop("`data` must have at least two cluster rows and unique column names.")
  method <- match.arg(toupper(method), c("ODRL", "AIPW", "IPW"))
  learner <- match.arg(learner)
  control <- .cwtr_validate_control(control)
  if (!is.logical(maximize) || length(maximize) != 1L || is.na(maximize))
    .cwtr_stop("`maximize` must be TRUE or FALSE.")
  if (is.null(cluster) && "id" %in% names(data)) cluster <- "id"
  ids <- if (is.null(cluster)) NULL else .cwtr_column(data, cluster, "cluster")
  if (!is.null(ids) && (anyNA(ids) || anyDuplicated(ids)))
    .cwtr_stop("Use one row per cluster with unique identifiers. Aggregate member records with `cwtr_aggregate()` first.")
  a <- .cwtr_column(data, treatment, "treatment")
  coding <- .cwtr_treatment(a, positive)
  # Dot expansion excludes treatment, identifiers, and bookkeeping weights.
  excluded <- unique(c(treatment, cluster))
  bookkeeping <- c(if (is.character(weights)) weights, if (is.character(propensity)) propensity)
  design <- .cwtr_design(formula, data, excluded, exclude_dot = bookkeeping)
  y <- .cwtr_numeric(design$y, nrow(data), "outcome")
  weight <- .cwtr_weights(data, target, size, weights)
  nuisance_design <- if (is.null(nuisance_formula)) design else
    .cwtr_design(nuisance_formula, data,
      forbidden = unique(c(excluded, all.vars(formula[[2L]]))), response = FALSE,
      exclude_dot = bookkeeping)
  p <- if (is.null(propensity)) NULL else .cwtr_input(propensity, data, "propensity", TRUE)
  nuis <- .cwtr_resolve_nuisance(nuisance_design$x, coding$action, y, method,
    propensity = p, nuisance = nuisance, folds = folds, fold_id = fold_id,
    seed = control$seed, propensity_bounds = propensity_bounds)
  z <- cwtr_score(a, y, method, nuis$pi, m = nuis$m, mu1 = nuis$mu1,
    mu0 = nuis$mu0, weights = weight$w, positive = positive)
  if (!maximize) z <- -z
  policy <- .cwtr_fit_policy(design$x, z, learner, control)
  scale <- mean(abs(z))
  structure(list(call = call, formula = formula, method = method, learner = learner,
    policy = policy, nuisance = nuis,
    score = list(raw = z, scaled = if (scale > 0) z / scale else z,
      label = ifelse(z >= 0, 1, -1), weight = abs(z), scale = scale),
    training = list(action = policy$training_action,
      empirical_criterion = mean(z * policy$training_action), weights = weight$w),
    blueprint = design$blueprint, nuisance_blueprint = nuisance_design$blueprint,
    treatment_map = coding$map, treatment = treatment,
    cluster = cluster, cluster_ids = ids, target = weight$target,
    size = if (is.character(size)) size else NULL,
    weight_column = if (is.character(weights)) weights else NULL,
    maximize = maximize, control = control, n = nrow(data), p = ncol(design$x),
    training_data = data, runtime = proc.time()[["elapsed"]] - started), class = "cwtr_fit")
}

#' Predict a common treatment for each new cluster
#'
#' @param object A fitted [cwtr()] object.
#' @param newdata Data frame with one row per cluster and the baseline
#'   variables used to fit the rule. Outcomes and treatments are unnecessary.
#'   If omitted, training predictions are returned.
#' @param type `"treatment"` returns the original treatment coding;
#'   `"action"` returns -1/+1; `"score"` returns the fitted decision score.
#'   A decision score is not a probability or treatment-effect estimate.
#' @param ... Reserved for compatibility with R generics.
#' @return One treatment recommendation or score per cluster row.
#' @export
predict.cwtr_fit <- function(object, newdata = NULL,
                             type = c("treatment", "action", "score"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    value <- if (type == "score") object$policy$training_score else object$training$action
  } else {
    if (!is.data.frame(newdata)) .cwtr_stop("`newdata` must be a data frame of cluster baseline profiles.")
    x <- .cwtr_new_design(newdata, object$blueprint)
    value <- .cwtr_predict_policy(object$policy, x, if (type == "score") "score" else "action")
  }
  if (type == "treatment") .cwtr_decode(value, object$treatment_map) else value
}

#' @rdname predict.cwtr_fit
#' @export
fitted.cwtr_fit <- function(object, ...) predict(object)

#' Summarize a fitted cluster-wide treatment rule
#'
#' Reports the learning method, target, treatment coding, fold count,
#' propensity range and clipping, training decisions, and optimizer diagnostics.
#' Training criteria describe model fitting and do not estimate independent
#' policy performance.
#' @param object A fitted [cwtr()] object.
#' @param x A fitted object or its summary.
#' @param ... Reserved for compatibility with R generics.
#' @return `summary()` returns a `summary.cwtr_fit` list. Print methods return
#'   their input invisibly.
#' @export
summary.cwtr_fit <- function(object, ...) {
  structure(list(method = object$method, learner = object$learner,
    n = object$n, p = object$p, target = object$target, maximize = object$maximize,
    treatment_map = object$treatment_map, nuisance = object$nuisance$diagnostics,
    recommendations = table(predict(object)), diagnostics = object$policy$diagnostics,
    tree_text = object$policy$tree_text), class = "summary.cwtr_fit")
}

#' @rdname summary.cwtr_fit
#' @export
print.cwtr_fit <- function(x, ...) {
  cat("CWTR ", x$method, " with ", x$learner, " policy\n", sep = "")
  cat(x$n, "clusters |", x$target, "target |", if (x$maximize) "larger" else "smaller", "outcomes preferred\n")
  cat("Positive treatment ", as.character(x$treatment_map$positive),
      " | negative treatment ", as.character(x$treatment_map$negative), "\n", sep = "")
  cat("Use predict() for recommendations and summary() for diagnostics.\n")
  invisible(x)
}

#' @rdname summary.cwtr_fit
#' @export
print.summary.cwtr_fit <- function(x, ...) {
  cat("CWTR ", x$method, " with ", x$learner, " policy\n", sep = "")
  cat(x$n, "clusters |", x$p, "encoded features |", x$target, "target\n")
  cat("Positive treatment ", as.character(x$treatment_map$positive),
    " | negative treatment ", as.character(x$treatment_map$negative), "\n", sep = "")
  cat("Propensity ", x$nuisance$propensity_source, " | range ",
    paste(format(x$nuisance$propensity_range, digits = 3), collapse = " to "),
    " | clipped ", x$nuisance$clipped, "\n", sep = "")
  cat("Nuisance folds ", x$nuisance$folds, " | rank-deficient fits ",
    x$nuisance$rank_deficient_fits, " | nonconverged fits ", x$nuisance$nonconverged_fits, "\n", sep = "")
  cat("Training recommendations\n"); print(x$recommendations)
  if (!is.null(x$tree_text)) {
    rule <- x$tree_text
    plus <- grepl("Assign +1", x$tree_text, fixed = TRUE)
    minus <- grepl("Assign -1", x$tree_text, fixed = TRUE)
    rule[plus] <- sub("Assign +1", paste("Assign", as.character(x$treatment_map$positive)), x$tree_text[plus], fixed = TRUE)
    rule[minus] <- sub("Assign -1", paste("Assign", as.character(x$treatment_map$negative)), x$tree_text[minus], fixed = TRUE)
    cat("Treatment rule\n"); cat(rule, sep = "\n"); cat("\n")
  }
  d <- x$diagnostics
  cat("Optimizer ", d$optimization, "\n", sep = "")
  cat("Converged ", d$converged, " | certified optimum ", d$certified_global_optimum,
    " | objective gap ", format(d$optimization_gap, digits = 3), "\n", sep = "")
  cat("Training classification loss ", format(d$weighted_classification_loss, digits = 4),
    " | elapsed ", format(d$seconds, digits = 3), " seconds\n", sep = "")
  cat("Full numerical details are retained in $diagnostics.\n")
  invisible(x)
}
