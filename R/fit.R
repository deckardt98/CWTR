#' Learn a cluster-wide treatment rule
#'
#' Learns one common treatment from each cluster's baseline profile. Each
#' row of `data` must represent one cluster, and the outcome must be its
#' mean member outcome. Use [cwtr_aggregate()] to prepare member records.
#' By default, the function fits ODRL and a small decision tree. It first
#' predicts treatment and outcome from baseline variables, leaving each
#' cluster out of the models used for its predictions. It then uses the
#' residuals to learn which treatment to recommend.
#'
#' @param formula A two-sided formula, such as `outcome ~ x1 + x2`, specifying
#'   the cluster mean outcome and baseline variables available when assigning
#'   treatment. Transformations and interactions are supported. Use explicit
#'   covariates when data also contain outcome-derived or simulation-truth columns.
#' @param data A complete data frame with one row per independent cluster.
#' @param treatment Name of the binary common-treatment column.
#' @param method How to construct the learning score. Choose `"ODRL"`
#'   (default), `"AIPW"`, or `"IPW"`, ignoring case.
#' @param learner The form of the treatment rule. Choose `"tree"` (default),
#'   `"kernel"`, `"linear"`, or `"neural"`.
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
#' propensity regression. Cross-fitting fits these models on other clusters
#' before predicting the held-out clusters. Their accuracy depends on the
#' chosen variables and model forms. For observational data, include baseline
#' confounders and supply external flexible predictions when needed.
#' Predictions from the fitted rule are treatment recommendations.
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
  method <- match.arg(toupper(method), c("ODRL", "AIPW", "IPW"))
  learner <- match.arg(learner)
  control <- .cwtr_validate_control(control)

  # 1. Read one outcome and one common treatment for every cluster.
  if (!is.data.frame(data) || nrow(data) < 2L || anyDuplicated(names(data))) {
    .cwtr_stop("`data` must have at least two cluster rows and unique column names.")
  }
  if (!is.logical(maximize) || length(maximize) != 1L || is.na(maximize)) {
    .cwtr_stop("`maximize` must be TRUE or FALSE.")
  }
  if (is.null(cluster) && "id" %in% names(data)) {
    cluster <- "id"
  }

  cluster_ids <- NULL
  if (!is.null(cluster)) {
    cluster_ids <- .cwtr_column(data, cluster, "cluster")
    if (anyNA(cluster_ids) || anyDuplicated(cluster_ids)) {
      .cwtr_stop(
        "Use one row per cluster with unique identifiers. ",
        "Aggregate member records with `cwtr_aggregate()` first."
      )
    }
  }
  observed_treatment <- .cwtr_column(data, treatment, "treatment")
  treatment_info <- .cwtr_treatment(observed_treatment, positive)

  # 2. Turn the baseline formula into policy features and population weights.
  # Treatment and IDs cannot predict a future decision. Weight/probability
  # columns enter a dot formula only when the user names them explicitly.
  excluded_columns <- unique(c(treatment, cluster))
  bookkeeping_columns <- c(
    if (is.character(weights)) weights,
    if (is.character(propensity)) propensity
  )
  policy_data <- .cwtr_design(
    formula, data,
    forbidden = excluded_columns,
    exclude_dot = bookkeeping_columns
  )
  outcome <- .cwtr_numeric(policy_data$y, nrow(data), "outcome")
  population <- .cwtr_weights(data, target, size, weights)

  # 3. Obtain predictions from models that leave each cluster's fold out.
  # A separate nuisance formula can adjust for more variables than the rule uses.
  nuisance_data <- policy_data
  if (!is.null(nuisance_formula)) {
    outcome_columns <- all.vars(formula[[2L]])
    nuisance_data <- .cwtr_design(
      nuisance_formula, data,
      forbidden = unique(c(excluded_columns, outcome_columns)),
      response = FALSE,
      exclude_dot = bookkeeping_columns
    )
  }
  known_propensity <- NULL
  if (!is.null(propensity)) {
    known_propensity <- .cwtr_input(propensity, data, "propensity", scalar = TRUE)
  }
  nuisance_fit <- .cwtr_resolve_nuisance(
    x = nuisance_data$x,
    a = treatment_info$action,
    y = outcome,
    method = method,
    propensity = known_propensity,
    nuisance = nuisance,
    folds = folds,
    fold_id = fold_id,
    seed = control$seed,
    propensity_bounds = propensity_bounds
  )

  # 4. Construct one signed learning score per cluster, then fit the rule.
  # Reversing the score makes the rule favor smaller outcomes. Outcome
  # predictions retain their original units for later value evaluation.
  cluster_score <- cwtr_score(
    a = observed_treatment,
    y = outcome,
    method = method,
    propensity = nuisance_fit$pi,
    m = nuisance_fit$m,
    mu1 = nuisance_fit$mu1,
    mu0 = nuisance_fit$mu0,
    weights = population$w,
    positive = positive
  )
  if (!maximize) {
    cluster_score <- -cluster_score
  }
  policy <- .cwtr_fit_policy(policy_data$x, cluster_score, learner, control)

  # 5. Keep the scores, nuisance predictions, and feature encoding inspectable.
  score_scale <- mean(abs(cluster_score))
  scaled_score <- cluster_score
  if (score_scale > 0) {
    scaled_score <- cluster_score / score_scale
  }
  score_details <- list(
    raw = cluster_score,
    scaled = scaled_score,
    label = ifelse(cluster_score >= 0, 1, -1),
    weight = abs(cluster_score),
    scale = score_scale
  )
  training_details <- list(
    action = policy$training_action,
    empirical_criterion = mean(cluster_score * policy$training_action),
    weights = population$w
  )

  fit <- list(
    call = call,
    formula = formula,
    method = method,
    learner = learner,
    policy = policy,
    nuisance = nuisance_fit,
    score = score_details,
    training = training_details,
    blueprint = policy_data$blueprint,
    nuisance_blueprint = nuisance_data$blueprint,
    treatment_map = treatment_info$map,
    treatment = treatment,
    cluster = cluster,
    cluster_ids = cluster_ids,
    target = population$target,
    size = if (is.character(size)) size else NULL,
    weight_column = if (is.character(weights)) weights else NULL,
    maximize = maximize,
    control = control,
    n = nrow(data),
    p = ncol(policy_data$x),
    training_data = data,
    runtime = proc.time()[["elapsed"]] - started
  )
  structure(fit, class = "cwtr_fit")
}
