#' Supply predictions from external models
#'
#' Supply one prediction per cluster, in the same order as the data passed
#' to [cwtr()]. Fit each model using clusters outside the prediction fold,
#' or supply known functions from a simulation. Outcome predictions use the
#' original outcome scale, including when `maximize = FALSE`.
#'
#' @param pi Probability of the positive treatment, strictly between 0 and 1.
#' @param m Mean cluster outcome given baseline covariates, averaged over
#'   treatment assignment. ODRL uses this marginal mean to center outcomes.
#' @param mu1,mu0 Mean cluster outcome under the positive and negative
#'   treatments, respectively. AIPW uses these two arm-specific means.
#' @param fold_id Optional identifiers of the folds used to obtain predictions.
#' @param out_of_fold Set to `TRUE` when predictions were fitted without their
#'   evaluation clusters, or are known functions. This flag records your
#'   declaration about how the external predictions were obtained.
#' @return A `cwtr_nuisance` list. [cwtr()] estimates any missing predictions
#'   needed by the selected method.
#' @export
#' @examples
#' dat <- cwtr_simulate(40, seed = 1)$clusters
#' known <- cwtr_nuisance(pi = dat$pi, m = dat$m, out_of_fold = TRUE)
#' fit <- cwtr(outcome ~ x1 + x2, dat, nuisance = known)
cwtr_nuisance <- function(pi = NULL, m = NULL, mu1 = NULL, mu0 = NULL,
                          fold_id = NULL, out_of_fold = FALSE) {
  if (!is.logical(out_of_fold) || length(out_of_fold) != 1L || is.na(out_of_fold)) {
    .cwtr_stop("`out_of_fold` must be TRUE or FALSE.")
  }

  predictions <- list(pi = pi, m = m, mu1 = mu1, mu0 = mu0)
  for (component in names(predictions)) {
    values <- predictions[[component]]
    if (!is.null(values) && (!is.numeric(values) || is.complex(values) ||
        !length(values) || any(!is.finite(values)))) {
      .cwtr_stop("`", component, "` must contain finite numeric predictions.")
    }
  }
  if (!is.null(pi) && any(pi <= 0 | pi >= 1)) {
    .cwtr_stop("`pi` must lie strictly between 0 and 1.")
  }
  if (!is.null(fold_id) && (anyNA(fold_id) || !is.atomic(fold_id))) {
    .cwtr_stop("`fold_id` must contain nonmissing fold identifiers.")
  }

  structure(
    c(predictions, list(fold_id = fold_id, out_of_fold = out_of_fold)),
    class = "cwtr_nuisance"
  )
}

#' Construct IPW, ODRL, or AIPW cluster scores
#'
#' Each row represents one cluster, and outcomes and outcome predictions
#' are cluster averages. The score's sign supplies a classification label.
#' Its magnitude gives the cost of choosing the opposite treatment.
#' Negative outcomes are allowed, and scores use the supplied outcome scale.
#'
#' @param a Binary common treatment, coded 0/1, -1/+1, logical, or two levels.
#' @param y Numeric mean outcome for each cluster.
#' @param method One of `"ODRL"`, `"AIPW"`, or `"IPW"`, ignoring case.
#' @param propensity Probability of the positive treatment, one value or a vector.
#' @param m Marginal mean outcome predictions for ODRL.
#' @param mu1,mu0 Positive-arm and negative-arm outcome means for AIPW.
#' @param weights Nonnegative baseline cluster weights, defaulting to one.
#' @param positive Positive treatment level for character or factor treatment.
#' @return Numeric signed scores, one per cluster.
#' @export
#' @examples
#' cwtr_score(c(0, 1), c(2, 4), method = "ODRL", propensity = 0.5, m = c(3, 3))
cwtr_score <- function(a, y, method = "ODRL", propensity, m = NULL,
                        mu1 = NULL, mu0 = NULL, weights = NULL, positive = NULL) {
  method <- match.arg(toupper(method), c("ODRL", "AIPW", "IPW"))
  action <- .cwtr_treatment(a, positive)$action
  n <- length(action)
  y <- .cwtr_numeric(y, n, "y")
  p <- .cwtr_numeric(propensity, n, "propensity", TRUE)
  if (any(p <= 0 | p >= 1)) {
    .cwtr_stop("`propensity` must lie strictly between 0 and 1.")
  }

  w <- if (is.null(weights)) rep(1, n) else .cwtr_numeric(weights, n, "weights", TRUE)
  if (any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0) {
    .cwtr_stop("Weights must be nonnegative with a finite positive total.")
  }

  if (method == "IPW") {
    observed_probability <- ifelse(action == 1, p, 1 - p)
    score <- action * y / observed_probability
  } else if (method == "ODRL") {
    # m averages over treatment assignment at the baseline profile.
    m <- .cwtr_numeric(m, n, "m")
    treatment_mean <- 2 * p - 1
    treatment_residual <- action - treatment_mean
    outcome_residual <- y - m
    score <- treatment_residual * outcome_residual
  } else {
    # AIPW adjusts the difference between the two arm-specific outcome means.
    mu1 <- .cwtr_numeric(mu1, n, "mu1")
    mu0 <- .cwtr_numeric(mu0, n, "mu0")
    mean_difference <- mu1 - mu0
    positive_correction <- (action == 1) * (y - mu1) / p
    negative_correction <- (action == -1) * (y - mu0) / (1 - p)
    score <- mean_difference + positive_correction - negative_correction
  }

  weighted_score <- w * score
  if (any(!is.finite(weighted_score))) {
    .cwtr_stop("Cluster scores overflowed. Check outcome, weight, and propensity scales.")
  }
  weighted_score
}

.cwtr_folds <- function(a, folds, fold_id, seed, need_arms = TRUE) {
  n <- length(a)
  if (is.null(fold_id)) {
    if (!is.numeric(folds) || length(folds) != 1L || !is.finite(folds) ||
        folds != floor(folds) || folds < 2L) {
      .cwtr_stop("`folds` must be an integer of at least 2.")
    }
    n_folds <- min(folds, n)
    if (need_arms) n_folds <- min(n_folds, min(table(a)))
    if (n_folds < 2L) {
      .cwtr_stop("Cross-fitting needs at least two clusters in each treatment arm. Supply externally trained nuisance predictions for smaller samples.")
    }

    fold_id <- .cwtr_seed(seed, {
      assignment <- integer(n)
      if (need_arms) {
        # Distribute each arm across folds to keep both arms in training.
        for (arm in unique(a)) {
          rows <- which(a == arm)
          rows <- rows[sample.int(length(rows))]
          assignment[rows] <- rep(seq_len(n_folds), length.out = length(rows))
        }
      } else {
        assignment[sample.int(n)] <- rep(seq_len(n_folds), length.out = n)
      }
      assignment
    })
  }

  if (!is.atomic(fold_id) || length(fold_id) != n || anyNA(fold_id) ||
      length(unique(fold_id)) < 2L) {
    .cwtr_stop("`fold_id` must contain at least two nonmissing folds, one identifier per cluster.")
  }
  if (need_arms) {
    for (fold in unique(fold_id)) {
      training_arms <- unique(a[fold_id != fold])
      if (length(training_arms) < 2L) {
        .cwtr_stop("Every nuisance training fold must contain both treatment arms.")
      }
    }
  }
  fold_id
}

.cwtr_regress <- function(x, y, newx, binomial = FALSE) {
  # Estimate scaling on training clusters and reuse it for prediction.
  center <- colMeans(x)
  scale <- apply(x, 2L, stats::sd)
  scale[!is.finite(scale) | scale < 1e-10] <- 1
  training_scaled <- sweep(x, 2L, center, "-")
  training_scaled <- sweep(training_scaled, 2L, scale, "/")
  prediction_scaled <- sweep(newx, 2L, center, "-")
  prediction_scaled <- sweep(prediction_scaled, 2L, scale, "/")
  training_design <- cbind(1, training_scaled)
  prediction_design <- cbind(1, prediction_scaled)

  if (binomial) {
    fit <- suppressWarnings(stats::glm.fit(
      training_design, y, family = stats::binomial(),
      control = stats::glm.control(maxit = 100)
    ))
  } else {
    fit <- stats::lm.fit(training_design, y)
  }

  coefficients <- fit$coefficients
  coefficients[is.na(coefficients)] <- 0
  prediction <- drop(prediction_design %*% coefficients)
  if (binomial) prediction <- stats::plogis(prediction)
  list(
    prediction = prediction,
    rank_deficient = fit$rank < ncol(training_design),
    converged = if (binomial) isTRUE(fit$converged) else TRUE
  )
}

.cwtr_resolve_nuisance <- function(x, a, y, method, propensity = NULL,
    nuisance = NULL, folds = 5, fold_id = NULL, seed = 1,
    propensity_bounds = c(0.01, 0.99)) {
  n <- length(y)
  if (is.null(nuisance)) nuisance <- cwtr_nuisance()
  if (!inherits(nuisance, "cwtr_nuisance")) {
    .cwtr_stop("Use `cwtr_nuisance()` to supply external predictions.")
  }
  if (!is.null(propensity_bounds) && (!is.numeric(propensity_bounds) ||
      length(propensity_bounds) != 2L || any(!is.finite(propensity_bounds)) ||
      propensity_bounds[1L] <= 0 || propensity_bounds[2L] >= 1 ||
      propensity_bounds[1L] >= propensity_bounds[2L])) {
    .cwtr_stop("`propensity_bounds` must be NULL or two increasing probabilities strictly between 0 and 1.")
  }

  # Start with supplied predictions and known assignment probabilities.
  predictions <- nuisance
  for (component in c("pi", "m", "mu1", "mu0")) {
    if (!is.null(predictions[[component]])) {
      predictions[[component]] <- .cwtr_numeric(predictions[[component]], n, component)
    }
  }
  if (!is.null(propensity)) {
    known_probability <- .cwtr_numeric(propensity, n, "propensity", TRUE)
    if (any(known_probability <= 0 | known_probability >= 1)) {
      .cwtr_stop("Known propensity must lie strictly between 0 and 1.")
    }
    if (!is.null(predictions$pi) &&
        !isTRUE(all.equal(known_probability, predictions$pi, check.attributes = FALSE))) {
      .cwtr_stop("Known `propensity` and supplied nuisance `pi` disagree.")
    }
    predictions$pi <- known_probability
  }

  # ODRL needs the marginal mean m; AIPW needs the two treatment-arm means.
  needed <- "pi"
  if (method == "ODRL") needed <- c(needed, "m")
  if (method == "AIPW") needed <- c(needed, "mu1", "mu0")
  to_estimate <- needed[vapply(needed, function(component) {
    is.null(predictions[[component]])
  }, logical(1))]
  external <- intersect(needed, names(nuisance)[!vapply(nuisance, is.null, logical(1))])
  if (length(external) && !isTRUE(nuisance$out_of_fold)) {
    warning("External nuisance predictions are not marked out_of_fold = TRUE. Use held-out or known predictions for the cross-fitted procedure.", call. = FALSE)
  }
  if (!is.null(nuisance$fold_id)) {
    if (length(nuisance$fold_id) != n) {
      .cwtr_stop("External `fold_id` must have one entry per cluster.")
    }
    if (!is.null(fold_id) &&
        !identical(as.character(fold_id), as.character(nuisance$fold_id))) {
      .cwtr_stop("External and requested fold identifiers disagree.")
    }
    fold_id <- nuisance$fold_id
  }

  propensity_source <- "estimated"
  if (!is.null(nuisance$pi)) propensity_source <- "external"
  if (!is.null(propensity)) propensity_source <- "known"
  diagnostics <- list(
    propensity_source = propensity_source,
    estimated = to_estimate,
    external = external,
    clipped = 0L,
    rank_deficient_fits = 0L,
    nonconverged_fits = 0L,
    requested_folds = folds,
    propensity_bounds = if ("pi" %in% to_estimate) propensity_bounds else NULL
  )

  if (length(to_estimate)) {
    need_arms <- any(c("pi", "mu1", "mu0") %in% to_estimate)
    fold_id <- .cwtr_folds(a, folds, fold_id, seed, need_arms)
    for (component in to_estimate) predictions[[component]] <- numeric(n)

    # Fit outside each fold, then predict every cluster in that fold.
    for (fold in unique(fold_id)) {
      heldout_rows <- which(fold_id == fold)
      training_rows <- which(fold_id != fold)
      for (component in to_estimate) {
        model_rows <- training_rows
        if (component == "mu1") model_rows <- training_rows[a[training_rows] == 1]
        if (component == "mu0") model_rows <- training_rows[a[training_rows] == -1]

        response <- y[model_rows]
        if (component == "pi") response <- as.numeric(a[model_rows] == 1)
        model <- .cwtr_regress(
          x = x[model_rows, , drop = FALSE],
          y = response,
          newx = x[heldout_rows, , drop = FALSE],
          binomial = component == "pi"
        )
        predictions[[component]][heldout_rows] <- model$prediction
        diagnostics$rank_deficient_fits <- diagnostics$rank_deficient_fits + model$rank_deficient
        diagnostics$nonconverged_fits <- diagnostics$nonconverged_fits + !model$converged
      }
    }

    # Clip only probabilities estimated here; retain supplied probabilities.
    if ("pi" %in% to_estimate && !is.null(propensity_bounds)) {
      untrimmed <- predictions$pi
      predictions$pi <- pmin(propensity_bounds[2L], pmax(propensity_bounds[1L], untrimmed))
      diagnostics$clipped <- sum(untrimmed != predictions$pi)
    }
  } else if (!is.null(fold_id)) {
    fold_id <- .cwtr_folds(a, folds, fold_id, seed, need_arms = FALSE)
  }

  for (component in needed) .cwtr_numeric(predictions[[component]], n, component)
  if (any(predictions$pi <= 0 | predictions$pi >= 1)) {
    .cwtr_stop("Propensity predictions reached 0 or 1. Use a stable external model or set `propensity_bounds`.")
  }
  diagnostics$folds <- if (is.null(fold_id)) 0L else length(unique(fold_id))
  diagnostics$propensity_range <- range(predictions$pi)
  if (diagnostics$nonconverged_fits > 0L) {
    warning("Some logistic nuisance fits did not converge. Inspect `fit$nuisance$diagnostics` and consider external nuisance predictions.", call. = FALSE)
  }
  predictions$fold_id <- fold_id
  predictions$out_of_fold <- !length(external) || isTRUE(nuisance$out_of_fold)
  predictions$diagnostics <- diagnostics
  predictions
}
