# Policy fitting starts with one signed score z per cluster. Positive scores
# favor treatment +1, negative scores favor -1, and abs(z) measures the cost of
# choosing the other treatment. Maximizing mean(z * fitted_score) over scores
# bounded by one minimizes the weighted hinge loss
# mean(abs(z)) - mean(z * fitted_score).
# Neural fitting also penalizes the size of its parameters.
.cwtr_fit_policy <- function(x, z, learner, control = cwtr_control()) {
  started <- proc.time()[["elapsed"]]
  control <- .cwtr_validate_control(control)
  learner <- match.arg(learner, c("tree", "kernel", "linear", "neural"))
  x <- .cwtr_policy_matrix(x)
  if (nrow(x) < 1L || !is.numeric(z) || is.complex(z) || !is.null(dim(z)) ||
      length(z) != nrow(x) || any(!is.finite(z))) {
    stop("Supply one finite signed score for every training cluster.", call. = FALSE)
  }

  # A common positive rescaling preserves policy comparisons and makes the
  # neural penalty independent of the units used to measure the outcome.
  score_scale <- mean(abs(z))
  if (!is.finite(score_scale)) {
    stop("The score scale overflowed.", call. = FALSE)
  }
  scaled_z <- if (score_scale > 0) z / score_scale else z

  if (score_scale == 0) {
    fitted <- list(
      kind = "constant",
      action = 1,
      diagnostics = list(
        exact = TRUE,
        converged = TRUE,
        certified_global_optimum = TRUE,
        optimization = "constant action for zero signed scores",
        optimum_sum = 0,
        optimization_gap_sum = 0
      )
    )
  } else if (learner == "tree") {
    fitted <- .cwtr_policy_tree_fit(x, scaled_z, control)
  } else if (learner == "kernel") {
    fitted <- .cwtr_policy_kernel_fit(x, scaled_z, control$bandwidth)
  } else if (learner == "linear" && ncol(x) == 1L) {
    fitted <- .cwtr_policy_threshold_fit(x, scaled_z)
  } else if (learner == "linear") {
    fitted <- .cwtr_policy_linear_fit(x, scaled_z, control)
  } else {
    fitted <- .cwtr_policy_neural_fit(x, scaled_z, control)
  }

  fitted$learner <- learner
  fitted$feature_names <- colnames(x)
  fitted$n_train <- nrow(x)
  fitted$score_scale <- score_scale
  fitted$control <- control
  fitted$training_score <- .cwtr_predict_policy(fitted, x, "score")
  fitted$training_action <- .cwtr_policy_sign(fitted$training_score)

  # Report the bounded-score objective and the final binary decisions
  # separately. Their criteria can differ for kernel and neural learners.
  diagnostics <- fitted$diagnostics
  diagnostics$zero_score <- score_scale == 0
  diagnostics$normalized_objective <- mean(scaled_z * fitted$training_score)
  diagnostics$training_objective <- mean(z * fitted$training_score)
  diagnostics$training_action_objective <- mean(z * fitted$training_action)
  diagnostics$weighted_hinge_loss <- mean(abs(z) - z * fitted$training_score)
  wrong_action <- fitted$training_action != .cwtr_policy_sign(z)
  diagnostics$weighted_classification_loss <- mean(abs(z) * wrong_action)
  diagnostics$optimization_gap <- diagnostics$optimization_gap_sum * score_scale / nrow(x)
  diagnostics$maximum_training_score <- max(abs(fitted$training_score))
  diagnostics$seconds <- proc.time()[["elapsed"]] - started
  fitted$diagnostics <- diagnostics
  fitted
}

.cwtr_predict_policy <- function(object, newx, type = c("action", "score")) {
  type <- match.arg(type)
  x <- .cwtr_policy_matrix(newx, object$feature_names)
  if (nrow(x) == 0L) {
    return(numeric())
  }

  score <- switch(object$kind,
    constant = rep(object$action, nrow(x)),
    threshold = .cwtr_policy_threshold_predict(object, x),
    tree = .cwtr_policy_tree_predict(object$tree, x),
    kernel = .cwtr_policy_kernel_predict(object, x),
    linear = .cwtr_policy_linear_predict(object, x),
    neural = .cwtr_policy_neural_predict(object, x),
    stop("Unknown fitted policy kind.", call. = FALSE)
  )
  if (any(!is.finite(score)) || any(abs(score) > 1 + 1e-8)) {
    stop("The predicted policy score violates its finite unit bound.", call. = FALSE)
  }
  if (type == "score") {
    return(as.numeric(score))
  }
  as.numeric(.cwtr_policy_sign(score))
}

# Every learner uses the same convention for a zero decision score.
.cwtr_policy_sign <- function(x) {
  ifelse(x >= 0, 1, -1)
}

.cwtr_policy_matrix <- function(x, feature_names = NULL) {
  if (is.data.frame(x) && !all(vapply(x, is.numeric, logical(1)))) {
    stop("Policy features must be numeric.", call. = FALSE)
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || is.complex(x) || ncol(x) < 1L || any(!is.finite(x))) {
    stop("Policy features must form a finite numeric matrix.", call. = FALSE)
  }
  storage.mode(x) <- "double"

  if (is.null(feature_names)) {
    if (is.null(colnames(x))) {
      colnames(x) <- paste0("X", seq_len(ncol(x)))
    }
    if (anyNA(colnames(x)) || anyDuplicated(colnames(x)) || any(!nzchar(colnames(x)))) {
      stop("Policy feature names must be nonempty and unique.", call. = FALSE)
    }
  } else {
    if (ncol(x) != length(feature_names)) {
      stop("Prediction has the wrong number of policy features.", call. = FALSE)
    }
    if (is.null(colnames(x))) {
      colnames(x) <- feature_names
    } else {
      if (anyNA(colnames(x)) || anyDuplicated(colnames(x)) ||
          !setequal(colnames(x), feature_names)) {
        stop("Prediction feature names differ from the fitting features.", call. = FALSE)
      }
      x <- x[, feature_names, drop = FALSE]
    }
  }
  x
}

# Store training means and scales so prediction uses the same feature units.
.cwtr_policy_scale_fit <- function(x) {
  center <- colMeans(x)
  centered <- sweep(x, 2L, center, "-")
  scale <- sqrt(colMeans(centered^2))
  scale[scale <= sqrt(.Machine$double.eps)] <- 1
  if (any(!is.finite(center)) || any(!is.finite(scale))) {
    stop("Policy features are too large to standardize. Rescale them first.", call. = FALSE)
  }
  list(center = center, scale = scale)
}

.cwtr_policy_scale <- function(x, scaling) {
  centered <- sweep(x, 2L, scaling$center, "-")
  standardized <- sweep(centered, 2L, scaling$scale, "/")
  if (any(!is.finite(standardized))) {
    stop("Policy features overflow after standardization. Rescale them first.", call. = FALSE)
  }
  standardized
}

# These cuts keep tied feature values together. The endpoint adjustment handles
# adjacent floating-point numbers whose midpoint rounds up to the upper value.
.cwtr_policy_midpoints <- function(lower, upper) {
  cut <- lower / 2 + upper / 2
  cut[cut >= upper] <- lower[cut >= upper]
  cut
}
