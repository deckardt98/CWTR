# The empirical bounded hinge loss is mean(abs(z)) - mean(z * score).
# Binary learners maximize the same expression with score equal to action.
.cwtr_policy_sign <- function(x) ifelse(x >= 0, 1, -1)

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
    if (is.null(colnames(x))) colnames(x) <- paste0("X", seq_len(ncol(x)))
    if (anyNA(colnames(x)) || anyDuplicated(colnames(x)) || any(!nzchar(colnames(x)))) {
      stop("Policy feature names must be nonempty and unique.", call. = FALSE)
    }
  } else {
    if (ncol(x) != length(feature_names)) {
      stop("Prediction has the wrong number of policy features.", call. = FALSE)
    }
    if (!is.null(colnames(x))) {
      if (anyNA(colnames(x)) || anyDuplicated(colnames(x)) ||
          !setequal(colnames(x), feature_names)) {
        stop("Prediction feature names differ from the fitting features.", call. = FALSE)
      }
      x <- x[, feature_names, drop = FALSE]
    } else colnames(x) <- feature_names
  }
  x
}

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
  answer <- sweep(sweep(x, 2L, scaling$center, "-"), 2L, scaling$scale, "/")
  if (any(!is.finite(answer))) {
    stop("Policy features overflow after standardization. Rescale them first.", call. = FALSE)
  }
  answer
}

.cwtr_policy_distance2 <- function(x, centers) {
  d <- outer(rowSums(x * x), rowSums(centers * centers), "+") -
    2 * tcrossprod(x, centers)
  if (any(!is.finite(d))) {
    stop("Policy feature distances overflow. Rescale the features first.", call. = FALSE)
  }
  pmax(d, 0)
}

.cwtr_policy_midpoints <- function(lower, upper) {
  cut <- lower / 2 + upper / 2
  cut[cut >= upper] <- lower[cut >= upper]
  cut
}

.cwtr_policy_cuts <- function(x, max_cuts, min_leaf) {
  values <- sort(unique(x))
  if (length(values) < 2L) return(numeric())
  count <- tabulate(match(x, values), nbins = length(values))
  left_n <- head(cumsum(count), -1L)
  admissible <- left_n >= min_leaf & length(x) - left_n >= min_leaf
  cut <- .cwtr_policy_midpoints(head(values, -1L), tail(values, -1L))[admissible]
  if (length(cut) > max_cuts) {
    cut <- cut[unique(as.integer(round(seq(1, length(cut), length.out = max_cuts))))]
  }
  cut
}

.cwtr_policy_threshold_fit <- function(x, z) {
  order_x <- order(x[, 1L])
  sorted_x <- x[order_x, 1L]
  end_group <- which(c(head(sorted_x, -1L) != tail(sorted_x, -1L), TRUE))
  cut_index <- head(end_group, -1L)
  cut <- if (length(cut_index)) .cwtr_policy_midpoints(
    sorted_x[cut_index], sorted_x[cut_index + 1L]) else numeric()
  total <- sum(z)
  increasing <- if (length(cut)) total - 2 * cumsum(z[order_x])[cut_index] else numeric()
  objective <- c(total, -total, increasing, -increasing)
  tolerance <- 64 * .Machine$double.eps * max(1, sum(abs(z)))
  best <- which(objective >= max(objective) - tolerance)[1L]
  if (best <= 2L) {
    result <- list(kind = "constant", action = c(1, -1)[best])
  } else {
    index <- best - 2L
    orientation <- if (index <= length(cut)) 1 else -1
    if (orientation == -1) index <- index - length(cut)
    threshold <- cut[index]
    # A midpoint between adjacent floating-point numbers may equal an endpoint.
    # Choose the endpoint that preserves the split and assigns a zero score +1.
    if (orientation == 1 && threshold <= sorted_x[cut_index[index]]) {
      threshold <- sorted_x[cut_index[index] + 1L]
    }
    result <- list(kind = "threshold", threshold = threshold,
                   orientation = orientation)
  }
  result$diagnostics <- list(exact = TRUE, converged = TRUE,
    certified_global_optimum = TRUE,
    optimization = "complete one-feature threshold enumeration",
    candidate_count = length(objective), optimum_sum = max(objective),
    optimization_gap_sum = max(objective) - objective[best])
  result
}

.cwtr_policy_kernel_fit <- function(x, z, bandwidth) {
  scaling <- .cwtr_policy_scale_fit(x)
  centers <- .cwtr_policy_scale(x, scaling)
  distance2 <- .cwtr_policy_distance2(centers, centers)
  positive <- distance2[upper.tri(distance2) & distance2 > 1e-12]
  reference_width <- if (length(positive)) sqrt(stats::median(positive)) else 1
  width <- bandwidth * reference_width
  if (!is.finite(width) || width <= 0 || !is.finite(width^2) || width^2 == 0) {
    stop("`bandwidth` produces an unrepresentable Gaussian width.", call. = FALSE)
  }
  kernel <- exp(-distance2 / (2 * width^2))
  kernel_sum <- as.vector(kernel %*% z)
  norm2_raw <- sum(z * kernel_sum)
  roundoff <- 128 * .Machine$double.eps * max(1, sum(abs(z))^2)
  if (norm2_raw < -roundoff) {
    stop("The Gaussian kernel quadratic form is numerically negative.", call. = FALSE)
  }
  norm2 <- max(norm2_raw, 0)
  numerically_zero <- norm2 <= roundoff
  alpha <- if (numerically_zero) rep(0, length(z)) else z / sqrt(norm2)
  margin <- as.vector(kernel %*% alpha)
  if (any(abs(margin) > 1 + 1e-8)) {
    stop("The fitted kernel score exceeds its theoretical unit bound.", call. = FALSE)
  }
  list(kind = "kernel", scaling = scaling, centers = centers, width = width,
    reference_width = reference_width, bandwidth_multiplier = bandwidth,
    alpha = alpha, diagnostics = list(exact = TRUE, converged = TRUE,
      certified_global_optimum = !numerically_zero || norm2 == 0,
      optimization = "closed-form Gaussian RKHS unit-ball maximization",
      optimum_sum = sqrt(norm2),
      optimization_gap_sum = max(0, sqrt(norm2) - sum(z * margin)),
      norm_squared_raw = norm2_raw,
      rkhs_norm_squared = sum(alpha * as.vector(kernel %*% alpha)),
      zero_kernel_mean = numerically_zero, roundoff_tolerance = roundoff,
      center_count = nrow(x)))
}

.cwtr_policy_tree_fit <- function(x, z, control) {
  tolerance <- 64 * .Machine$double.eps * max(1, sum(abs(z)))
  candidate_count <- 0L
  leaf <- function(idx) list(type = "leaf", action = .cwtr_policy_sign(sum(z[idx])),
    n = length(idx), score_sum = sum(z[idx]), leaves = 1L,
    objective_sum = abs(sum(z[idx])))
  better <- function(value, leaves, best) value > best$objective_sum + tolerance ||
    (abs(value - best$objective_sum) <= tolerance && leaves < best$leaves)
  search <- function(idx, remaining_depth) {
    best <- leaf(idx)
    if (remaining_depth == 0L || length(idx) < 2 * control$min_leaf ||
        abs(best$score_sum) >= sum(abs(z[idx])) - tolerance) return(best)
    for (j in seq_len(ncol(x))) {
      for (cut in .cwtr_policy_cuts(x[idx, j], control$max_cuts, control$min_leaf)) {
        left_idx <- idx[x[idx, j] <= cut]
        right_idx <- idx[x[idx, j] > cut]
        candidate_count <<- candidate_count + 1L
        left <- search(left_idx, remaining_depth - 1L)
        right <- search(right_idx, remaining_depth - 1L)
        value <- left$objective_sum + right$objective_sum
        leaves <- left$leaves + right$leaves
        if (better(value, leaves, best)) {
          best <- list(type = "split", feature = j, feature_name = colnames(x)[j],
            cut = cut, left = left, right = right, n = length(idx),
            leaves = leaves, objective_sum = value)
        }
      }
    }
    best
  }
  best <- search(seq_len(nrow(x)), control$tree_depth)
  list(kind = "tree", tree = best, tree_text = .cwtr_policy_tree_text(best),
    diagnostics = list(exact = TRUE, converged = TRUE,
      certified_global_optimum = TRUE,
      optimization = "exhaustive search over the specified tree candidates",
      optimum_sum = best$objective_sum, optimization_gap_sum = 0,
      leaves = best$leaves, candidate_count = candidate_count,
      tree_depth = control$tree_depth, max_cuts = control$max_cuts,
      min_leaf = control$min_leaf))
}

.cwtr_policy_tree_predict <- function(tree, x) {
  answer <- numeric(nrow(x))
  visit <- function(node, idx) {
    if (!length(idx)) return(invisible(NULL))
    if (node$type == "leaf") answer[idx] <<- node$action else {
      left <- x[idx, node$feature] <= node$cut
      visit(node$left, idx[left])
      visit(node$right, idx[!left])
    }
  }
  visit(tree, seq_len(nrow(x)))
  answer
}

.cwtr_policy_tree_text <- function(tree, indent = "") {
  if (tree$type == "leaf") {
    return(paste0(indent, "Assign ", if (tree$action == 1) "+1" else "-1",
                  " (", tree$n, " training clusters)"))
  }
  c(paste0(indent, "If ", tree$feature_name, " <= ", format(tree$cut, digits = 6)),
    .cwtr_policy_tree_text(tree$left, paste0(indent, "  ")),
    paste0(indent, "Otherwise"),
    .cwtr_policy_tree_text(tree$right, paste0(indent, "  ")))
}

.cwtr_fit_policy <- function(x, z, learner, control = cwtr_control()) {
  started <- proc.time()[["elapsed"]]
  control <- .cwtr_validate_control(control)
  learner <- match.arg(learner, c("tree", "kernel", "linear", "neural"))
  x <- .cwtr_policy_matrix(x)
  if (nrow(x) < 1L || !is.numeric(z) || is.complex(z) || !is.null(dim(z)) ||
      length(z) != nrow(x) || any(!is.finite(z))) {
    stop("Supply one finite signed score for every training cluster.", call. = FALSE)
  }
  score_scale <- mean(abs(z))
  if (!is.finite(score_scale)) stop("The score scale overflowed.", call. = FALSE)
  scaled_z <- if (score_scale > 0) z / score_scale else z
  if (score_scale == 0) {
    fitted <- list(kind = "constant", action = 1, diagnostics = list(
      exact = TRUE, converged = TRUE, certified_global_optimum = TRUE,
      optimization = "constant action for zero signed scores",
      optimum_sum = 0, optimization_gap_sum = 0))
  } else {
    fitted <- switch(learner,
      tree = .cwtr_policy_tree_fit(x, scaled_z, control),
      kernel = .cwtr_policy_kernel_fit(x, scaled_z, control$bandwidth),
      linear = if (ncol(x) == 1L) .cwtr_policy_threshold_fit(x, scaled_z) else
        .cwtr_policy_linear_fit(x, scaled_z, control),
      neural = .cwtr_policy_neural_fit(x, scaled_z, control))
  }
  fitted$learner <- learner
  fitted$feature_names <- colnames(x)
  fitted$n_train <- nrow(x)
  fitted$score_scale <- score_scale
  fitted$control <- control
  fitted$training_score <- .cwtr_predict_policy(fitted, x, "score")
  fitted$training_action <- .cwtr_policy_sign(fitted$training_score)
  fitted$diagnostics$zero_score <- score_scale == 0
  fitted$diagnostics$normalized_objective <- mean(scaled_z * fitted$training_score)
  fitted$diagnostics$training_objective <- mean(z * fitted$training_score)
  fitted$diagnostics$training_action_objective <- mean(z * fitted$training_action)
  fitted$diagnostics$weighted_hinge_loss <- mean(abs(z) - z * fitted$training_score)
  fitted$diagnostics$weighted_classification_loss <- mean(abs(z) *
    (fitted$training_action != .cwtr_policy_sign(z)))
  fitted$diagnostics$optimization_gap <-
    fitted$diagnostics$optimization_gap_sum * score_scale / nrow(x)
  fitted$diagnostics$maximum_training_score <- max(abs(fitted$training_score))
  fitted$diagnostics$seconds <- proc.time()[["elapsed"]] - started
  fitted
}

.cwtr_predict_policy <- function(object, newx, type = c("action", "score")) {
  type <- match.arg(type)
  x <- .cwtr_policy_matrix(newx, object$feature_names)
  if (nrow(x) == 0L) return(numeric())
  score <- switch(object$kind,
    constant = rep(object$action, nrow(x)),
    threshold = if (object$orientation == 1) ifelse(x[, 1L] >= object$threshold, 1, -1)
      else ifelse(x[, 1L] <= object$threshold, 1, -1),
    tree = .cwtr_policy_tree_predict(object$tree, x),
    kernel = as.vector(exp(-.cwtr_policy_distance2(.cwtr_policy_scale(x, object$scaling),
      object$centers) / (2 * object$width^2)) %*% object$alpha),
    linear = .cwtr_policy_linear_predict(object, x),
    neural = .cwtr_policy_neural_predict(object, x),
    stop("Unknown fitted policy kind.", call. = FALSE))
  if (any(!is.finite(score)) || any(abs(score) > 1 + 1e-8)) {
    stop("The predicted policy score violates its finite unit bound.", call. = FALSE)
  }
  if (type == "score") as.numeric(score) else as.numeric(.cwtr_policy_sign(score))
}
