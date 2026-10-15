# With one feature, every affine decision is a threshold in one of two
# directions or a constant. Sorting once lets us evaluate all of them.
.cwtr_policy_threshold_fit <- function(x, z) {
  order_x <- order(x[, 1L])
  sorted_x <- x[order_x, 1L]
  last_in_group <- which(c(head(sorted_x, -1L) != tail(sorted_x, -1L), TRUE))
  cut_index <- head(last_in_group, -1L)

  cuts <- numeric()
  increasing_objective <- numeric()
  total_score <- sum(z)
  if (length(cut_index)) {
    cuts <- .cwtr_policy_midpoints(sorted_x[cut_index], sorted_x[cut_index + 1L])
    left_score <- cumsum(z[order_x])[cut_index]
    # Starting from treatment +1 everywhere, a left-side -1 decision changes
    # the objective by minus twice the sum of scores on that side.
    increasing_objective <- total_score - 2 * left_score
  }

  # Constants come first so a tie favors the simpler rule, then treatment +1.
  objective <- c(total_score, -total_score, increasing_objective, -increasing_objective)
  tolerance <- 64 * .Machine$double.eps * max(1, sum(abs(z)))
  best <- which(objective >= max(objective) - tolerance)[1L]
  if (best <= 2L) {
    fitted <- list(kind = "constant", action = c(1, -1)[best])
  } else {
    index <- best - 2L
    orientation <- if (index <= length(cuts)) 1 else -1
    if (orientation == -1) {
      index <- index - length(cuts)
    }
    threshold <- cuts[index]

    # If no floating-point midpoint exists, use the endpoint that preserves
    # the training split and still assigns a score tie to treatment +1.
    if (orientation == 1 && threshold <= sorted_x[cut_index[index]]) {
      threshold <- sorted_x[cut_index[index] + 1L]
    }
    fitted <- list(
      kind = "threshold",
      threshold = threshold,
      orientation = orientation
    )
  }

  fitted$diagnostics <- list(
    exact = TRUE,
    converged = TRUE,
    certified_global_optimum = TRUE,
    optimization = "complete one-feature threshold enumeration",
    candidate_count = length(objective),
    optimum_sum = max(objective),
    optimization_gap_sum = max(objective) - objective[best]
  )
  fitted
}

.cwtr_policy_threshold_predict <- function(object, x) {
  if (object$orientation == 1) {
    ifelse(x[, 1L] >= object$threshold, 1, -1)
  } else {
    ifelse(x[, 1L] <= object$threshold, 1, -1)
  }
}
