# A Gaussian kernel has K(x, x) = 1. Restricting its RKHS norm to at most one
# therefore bounds every fitted score by one, including during optimization.
# The maximizing coefficients have the closed form z / sqrt(z' K z).
.cwtr_policy_kernel_fit <- function(x, z, bandwidth) {
  scaling <- .cwtr_policy_scale_fit(x)
  centers <- .cwtr_policy_scale(x, scaling)
  squared_distances <- .cwtr_policy_distance2(centers, centers)

  # Estimate the distance scale from distinct training profiles only.
  positive_squared_distances <- squared_distances[
    upper.tri(squared_distances) & squared_distances > 1e-12
  ]
  reference_width <- 1
  if (length(positive_squared_distances)) {
    reference_width <- sqrt(stats::median(positive_squared_distances))
  }
  width <- bandwidth * reference_width
  if (!is.finite(width) || width <= 0 || !is.finite(width^2) || width^2 == 0) {
    stop("`bandwidth` produces an unrepresentable Gaussian width.", call. = FALSE)
  }

  kernel <- exp(-squared_distances / (2 * width^2))
  kernel_score <- as.vector(kernel %*% z)
  norm_squared_raw <- sum(z * kernel_score)
  roundoff <- 128 * .Machine$double.eps * max(1, sum(abs(z))^2)
  if (norm_squared_raw < -roundoff) {
    stop("The Gaussian kernel quadratic form is numerically negative.", call. = FALSE)
  }

  # A zero kernel mean has no preferred direction. A tiny nonzero mean can
  # also be indistinguishable from zero at floating-point precision.
  norm_squared <- max(norm_squared_raw, 0)
  numerically_zero <- norm_squared <= roundoff
  if (numerically_zero) {
    coefficients <- rep(0, length(z))
  } else {
    coefficients <- z / sqrt(norm_squared)
  }
  fitted_score <- as.vector(kernel %*% coefficients)
  if (any(abs(fitted_score) > 1 + 1e-8)) {
    stop("The fitted kernel score exceeds its theoretical unit bound.", call. = FALSE)
  }

  diagnostics <- list(
    exact = TRUE,
    converged = TRUE,
    certified_global_optimum = !numerically_zero || norm_squared == 0,
    optimization = "closed-form Gaussian RKHS unit-ball maximization",
    optimum_sum = sqrt(norm_squared),
    optimization_gap_sum = max(0, sqrt(norm_squared) - sum(z * fitted_score)),
    norm_squared_raw = norm_squared_raw,
    rkhs_norm_squared = sum(coefficients * as.vector(kernel %*% coefficients)),
    zero_kernel_mean = numerically_zero,
    roundoff_tolerance = roundoff,
    center_count = nrow(x)
  )
  list(
    kind = "kernel",
    scaling = scaling,
    centers = centers,
    width = width,
    reference_width = reference_width,
    bandwidth_multiplier = bandwidth,
    alpha = coefficients,
    diagnostics = diagnostics
  )
}

.cwtr_policy_kernel_predict <- function(object, x) {
  standardized <- .cwtr_policy_scale(x, object$scaling)
  squared_distances <- .cwtr_policy_distance2(standardized, object$centers)
  kernel <- exp(-squared_distances / (2 * object$width^2))
  as.vector(kernel %*% object$alpha)
}

.cwtr_policy_distance2 <- function(x, centers) {
  squared_norms <- outer(rowSums(x * x), rowSums(centers * centers), "+")
  squared_distances <- squared_norms - 2 * tcrossprod(x, centers)
  if (any(!is.finite(squared_distances))) {
    stop("Policy feature distances overflow. Rescale the features first.", call. = FALSE)
  }
  pmax(squared_distances, 0)
}
