# Affine MILP construction and integrity audit adapted from odrlITR.
# Copyright (c) 2026 Jiaqi Tong. Reused under the MIT license.
#
# The solver chooses affine coefficients and one binary decision per cluster.
# Constraints link those decisions to the sign of each affine score.
.cwtr_policy_linear_fit <- function(x, z, control) {
  if (!requireNamespace("highs", quietly = TRUE)) {
    stop("Install the optional package `highs` to use learner = 'linear' with multiple features. A one-feature linear rule needs no solver.",
         call. = FALSE)
  }
  scaling <- .cwtr_policy_scale_fit(x)
  design <- cbind(`(Intercept)` = 1, .cwtr_policy_scale(x, scaling))
  n_clusters <- nrow(design)
  n_coefficients <- ncol(design)
  bound <- control$linear_bound
  margin <- control$linear_margin
  feasibility_tolerance <- min(1e-8, margin / 100)

  # Coefficients lie in [-bound, bound], so row_bound bounds each affine score.
  # A binary decision of one requires a nonnegative score. A decision of zero
  # requires a score at most -margin, giving an unambiguous negative action.
  row_bound <- bound * rowSums(abs(design))
  positive_constraint <- cbind(design, -diag(row_bound, nrow = n_clusters))
  negative_constraint <- cbind(design, -diag(row_bound + margin, nrow = n_clusters))
  constraint <- rbind(positive_constraint, negative_constraint)
  constraint_lower <- c(-row_bound, rep(-Inf, n_clusters))
  constraint_upper <- c(rep(Inf, n_clusters), rep(-margin, n_clusters))
  variable_lower <- c(rep(-bound, n_coefficients), rep(0, n_clusters))
  variable_upper <- c(rep(bound, n_coefficients), rep(1, n_clusters))
  variable_types <- c(rep("C", n_coefficients), rep("I", n_clusters))

  # Maximizing the 0/1 objective gives the same decisions as maximizing the
  # -1/+1 criterion. We convert its bound and gap back after fitting.
  objective <- c(rep(0, n_coefficients), z / n_clusters)
  solver_control <- highs::highs_control(
    threads = 1L,
    time_limit = control$linear_time_limit,
    mip_rel_gap = control$linear_mip_gap,
    mip_abs_gap = 0,
    mip_feasibility_tolerance = feasibility_tolerance,
    output_flag = FALSE,
    log_to_console = FALSE
  )
  solution <- highs::highs_solve(
    L = objective,
    lower = variable_lower,
    upper = variable_upper,
    A = constraint,
    lhs = constraint_lower,
    rhs = constraint_upper,
    types = variable_types,
    maximum = TRUE,
    control = solver_control
  )

  primal <- solution$primal_solution
  if (length(primal) != n_coefficients + n_clusters || any(!is.finite(primal)) ||
      !isTRUE(solution$solver_msg$value_valid)) {
    stop("HiGHS returned no finite feasible affine rule (", solution$status_message,
         "). Increase `linear_time_limit` or choose another learner.", call. = FALSE)
  }
  coefficients <- as.numeric(primal[seq_len(n_coefficients)])
  names(coefficients) <- colnames(design)
  binary_decisions <- primal[n_coefficients + seq_len(n_clusters)]

  # Check the returned numbers directly. The stored coefficients must reproduce
  # the decisions used in the solver's objective, within numerical tolerances.
  integrality_error <- max(pmin(abs(binary_decisions), abs(binary_decisions - 1)))
  integrality_tolerance <- max(1e-7, 10 * feasibility_tolerance)
  encoded_action <- as.integer(binary_decisions >= 0.5)
  affine_score <- as.vector(design %*% coefficients)
  predicted_action <- as.integer(affine_score >= -feasibility_tolerance)
  action_mismatch <- sum(predicted_action != encoded_action)

  constraint_value <- as.vector(constraint %*% primal)
  max_violation <- max(c(
    constraint_lower - constraint_value,
    constraint_value - constraint_upper,
    variable_lower - primal,
    primal - variable_upper,
    0
  ))
  objective_difference <- abs(mean(z * encoded_action) - solution$objective_value)
  audit_tolerance <- max(1e-7, 10 * feasibility_tolerance)
  if (!is.finite(integrality_error) || integrality_error > integrality_tolerance ||
      !is.finite(max_violation) || max_violation > audit_tolerance ||
      action_mismatch > 0L || !is.finite(objective_difference) ||
      objective_difference > audit_tolerance) {
    stop("The HiGHS affine rule failed its feasibility or decision audit. Try a larger `linear_margin` or choose another learner.",
         call. = FALSE)
  }

  mip_gap <- NA_real_
  if (!is.null(solution$info$mip_gap)) {
    mip_gap <- as.numeric(solution$info$mip_gap)
  }
  dual_bound <- NA_real_
  if (!is.null(solution$info$mip_dual_bound)) {
    dual_bound <- as.numeric(solution$info$mip_dual_bound)
  }
  optimal <- identical(tolower(solution$status_message), "optimal")
  certified <- optimal && is.finite(mip_gap) && mip_gap <= 1e-8
  requested_gap_met <- is.finite(mip_gap) && mip_gap <= control$linear_mip_gap + 1e-12

  optimum_sum <- NA_real_
  gap_sum <- NA_real_
  if (is.finite(dual_bound)) {
    optimum_sum <- 2 * n_clusters * dual_bound - sum(z)
    gap_sum <- 2 * n_clusters * abs(dual_bound - solution$objective_value)
  }
  diagnostics <- list(
    exact = certified,
    converged = optimal,
    certified_global_optimum = certified,
    certification_scope = "standardized coefficient box and negative margin",
    optimization = "audited HiGHS mixed integer affine optimization",
    optimum_sum = optimum_sum,
    optimization_gap_sum = gap_sum,
    solver_status = solution$status_message,
    solver_status_code = solution$status,
    mip_gap = mip_gap,
    requested_gap = control$linear_mip_gap,
    requested_gap_met = requested_gap_met,
    coefficient_bound = bound,
    margin = margin,
    decision_tolerance = feasibility_tolerance,
    max_constraint_violation = max_violation,
    max_integrality_error = integrality_error,
    action_mismatches = action_mismatch,
    objective_difference = objective_difference,
    time_limit = control$linear_time_limit
  )
  list(
    kind = "linear",
    coefficients = coefficients,
    scaling = scaling,
    diagnostics = diagnostics
  )
}

.cwtr_policy_linear_predict <- function(object, x) {
  design <- cbind(1, .cwtr_policy_scale(x, object$scaling))
  affine_score <- as.vector(design %*% object$coefficients)
  # Scores within the solver's feasibility tolerance count as numerical ties.
  affine_score[abs(affine_score) <= object$diagnostics$decision_tolerance] <- 0
  .cwtr_policy_sign(affine_score)
}
