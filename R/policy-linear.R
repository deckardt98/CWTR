# Affine MILP construction and integrity audit adapted from odrlITR.
# Copyright (c) 2026 Jiaqi Tong. Reused under the MIT license.
.cwtr_policy_linear_fit <- function(x, z, control) {
  if (!requireNamespace("highs", quietly = TRUE)) {
    stop("Install the optional package `highs` to use learner = 'linear' with multiple features. A one-feature linear rule needs no solver.",
         call. = FALSE)
  }
  scaling <- .cwtr_policy_scale_fit(x)
  design <- cbind(`(Intercept)` = 1, .cwtr_policy_scale(x, scaling))
  n <- nrow(design)
  q <- ncol(design)
  bound <- control$linear_bound
  margin <- control$linear_margin
  feasibility_tolerance <- min(1e-8, margin / 100)
  row_bound <- bound * rowSums(abs(design))
  constraint <- rbind(cbind(design, -diag(row_bound, nrow = n)),
                      cbind(design, -diag(row_bound + margin, nrow = n)))
  lhs <- c(-row_bound, rep(-Inf, n))
  rhs <- c(rep(Inf, n), rep(-margin, n))
  lower <- c(rep(-bound, q), rep(0, n))
  upper <- c(rep(bound, q), rep(1, n))
  solution <- highs::highs_solve(L = c(rep(0, q), z / n),
    lower = lower, upper = upper, A = constraint, lhs = lhs, rhs = rhs,
    types = c(rep("C", q), rep("I", n)), maximum = TRUE,
    control = highs::highs_control(threads = 1L,
      time_limit = control$linear_time_limit,
      mip_rel_gap = control$linear_mip_gap,
      mip_abs_gap = 0, mip_feasibility_tolerance = feasibility_tolerance,
      output_flag = FALSE, log_to_console = FALSE))
  primal <- solution$primal_solution
  if (length(primal) != q + n || any(!is.finite(primal)) ||
      !isTRUE(solution$solver_msg$value_valid)) {
    stop("HiGHS returned no finite feasible affine rule (", solution$status_message,
         "). Increase `linear_time_limit` or choose another learner.", call. = FALSE)
  }
  beta <- as.numeric(primal[seq_len(q)])
  names(beta) <- colnames(design)
  binary_primal <- primal[q + seq_len(n)]
  integrality_error <- max(pmin(abs(binary_primal), abs(binary_primal - 1)))
  integrality_tolerance <- max(1e-7, 10 * feasibility_tolerance)
  encoded_action <- as.integer(binary_primal >= 0.5)
  affine <- as.vector(design %*% beta)
  action_binary <- as.integer(affine >= -feasibility_tolerance)
  constraint_value <- as.vector(constraint %*% primal)
  max_violation <- max(c(lhs - constraint_value, constraint_value - rhs,
                          lower - primal, primal - upper, 0))
  action_mismatch <- sum(action_binary != encoded_action)
  objective_difference <- abs(mean(z * encoded_action) - solution$objective_value)
  audit_tolerance <- max(1e-7, 10 * feasibility_tolerance)
  if (!is.finite(integrality_error) || integrality_error > integrality_tolerance ||
      !is.finite(max_violation) || max_violation > audit_tolerance ||
      action_mismatch > 0L || !is.finite(objective_difference) ||
      objective_difference > audit_tolerance) {
    stop("The HiGHS affine rule failed its feasibility or decision audit. Try a larger `linear_margin` or choose another learner.",
         call. = FALSE)
  }
  mip_gap <- if (is.null(solution$info$mip_gap)) NA_real_ else as.numeric(solution$info$mip_gap)
  dual_bound <- if (is.null(solution$info$mip_dual_bound)) NA_real_ else
    as.numeric(solution$info$mip_dual_bound)
  optimal <- identical(tolower(solution$status_message), "optimal")
  certified <- optimal && is.finite(mip_gap) && mip_gap <= 1e-8
  gap_sum <- if (is.finite(dual_bound))
    2 * n * abs(dual_bound - solution$objective_value) else NA_real_
  list(kind = "linear", coefficients = beta, scaling = scaling,
    diagnostics = list(exact = certified, converged = optimal,
      certified_global_optimum = certified,
      certification_scope = "standardized coefficient box and negative margin",
      optimization = "audited HiGHS mixed integer affine optimization",
      optimum_sum = if (is.finite(dual_bound)) 2 * n * dual_bound - sum(z) else NA_real_,
      optimization_gap_sum = gap_sum, solver_status = solution$status_message,
      solver_status_code = solution$status, mip_gap = mip_gap,
      requested_gap = control$linear_mip_gap,
      requested_gap_met = is.finite(mip_gap) && mip_gap <= control$linear_mip_gap + 1e-12,
      coefficient_bound = bound, margin = margin,
      decision_tolerance = feasibility_tolerance,
      max_constraint_violation = max_violation,
      max_integrality_error = integrality_error,
      action_mismatches = action_mismatch,
      objective_difference = objective_difference,
      time_limit = control$linear_time_limit))
}

.cwtr_policy_linear_predict <- function(object, x) {
  design <- cbind(1, .cwtr_policy_scale(x, object$scaling))
  affine <- as.vector(design %*% object$coefficients)
  # Scores within the solver's feasibility tolerance count as numerical ties.
  affine[abs(affine) <= object$diagnostics$decision_tolerance] <- 0
  .cwtr_policy_sign(affine)
}
