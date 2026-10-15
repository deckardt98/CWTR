#' Choose how the treatment rule is fitted
#'
#' Set the complexity and computational budget of a policy learner. The same
#' controls apply to IPW, ODRL, and AIPW because all three methods pass a signed
#' cluster score to the chosen policy learner. Start with the defaults and change
#' the settings for the learner you use. For example, `tree_depth = 1` gives a
#' rule with at most one split, and a smaller `bandwidth` makes a kernel rule
#' respond to more local differences between cluster profiles.
#'
#' @param tree_depth Maximum number of splits along a tree path, from zero to
#'   two. Zero fits a constant rule, one allows a single split, and two allows
#'   a root split followed by a split in either child.
#' @param max_cuts Maximum candidate cut points per feature at each tree node.
#'   Use `Inf` to consider every distinct training split. A finite cap selects
#'   approximately equally spaced candidates among the admissible cuts.
#' @param min_leaf Minimum number of training clusters in each child of a tree
#'   split. A sample smaller than this value still admits a constant rule.
#' @param bandwidth Positive multiplier of the median positive pairwise
#'   Euclidean distance for the Gaussian kernel. Features are standardized
#'   using the training means and root mean squared deviations. A reference
#'   distance of one is used when all training feature vectors coincide.
#' @param neural_hidden Number of units in one hidden ReLU layer. A tanh output
#'   constrains the fitted score to `[-1, 1]` throughout optimization.
#' @param neural_restarts Number of random initializations. The fit with the
#'   smallest penalized objective is retained.
#' @param neural_decay Nonnegative coefficient of one half the sum of squared
#'   neural weights and biases. The signed cluster scores are divided by their
#'   mean absolute value before this penalty is applied.
#' @param neural_maxit Maximum BFGS iterations for each neural initialization.
#' @param neural_reltol Positive relative convergence tolerance for BFGS.
#' @param seed Integer random seed used by stochastic fitting. Fitting restores
#'   the caller's random number state afterward.
#' @param linear_time_limit Positive time limit in seconds for the optional
#'   HiGHS affine learner with more than one feature.
#' @param linear_mip_gap Requested relative mixed integer optimization gap in
#'   `[0, 1]`. A feasible rule is retained when the time limit is reached, and
#'   its achieved gap and certification status are recorded.
#' @param linear_margin Positive separation required for negative affine
#'   scores in the mixed integer formulation. Must be at least `1e-6` and no
#'   larger than `linear_bound`.
#' @param linear_bound Positive absolute bound on every standardized affine
#'   coefficient, including the intercept. Solver certification applies to
#'   this coefficient box and the specified negative margin.
#'
#' @details
#' Trees optimize the empirical binary decision criterion exactly within the
#' specified candidate cuts and maximum depth. With one feature, the linear
#' learner enumerates every training threshold in both directions and both
#' constant decisions. With multiple features it uses the optional package
#' \pkg{highs} and audits the returned affine rule.
#'
#' The kernel learner maximizes the empirical signed score over the unit ball
#' of a Gaussian reproducing kernel Hilbert space. Its score is globally bounded
#' by one. Bounded hinge fitting favors scores with the same sign as the cluster
#' score, with more weight on clusters whose scores have larger magnitudes.
#' Neural fitting uses this objective with a quadratic penalty on its parameters.
#' Neural convergence describes a local numerical solution; its global
#' optimization gap is unknown. Controls specify a single configuration, so
#' choosing them from data requires separate validation data or nested fitting.
#'
#' @return A validated list of class `cwtr_control`.
#' @examples
#' # Start with the defaults, or choose a simpler tree.
#' cwtr_control()
#' cwtr_control(tree_depth = 1, min_leaf = 10)
#'
#' # Change settings only for the learner you plan to use.
#' cwtr_control(bandwidth = 0.5)
#' cwtr_control(neural_hidden = 12, neural_restarts = 5, seed = 2026)
#' @export
cwtr_control <- function(tree_depth = 2L, max_cuts = 20L, min_leaf = 5L,
                         bandwidth = 1, neural_hidden = 8L,
                         neural_restarts = 3L, neural_decay = 0.01,
                         neural_maxit = 500L, neural_reltol = 1e-8,
                         seed = 1L, linear_time_limit = 60,
                         linear_mip_gap = 0, linear_margin = 1e-4,
                         linear_bound = 100) {
  check_number <- function(x, name, lower = 0, upper = Inf, integer = FALSE,
                           open = FALSE, infinite = FALSE) {
    valid <- is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
      length(x) == 1L && !is.na(x)
    if (valid) {
      valid <- is.finite(x) || (infinite && identical(x, Inf))
    }
    if (valid) {
      above_lower <- if (open) x > lower else x >= lower
      valid <- above_lower && x <= upper
    }
    if (valid && integer && is.finite(x)) {
      valid <- x <= .Machine$integer.max && x == floor(x)
    }
    if (!valid) {
      stop("Invalid `", name, "`. See ?cwtr_control for its allowed values.", call. = FALSE)
    }
  }

  check_number(tree_depth, "tree_depth", 0, 2, integer = TRUE)
  check_number(max_cuts, "max_cuts", 1, integer = TRUE, infinite = TRUE)
  check_number(min_leaf, "min_leaf", 1, integer = TRUE)
  check_number(bandwidth, "bandwidth", open = TRUE)

  check_number(neural_hidden, "neural_hidden", 1, integer = TRUE)
  check_number(neural_restarts, "neural_restarts", 1, integer = TRUE)
  check_number(neural_decay, "neural_decay")
  check_number(neural_maxit, "neural_maxit", 1, integer = TRUE)
  check_number(neural_reltol, "neural_reltol", open = TRUE)
  check_number(seed, "seed", 0, .Machine$integer.max, integer = TRUE)

  check_number(linear_time_limit, "linear_time_limit", open = TRUE)
  check_number(linear_mip_gap, "linear_mip_gap", 0, 1)
  check_number(linear_margin, "linear_margin", 1e-6)
  check_number(linear_bound, "linear_bound", open = TRUE)
  if (linear_margin > linear_bound) {
    stop("`linear_margin` must not exceed `linear_bound`.", call. = FALSE)
  }

  settings <- list(
    tree_depth = as.integer(tree_depth),
    max_cuts = max_cuts,
    min_leaf = as.integer(min_leaf),
    bandwidth = bandwidth,
    neural_hidden = as.integer(neural_hidden),
    neural_restarts = as.integer(neural_restarts),
    neural_decay = neural_decay,
    neural_maxit = as.integer(neural_maxit),
    neural_reltol = neural_reltol,
    seed = as.integer(seed),
    linear_time_limit = linear_time_limit,
    linear_mip_gap = linear_mip_gap,
    linear_margin = linear_margin,
    linear_bound = linear_bound
  )
  structure(settings, class = "cwtr_control")
}

.cwtr_validate_control <- function(control) {
  allowed_names <- names(formals(cwtr_control))
  if (!is.list(control) || (length(control) && is.null(names(control))) ||
      anyNA(names(control)) || any(!nzchar(names(control))) ||
      anyDuplicated(names(control)) || any(!names(control) %in% allowed_names)) {
    stop("`control` must be a cwtr_control object or a named list of its settings.",
         call. = FALSE)
  }
  # Calling the constructor also fills defaults for a partial settings list.
  do.call(cwtr_control, unclass(control))
}
