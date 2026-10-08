test_that("control validates scientific and numerical ranges", {
  expect_s3_class(cwtr_control(), "cwtr_control")
  expect_equal(cwtr_control(max_cuts = Inf)$max_cuts, Inf)
  invalid <- list(tree_depth = 3, max_cuts = 0, min_leaf = 1.2,
    bandwidth = NA_real_, neural_hidden = 0, neural_restarts = 0,
    neural_decay = -1, neural_maxit = Inf, neural_reltol = 0,
    seed = -1, linear_time_limit = 0, linear_mip_gap = 2,
    linear_margin = 1e-9, linear_bound = 0)
  for (name in names(invalid)) {
    expect_error(do.call(cwtr_control, setNames(list(invalid[[name]]), name)), name)
  }
  expect_error(cwtr_control(bandwidth = 1 + 1i), "bandwidth")
  expect_error(cwtr_control(bandwidth = matrix(1)), "bandwidth")
  expect_error(cwtr_control(linear_margin = 2, linear_bound = 1), "must not exceed")
  expect_error(.cwtr_validate_control(list(made_up = 2)), "control")
  expect_equal(.cwtr_validate_control(list()), cwtr_control())
})

test_that("one-feature linear rules attain the exhaustive binary optimum", {
  x <- matrix(c(-2, -2, -1, 0, 1, 3), ncol = 1, dimnames = list(NULL, "x"))
  cuts <- c(-1.5, -0.5, 0.5, 2)
  candidates <- cbind(1, -1, vapply(cuts, function(cut) ifelse(x[, 1] >= cut, 1, -1),
                                  numeric(nrow(x))))
  candidates <- cbind(candidates, -candidates[, -(1:2), drop = FALSE])
  z_set <- list(c(2, -1, 3, -4, 1, -3), c(1, -1, -1, 1, -1, 1), rep(-1, 6))
  for (z in z_set) {
    fit <- .cwtr_fit_policy(x, z, "linear")
    expect_equal(sum(z * fit$training_action), max(as.vector(crossprod(z, candidates))))
    expect_equal(fit$diagnostics$training_objective, mean(z * fit$training_action))
    expect_true(fit$diagnostics$certified_global_optimum)
  }
  constant <- .cwtr_fit_policy(x, c(1, -1, 0, 0, 0, 0), "linear")
  expect_identical(constant$kind, "constant")
  expect_true(all(constant$training_action == 1))
})

test_that("threshold ties and adjacent floating-point features are coherent", {
  for (values in list(c(1, 1 + .Machine$double.eps), c(-1 - .Machine$double.eps, -1))) {
    x <- matrix(values, ncol = 1)
    for (z in list(c(-1, 1), c(1, -1))) {
      fit <- .cwtr_fit_policy(x, z, "linear")
      expect_equal(fit$training_action, z)
      expect_equal(.cwtr_predict_policy(fit, matrix(fit$threshold, ncol = 1)), 1)
    }
  }
})

test_that("tree search matches independent exhaustive enumeration", {
  x <- as.matrix(expand.grid(x1 = 0:2, x2 = 0:1))
  z <- c(2, -3, 1, -4, 5, -2)
  # Enumerate every available leaf action and each root/child partition.
  brute_force <- function(idx, depth, minimum) {
    answers <- c(sum(z[idx]), -sum(z[idx]))
    if (depth == 0) return(max(answers))
    for (j in seq_len(ncol(x))) {
      values <- sort(unique(x[idx, j]))
      if (length(values) < 2) next
      cuts <- (head(values, -1) + tail(values, -1)) / 2
      for (cut in cuts) {
        left <- idx[x[idx, j] <= cut]
        right <- idx[x[idx, j] > cut]
        if (min(length(left), length(right)) < minimum) next
        answers <- c(answers, brute_force(left, depth - 1, minimum) +
                       brute_force(right, depth - 1, minimum))
      }
    }
    max(answers)
  }
  for (depth in 0:2) for (minimum in 1:2) {
    fit <- .cwtr_fit_policy(x, z, "tree", cwtr_control(tree_depth = depth,
      min_leaf = minimum, max_cuts = Inf))
    expect_equal(sum(z * fit$training_action), brute_force(seq_along(z), depth, minimum))
    expect_equal(.cwtr_predict_policy(fit, x), fit$training_action)
    expect_true(length(fit$tree_text) > 0)
  }
})

test_that("kernel fit attains the RKHS bound and preserves hinge identity", {
  x <- cbind(x1 = c(-2, -1, 0, 2), x2 = c(0, 1, -1, 1))
  z <- c(-2, 1, -1, 3)
  fit <- .cwtr_fit_policy(x, z, "kernel")
  centers <- fit$centers
  d <- as.matrix(stats::dist(centers))^2
  kernel <- exp(-d / (2 * fit$width^2))
  optimum <- sqrt(as.numeric(crossprod(z, kernel %*% z)))
  expect_equal(sum(z * fit$training_score), optimum, tolerance = 1e-10)
  expect_equal(fit$diagnostics$rkhs_norm_squared, 1, tolerance = 1e-10)
  hinge <- mean(abs(z) * pmax(0, 1 - sign(z) * fit$training_score))
  expect_equal(fit$diagnostics$weighted_hinge_loss, hinge)
  grid <- as.matrix(expand.grid(x1 = seq(-8, 8, length.out = 30),
                               x2 = seq(-8, 8, length.out = 30)))
  expect_lte(max(abs(.cwtr_predict_policy(fit, grid, "score"))), 1 + 1e-10)
  expect_equal(.cwtr_predict_policy(fit, grid[, 2:1]), .cwtr_predict_policy(fit, grid))
  rescaled <- .cwtr_fit_policy(x, 7 * z, "kernel")
  expect_equal(rescaled$training_score, fit$training_score)
  expect_equal(rescaled$diagnostics$training_objective, 7 * fit$diagnostics$training_objective)
})

test_that("zero kernel means and zero signed scores choose positive ties", {
  x <- matrix(1, nrow = 4, ncol = 2)
  kernel <- .cwtr_fit_policy(x, c(-1, 1, -1, 1), "kernel")
  expect_equal(kernel$training_score, rep(0, 4))
  expect_equal(kernel$training_action, rep(1, 4))
  for (learner in c("tree", "kernel", "linear", "neural")) {
    fit <- .cwtr_fit_policy(x, rep(0, 4), learner)
    expect_equal(fit$training_action, rep(1, 4))
    expect_equal(fit$diagnostics$weighted_hinge_loss, 0)
  }
})

test_that("neural analytic gradient agrees with finite differences", {
  design <- cbind(1, c(-1.5, -0.5, 0.5, 1.5), c(0, 1, -1, 0.5))
  hidden <- 2L
  par <- c(0.3, -0.2, 0.6, -0.5, 0.7, -0.1, 0.4, -0.3, 0.2)
  z <- c(-2, 1, -1, 3)
  objective <- function(p) .cwtr_policy_neural_objective(p, design, z, hidden, 0.03)
  step <- 1e-6
  numerical <- vapply(seq_along(par), function(j) {
    plus <- minus <- par
    plus[j] <- plus[j] + step
    minus[j] <- minus[j] - step
    (objective(plus)$value - objective(minus)$value) / (2 * step)
  }, numeric(1))
  expect_equal(objective(par)$gradient, numerical, tolerance = 1e-6)
})

test_that("neural fitting is bounded, reproducible, and preserves caller RNG", {
  x <- cbind(x1 = seq(-2, 2, length.out = 12), x2 = rep(c(-1, 1), 6))
  z <- ifelse(x[, 1] > 0, 2, -1)
  control <- cwtr_control(neural_hidden = 3, neural_restarts = 2,
                          neural_maxit = 100, seed = 8)
  set.seed(99)
  before <- .Random.seed
  fit <- .cwtr_fit_policy(x, z, "neural", control)
  expect_identical(.Random.seed, before)
  again <- .cwtr_fit_policy(x, 5 * z, "neural", control)
  expect_equal(fit$parameters, again$parameters, tolerance = 1e-10)
  expect_true(all(abs(fit$training_score) <= 1))
  expect_false(fit$diagnostics$certified_global_optimum)
  expect_true(is.na(fit$diagnostics$optimization_gap))
  expect_equal(fit$diagnostics$penalized_objective,
               -fit$diagnostics$normalized_objective + fit$diagnostics$penalty)
})

test_that("affine mixed integer fits pass feasibility and decision audits", {
  skip_if_not_installed("highs")
  x <- as.matrix(expand.grid(x1 = c(-1, 1), x2 = c(-1, 1)))
  z <- c(1, -2, -3, 4)
  fit <- .cwtr_fit_policy(x, z, "linear")
  # XOR labels require at least one error under an affine separator.
  expect_equal(sum(z * fit$training_action), sum(abs(z)) - 2 * min(abs(z)))
  expect_true(fit$diagnostics$certified_global_optimum)
  expect_equal(fit$diagnostics$action_mismatches, 0)
  expect_lte(fit$diagnostics$max_constraint_violation, 1e-7)
  expect_equal(.cwtr_predict_policy(fit, x), fit$training_action)
})

test_that("prediction rejects incompatible features and accepts zero rows", {
  x <- cbind(a = 1:4, b = 4:1)
  for (learner in c("tree", "kernel", "neural")) {
    fit <- .cwtr_fit_policy(x, c(-1, -1, 1, 1), learner,
      cwtr_control(min_leaf = 1, neural_restarts = 1, neural_maxit = 50))
    expect_length(.cwtr_predict_policy(fit, x[FALSE, , drop = FALSE]), 0)
    expect_error(.cwtr_predict_policy(fit, cbind(a = 1, wrong = 2)), "names differ")
    expect_error(.cwtr_predict_policy(fit, cbind(a = NA, b = 2)), "finite numeric")
  }
})
