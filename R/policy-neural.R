# Fit one hidden ReLU layer with a bounded tanh output. Several initializations
# help explore this nonconvex objective; the best penalized fit is retained.
.cwtr_policy_neural_fit <- function(x, z, control) {
  scaling <- .cwtr_policy_scale_fit(x)
  design <- cbind(1, .cwtr_policy_scale(x, scaling))
  hidden <- control$neural_hidden
  n_inputs <- ncol(design)
  objective <- function(parameters) {
    .cwtr_policy_neural_objective(parameters, design, z, hidden, control$neural_decay)
  }

  starts <- .cwtr_policy_with_seed(control$seed, {
    fits <- vector("list", control$neural_restarts)
    for (restart in seq_len(control$neural_restarts)) {
      initial <- c(
        stats::rnorm(n_inputs * hidden, sd = 1 / sqrt(n_inputs)),
        stats::rnorm(hidden, sd = 1 / sqrt(hidden)),
        0
      )
      fits[[restart]] <- tryCatch(
        stats::optim(
          initial,
          fn = function(parameters) objective(parameters)$value,
          gr = function(parameters) objective(parameters)$gradient,
          method = "BFGS",
          control = list(maxit = control$neural_maxit, reltol = control$neural_reltol)
        ),
        error = function(error) {
          list(
            par = initial,
            value = Inf,
            convergence = 100L,
            counts = c("function" = 0, gradient = 0),
            message = conditionMessage(error)
          )
        }
      )
    }
    fits
  })

  objective_values <- vapply(starts, function(fit) fit$value, numeric(1))
  if (!any(is.finite(objective_values))) {
    stop("Neural optimization failed for every initialization. Rescale the features or increase regularization.",
         call. = FALSE)
  }
  selected <- which.min(objective_values)
  best <- starts[[selected]]
  convergence <- vapply(starts, function(fit) as.integer(fit$convergence), integer(1))
  messages <- vapply(starts, function(fit) {
    if (is.null(fit$message)) "" else fit$message
  }, character(1))

  diagnostics <- list(
    exact = FALSE,
    converged = best$convergence == 0L,
    certified_global_optimum = FALSE,
    optimization = "BFGS with analytic derivatives and a bounded tanh output",
    optimum_sum = NA_real_,
    optimization_gap_sum = NA_real_,
    optimization_gap_known = FALSE,
    selected_restart = selected,
    convergence_code = best$convergence,
    restart_objectives = objective_values,
    restart_convergence = convergence,
    restart_messages = messages,
    penalized_objective = best$value,
    penalty = control$neural_decay * sum(best$par^2) / 2,
    gradient_max_abs = max(abs(objective(best$par)$gradient)),
    hidden_units = hidden,
    parameter_count = length(best$par),
    decay = control$neural_decay,
    seed = control$seed
  )
  list(
    kind = "neural",
    scaling = scaling,
    parameters = best$par,
    hidden = hidden,
    diagnostics = diagnostics
  )
}

# Parameters contain the hidden-layer weights (including biases), the output
# weights, and the output intercept, in that order. The first design column is
# one, so hidden-layer biases can be handled with the other input coefficients.
.cwtr_policy_neural_objective <- function(par, design, z, hidden, decay) {
  n_inputs <- ncol(design)
  n_hidden_parameters <- n_inputs * hidden
  hidden_weights <- matrix(par[seq_len(n_hidden_parameters)], nrow = n_inputs, ncol = hidden)
  output_weights <- par[n_hidden_parameters + seq_len(hidden)]
  output_intercept <- par[length(par)]

  # Forward calculation. Tanh keeps each candidate score inside [-1, 1],
  # so the varying part of its weighted hinge loss is -mean(z * score).
  hidden_input <- design %*% hidden_weights
  hidden_output <- pmax(hidden_input, 0)
  output_input <- as.vector(hidden_output %*% output_weights) + output_intercept
  score <- tanh(output_input)
  value <- -mean(z * score) + decay * sum(par^2) / 2

  # Differentiate backward through tanh and ReLU, then add the derivative of
  # the quadratic penalty on every weight and bias.
  output_derivative <- -z * (1 - score^2) / nrow(design)
  hidden_derivative <- outer(output_derivative, output_weights) * (hidden_input > 0)
  gradient <- c(
    as.vector(crossprod(design, hidden_derivative)),
    as.vector(crossprod(hidden_output, output_derivative)),
    sum(output_derivative)
  ) + decay * par
  list(value = value, gradient = gradient, score = score)
}

.cwtr_policy_neural_predict <- function(object, x) {
  design <- cbind(1, .cwtr_policy_scale(x, object$scaling))
  n_inputs <- ncol(design)
  n_hidden_parameters <- n_inputs * object$hidden
  hidden_weights <- matrix(
    object$parameters[seq_len(n_hidden_parameters)],
    nrow = n_inputs,
    ncol = object$hidden
  )
  output_weights <- object$parameters[n_hidden_parameters + seq_len(object$hidden)]
  output_intercept <- object$parameters[length(object$parameters)]
  hidden_output <- pmax(design %*% hidden_weights, 0)
  output_input <- as.vector(hidden_output %*% output_weights) + output_intercept
  tanh(output_input)
}

.cwtr_policy_with_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(code)
}
