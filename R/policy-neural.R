.cwtr_policy_with_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(code)
}

# One hidden ReLU layer followed by tanh keeps every candidate score bounded.
# All weights and biases receive the same quadratic penalty.
.cwtr_policy_neural_objective <- function(par, design, z, hidden, decay) {
  q <- ncol(design)
  split <- q * hidden
  weights <- matrix(par[seq_len(split)], nrow = q, ncol = hidden)
  output <- par[split + seq_len(hidden)]
  intercept <- par[length(par)]
  preactivation <- design %*% weights
  activation <- pmax(preactivation, 0)
  score <- tanh(as.vector(activation %*% output) + intercept)
  delta <- -z * (1 - score^2) / nrow(design)
  hidden_delta <- outer(delta, output) * (preactivation > 0)
  gradient <- c(as.vector(crossprod(design, hidden_delta)),
                as.vector(crossprod(activation, delta)), sum(delta)) + decay * par
  list(value = -mean(z * score) + decay * sum(par^2) / 2,
       gradient = gradient, score = score)
}

.cwtr_policy_neural_fit <- function(x, z, control) {
  scaling <- .cwtr_policy_scale_fit(x)
  design <- cbind(1, .cwtr_policy_scale(x, scaling))
  hidden <- control$neural_hidden
  q <- ncol(design)
  objective <- function(par) {
    .cwtr_policy_neural_objective(par, design, z, hidden, control$neural_decay)
  }
  starts <- .cwtr_policy_with_seed(control$seed, {
    lapply(seq_len(control$neural_restarts), function(index) {
      initial <- c(stats::rnorm(q * hidden, sd = 1 / sqrt(q)),
                   stats::rnorm(hidden, sd = 1 / sqrt(hidden)), 0)
      tryCatch(stats::optim(initial,
        fn = function(par) objective(par)$value,
        gr = function(par) objective(par)$gradient,
        method = "BFGS", control = list(maxit = control$neural_maxit,
          reltol = control$neural_reltol)),
        error = function(error) list(par = initial, value = Inf,
          convergence = 100L, counts = c("function" = 0, gradient = 0),
          message = conditionMessage(error)))
    })
  })
  values <- vapply(starts, function(fit) fit$value, numeric(1))
  if (!any(is.finite(values))) {
    stop("Neural optimization failed for every initialization. Rescale the features or increase regularization.",
         call. = FALSE)
  }
  selected <- which.min(values)
  best <- starts[[selected]]
  convergence <- vapply(starts, function(fit) as.integer(fit$convergence), integer(1))
  list(kind = "neural", scaling = scaling, parameters = best$par,
    hidden = hidden, diagnostics = list(exact = FALSE,
      converged = best$convergence == 0L, certified_global_optimum = FALSE,
      optimization = "BFGS with analytic derivatives and a bounded tanh output",
      optimum_sum = NA_real_, optimization_gap_sum = NA_real_,
      optimization_gap_known = FALSE, selected_restart = selected,
      convergence_code = best$convergence,
      restart_objectives = values, restart_convergence = convergence,
      restart_messages = vapply(starts, function(fit) {
        if (is.null(fit$message)) "" else fit$message
      }, character(1)),
      penalized_objective = best$value,
      penalty = control$neural_decay * sum(best$par^2) / 2,
      gradient_max_abs = max(abs(objective(best$par)$gradient)),
      hidden_units = hidden, parameter_count = length(best$par),
      decay = control$neural_decay, seed = control$seed))
}

.cwtr_policy_neural_predict <- function(object, x) {
  design <- cbind(1, .cwtr_policy_scale(x, object$scaling))
  q <- ncol(design)
  split <- q * object$hidden
  weights <- matrix(object$parameters[seq_len(split)], nrow = q,
                    ncol = object$hidden)
  output <- object$parameters[split + seq_len(object$hidden)]
  intercept <- object$parameters[length(object$parameters)]
  tanh(as.vector(pmax(design %*% weights, 0) %*% output) + intercept)
}
