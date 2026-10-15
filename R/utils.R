# Small helpers shared by data preparation, fitting, and evaluation.
# These keep input handling out of the statistical calculations.

.cwtr_stop <- function(...) {
  stop(..., call. = FALSE)
}

# Accept one number per cluster, or a common number when scalar = TRUE.
.cwtr_numeric <- function(x, n, name, scalar = FALSE) {
  correct_length <- length(x) == n || (scalar && length(x) == 1L)
  if (!is.numeric(x) || is.complex(x) || is.factor(x) ||
      any(!is.finite(x)) || !correct_length) {
    .cwtr_stop(
      "`", name, "` must contain ", n, " finite numeric values",
      if (scalar) " or one common value" else "", "."
    )
  }
  rep_len(as.numeric(x), n)
}

.cwtr_column <- function(data, name, argument) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
      !name %in% names(data)) {
    .cwtr_stop("`", argument, "` must name a column in `data`.")
  }
  data[[name]]
}

# Weights and known probabilities can be supplied directly or by column name.
.cwtr_input <- function(x, data, name, scalar = FALSE) {
  if (is.character(x) && length(x) == 1L) {
    x <- .cwtr_column(data, x, name)
  }
  .cwtr_numeric(x, nrow(data), name, scalar)
}

# A reproducible fit should not change the caller's next random draw.
.cwtr_seed <- function(seed, code) {
  if (is.null(seed)) {
    return(force(code))
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })

  set.seed(seed)
  force(code)
}

# All score formulas use -1/+1 internally. Retain a map so recommendations
# can be returned in the user's original numeric, logical, or named labels.
.cwtr_treatment <- function(a, positive = NULL, map = NULL) {
  if (!length(a) || anyNA(a)) {
    .cwtr_stop("Treatment cannot be empty or missing.")
  }

  # Evaluation must reuse the coding from training, even if one arm is absent.
  if (!is.null(map)) {
    observed_labels <- as.character(a)
    allowed_labels <- as.character(c(map$negative, map$positive))
    if (any(!observed_labels %in% allowed_labels)) {
      .cwtr_stop("Treatment levels differ from the fitted rule's treatment coding.")
    }
    action <- ifelse(observed_labels == as.character(map$positive), 1, -1)
    return(list(action = action, map = map))
  }

  if (is.logical(a)) {
    positive_label <- TRUE
    negative_label <- FALSE
    kind <- "logical"
  } else if (is.numeric(a) && !is.factor(a)) {
    observed_values <- as.numeric(sort(unique(a)))
    if (identical(observed_values, c(0, 1))) {
      positive_label <- 1
      negative_label <- 0
    } else if (identical(observed_values, c(-1, 1))) {
      positive_label <- 1
      negative_label <- -1
    } else {
      .cwtr_stop("Numeric treatment must contain both 0 and 1, or both -1 and 1.")
    }
    kind <- "numeric"
  } else if (is.factor(a) || is.character(a)) {
    if (is.factor(a)) {
      treatment_levels <- levels(droplevels(a))
      kind <- "factor"
    } else {
      treatment_levels <- sort(unique(a))
      kind <- "character"
    }
    if (length(treatment_levels) != 2L) {
      .cwtr_stop("Treatment must have exactly two observed levels.")
    }

    positive_label <- treatment_levels[2L]
    if (!is.null(positive)) {
      positive_label <- as.character(positive)
    }
    if (length(positive_label) != 1L || is.na(positive_label) ||
        !positive_label %in% treatment_levels) {
      .cwtr_stop("`positive` must name one observed treatment level.")
    }
    negative_label <- setdiff(treatment_levels, positive_label)
  } else {
    .cwtr_stop("Treatment must be binary numeric, logical, factor, or character.")
  }

  if (length(unique(a)) != 2L) {
    .cwtr_stop("Both treatment arms must be observed.")
  }
  if (!is.null(positive) &&
      !identical(as.character(positive_label), as.character(positive))) {
    .cwtr_stop("For numeric/logical treatment, the positive arm is 1/TRUE.")
  }

  action <- ifelse(a == positive_label, 1, -1)
  treatment_map <- list(
    positive = positive_label,
    negative = negative_label,
    kind = kind
  )
  list(action = action, map = treatment_map)
}

.cwtr_decode <- function(action, map) {
  treatment <- ifelse(action == 1, map$positive, map$negative)
  if (map$kind == "factor") {
    treatment <- factor(treatment, levels = c(map$negative, map$positive))
  }
  treatment
}

# Population weights act on cluster mean outcomes. Equal cluster weights
# target a typical cluster; cluster-size weights target a typical member.
.cwtr_weights <- function(data, target, size, weights) {
  target <- match.arg(target, c("cluster", "individual"))
  if (!is.null(weights)) {
    if (target != "cluster") {
      .cwtr_stop("Use either `target = 'individual'` or custom `weights`.")
    }
    population_weights <- .cwtr_input(weights, data, "weights", scalar = TRUE)
    target_label <- "custom"
  } else if (target == "individual") {
    if (is.null(size)) {
      .cwtr_stop("Set `size` to the cluster-size column for the individual target.")
    }
    population_weights <- .cwtr_input(size, data, "size")
    if (any(population_weights < 1 | population_weights != floor(population_weights))) {
      .cwtr_stop("Cluster sizes must be positive integers.")
    }
    target_label <- target
  } else {
    population_weights <- rep(1, nrow(data))
    target_label <- target
  }

  total_weight <- sum(population_weights)
  if (any(population_weights < 0) || !is.finite(total_weight) || total_weight <= 0) {
    .cwtr_stop("Weights must be nonnegative with a finite positive total.")
  }
  list(w = population_weights, target = target_label)
}

# Encode a formula once and save its terms, factor levels, and column order.
# The saved 'blueprint' applies the same encoding to new cluster profiles.
.cwtr_design <- function(formula, data, forbidden = character(), response = TRUE,
                         exclude_dot = character()) {
  expected_length <- if (response) 3L else 2L
  if (!inherits(formula, "formula") || length(formula) != expected_length) {
    if (response) {
      .cwtr_stop("Use an outcome ~ baseline covariates formula.")
    } else {
      .cwtr_stop("`nuisance_formula` must be one-sided, for example ~ x1 + x2.")
    }
  }
  if (response) {
    outcome_variables <- all.vars(formula[[2L]])
    predictor_variables <- all.vars(formula[[3L]])
    if (length(intersect(outcome_variables, predictor_variables))) {
      .cwtr_stop("The outcome cannot appear among the policy predictors. Use baseline covariates only.")
    }
  }
  forbidden_variables <- intersect(all.vars(formula), forbidden)
  if (length(forbidden_variables)) {
    .cwtr_stop(
      "Exclude treatment and identifiers from the formula: ",
      paste(forbidden_variables, collapse = ", "), "."
    )
  }

  removed_columns <- union(forbidden, setdiff(exclude_dot, all.vars(formula)))
  formula_data <- data[, setdiff(names(data), removed_columns), drop = FALSE]
  model_frame <- stats::model.frame(
    formula, data = formula_data,
    na.action = stats::na.fail, drop.unused.levels = FALSE
  )
  predictor_terms <- stats::delete.response(stats::terms(model_frame))
  features <- stats::model.matrix(predictor_terms, model_frame)
  contrasts <- attr(features, "contrasts")
  features <- features[, colnames(features) != "(Intercept)", drop = FALSE]

  # An intercept-only formula gives a constant feature to every policy engine.
  if (!ncol(features)) {
    features <- matrix(0, nrow(model_frame), 1L, dimnames = list(NULL, ".constant"))
  }
  if (any(!is.finite(features))) {
    .cwtr_stop("Baseline covariates must be finite and complete.")
  }

  outcome <- NULL
  if (response) {
    outcome <- stats::model.response(model_frame)
  }
  blueprint <- list(
    terms = predictor_terms,
    xlevels = stats::.getXlevels(predictor_terms, model_frame),
    contrasts = contrasts,
    columns = colnames(features)
  )
  list(x = features, y = outcome, blueprint = blueprint)
}

.cwtr_new_design <- function(data, blueprint) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    .cwtr_stop("Prediction data must be a data frame with unique column names.")
  }
  model_frame <- stats::model.frame(
    blueprint$terms, data = data,
    na.action = stats::na.fail, xlev = blueprint$xlevels
  )
  features <- stats::model.matrix(
    blueprint$terms, model_frame, contrasts.arg = blueprint$contrasts
  )
  features <- features[, colnames(features) != "(Intercept)", drop = FALSE]
  if (!ncol(features)) {
    features <- matrix(0, nrow(model_frame), 1L, dimnames = list(NULL, ".constant"))
  }
  if (!setequal(colnames(features), blueprint$columns) || any(!is.finite(features))) {
    .cwtr_stop("New baseline covariates must match the fitted rule and be finite.")
  }
  features[, blueprint$columns, drop = FALSE]
}
