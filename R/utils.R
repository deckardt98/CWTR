.cwtr_stop <- function(...) stop(..., call. = FALSE)

.cwtr_numeric <- function(x, n, name, scalar = FALSE) {
  if (!is.numeric(x) || is.complex(x) || is.factor(x) || any(!is.finite(x)) ||
      !(length(x) == n || (scalar && length(x) == 1L)))
    .cwtr_stop("`", name, "` must contain ", n, " finite numeric values",
               if (scalar) " or one common value" else "", ".")
  rep_len(as.numeric(x), n)
}

.cwtr_column <- function(data, name, argument) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
      !name %in% names(data))
    .cwtr_stop("`", argument, "` must name a column in `data`.")
  data[[name]]
}

.cwtr_input <- function(x, data, name, scalar = FALSE) {
  if (is.character(x) && length(x) == 1L) x <- .cwtr_column(data, x, name)
  .cwtr_numeric(x, nrow(data), name, scalar)
}

.cwtr_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv))
  set.seed(seed)
  force(code)
}

.cwtr_treatment <- function(a, positive = NULL, map = NULL) {
  if (!length(a) || anyNA(a)) .cwtr_stop("Treatment cannot be empty or missing.")
  if (!is.null(map)) {
    if (any(!as.character(a) %in% as.character(c(map$negative, map$positive))))
      .cwtr_stop("Treatment levels differ from the fitted rule's treatment coding.")
    return(list(action = ifelse(as.character(a) == as.character(map$positive), 1, -1), map = map))
  }
  if (is.logical(a)) {
    pos <- TRUE; neg <- FALSE; kind <- "logical"
  } else if (is.numeric(a) && !is.factor(a)) {
    v <- sort(unique(a))
    if (identical(as.numeric(v), c(0, 1))) { pos <- 1; neg <- 0
    } else if (identical(as.numeric(v), c(-1, 1))) { pos <- 1; neg <- -1
    } else .cwtr_stop("Numeric treatment must contain both 0 and 1, or both -1 and 1.")
    kind <- "numeric"
  } else if (is.factor(a) || is.character(a)) {
    lev <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
    if (length(lev) != 2L) .cwtr_stop("Treatment must have exactly two observed levels.")
    pos <- if (is.null(positive)) lev[2L] else as.character(positive)
    if (length(pos) != 1L || is.na(pos) || !pos %in% lev)
      .cwtr_stop("`positive` must name one observed treatment level.")
    neg <- setdiff(lev, pos); kind <- if (is.factor(a)) "factor" else "character"
  } else .cwtr_stop("Treatment must be binary numeric, logical, factor, or character.")
  if (length(unique(a)) != 2L) .cwtr_stop("Both treatment arms must be observed.")
  if (!is.null(positive) && !identical(as.character(pos), as.character(positive)))
    .cwtr_stop("For numeric/logical treatment, the positive arm is 1/TRUE.")
  list(action = ifelse(a == pos, 1, -1),
       map = list(positive = pos, negative = neg, kind = kind))
}

.cwtr_decode <- function(action, map) {
  value <- ifelse(action == 1, map$positive, map$negative)
  if (map$kind == "factor") factor(value, levels = c(map$negative, map$positive)) else value
}

.cwtr_weights <- function(data, target, size, weights) {
  target <- match.arg(target, c("cluster", "individual"))
  if (!is.null(weights)) {
    if (target != "cluster") .cwtr_stop("Use either `target = 'individual'` or custom `weights`.")
    w <- .cwtr_input(weights, data, "weights", TRUE)
    label <- "custom"
  } else if (target == "individual") {
    if (is.null(size)) .cwtr_stop("Set `size` to the cluster-size column for the individual target.")
    w <- .cwtr_input(size, data, "size")
    if (any(w < 1 | w != floor(w))) .cwtr_stop("Cluster sizes must be positive integers.")
    label <- target
  } else { w <- rep(1, nrow(data)); label <- target }
  if (any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0)
    .cwtr_stop("Weights must be nonnegative with a finite positive total.")
  list(w = w, target = label)
}

.cwtr_design <- function(formula, data, forbidden = character(), response = TRUE,
                         exclude_dot = character()) {
  if (!inherits(formula, "formula") || length(formula) != if (response) 3L else 2L)
    .cwtr_stop(if (response) "Use an outcome ~ baseline covariates formula." else
      "`nuisance_formula` must be one-sided, for example ~ x1 + x2.")
  if (response && length(intersect(all.vars(formula[[2L]]), all.vars(formula[[3L]]))))
    .cwtr_stop("The outcome cannot appear among the policy predictors. Use baseline covariates only.")
  used <- intersect(all.vars(formula), forbidden)
  if (length(used)) .cwtr_stop("Exclude treatment and identifiers from the formula: ", paste(used, collapse = ", "), ".")
  removed <- union(forbidden, setdiff(exclude_dot, all.vars(formula)))
  frame_data <- data[, setdiff(names(data), removed), drop = FALSE]
  frame <- stats::model.frame(formula, data = frame_data, na.action = stats::na.fail,
                             drop.unused.levels = FALSE)
  terms <- stats::terms(frame)
  rhs <- stats::delete.response(terms)
  mm <- stats::model.matrix(rhs, frame)
  contrasts <- attr(mm, "contrasts")
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  # A constant column allows intercept-only policies through all engines.
  if (!ncol(mm)) mm <- matrix(0, nrow(frame), 1L, dimnames = list(NULL, ".constant"))
  if (any(!is.finite(mm))) .cwtr_stop("Baseline covariates must be finite and complete.")
  list(x = mm, y = if (response) stats::model.response(frame) else NULL,
       blueprint = list(terms = rhs, xlevels = stats::.getXlevels(rhs, frame),
                        contrasts = contrasts, columns = colnames(mm)))
}

.cwtr_new_design <- function(data, blueprint) {
  if (!is.data.frame(data) || anyDuplicated(names(data)))
    .cwtr_stop("Prediction data must be a data frame with unique column names.")
  frame <- stats::model.frame(blueprint$terms, data = data,
    na.action = stats::na.fail, xlev = blueprint$xlevels)
  mm <- stats::model.matrix(blueprint$terms, frame, contrasts.arg = blueprint$contrasts)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if (!ncol(mm)) mm <- matrix(0, nrow(frame), 1L, dimnames = list(NULL, ".constant"))
  if (!setequal(colnames(mm), blueprint$columns) || any(!is.finite(mm)))
    .cwtr_stop("New baseline covariates must match the fitted rule and be finite.")
  mm[, blueprint$columns, drop = FALSE]
}
