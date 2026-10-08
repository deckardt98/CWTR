#' Supply external nuisance predictions
#'
#' Predictions must have one entry per cluster in exactly the order used
#' by [cwtr()]. Estimate them without using the outcomes or treatments in
#' their held-out clusters. Known functions from a simulation may also be
#' supplied. All outcome predictions use the original outcome scale,
#' including when `maximize = FALSE`.
#'
#' @param pi Probability of the positive treatment, strictly between 0 and 1.
#' @param m Marginal mean cluster outcome given baseline covariates, for ODRL.
#' @param mu1,mu0 Mean cluster outcome under the positive and negative
#'   treatments, respectively, for AIPW.
#' @param fold_id Optional identifiers of the folds used to obtain predictions.
#' @param out_of_fold Set to `TRUE` when predictions were fitted without their
#'   evaluation clusters, or are known functions. This records the user's
#'   declaration; the package cannot verify how external models were trained.
#' @return A `cwtr_nuisance` list. Unspecified components are estimated by
#'   [cwtr()] only when required by the selected method.
#' @export
#' @examples
#' dat <- cwtr_simulate(40, seed = 1)$clusters
#' known <- cwtr_nuisance(pi = dat$pi, m = dat$m, out_of_fold = TRUE)
#' fit <- cwtr(outcome ~ x1 + x2, dat, nuisance = known)
cwtr_nuisance <- function(pi = NULL, m = NULL, mu1 = NULL, mu0 = NULL,
                          fold_id = NULL, out_of_fold = FALSE) {
  if (!is.logical(out_of_fold) || length(out_of_fold) != 1L || is.na(out_of_fold))
    .cwtr_stop("`out_of_fold` must be TRUE or FALSE.")
  components <- list(pi = pi, m = m, mu1 = mu1, mu0 = mu0)
  for (nm in names(components)) {
    x <- components[[nm]]
    if (!is.null(x) && (!is.numeric(x) || is.complex(x) || !length(x) || any(!is.finite(x))))
      .cwtr_stop("`", nm, "` must contain finite numeric predictions.")
  }
  if (!is.null(pi) && any(pi <= 0 | pi >= 1)) .cwtr_stop("`pi` must lie strictly between 0 and 1.")
  if (!is.null(fold_id) && (anyNA(fold_id) || !is.atomic(fold_id)))
    .cwtr_stop("`fold_id` must contain nonmissing fold identifiers.")
  structure(c(components, list(fold_id = fold_id, out_of_fold = out_of_fold)),
    class = "cwtr_nuisance")
}

#' Construct IPW, ODRL, or AIPW cluster scores
#'
#' Each input row represents one cluster. Outcomes and nuisance means are
#' cluster averages. The resulting sign is a classification label and its
#' absolute magnitude is the cost of the opposite decision. Negative outcomes
#' are allowed. This function does not fit a rule or change the outcome scale.
#'
#' @param a Binary common treatment, coded 0/1, -1/+1, logical, or two levels.
#' @param y Numeric mean outcome for each cluster.
#' @param method One of `"ODRL"`, `"AIPW"`, or `"IPW"`, ignoring case.
#' @param propensity Probability of the positive treatment, one value or a vector.
#' @param m Marginal mean outcome predictions for ODRL.
#' @param mu1,mu0 Positive-arm and negative-arm outcome means for AIPW.
#' @param weights Nonnegative baseline cluster weights, defaulting to one.
#' @param positive Positive treatment level for character or factor treatment.
#' @return Numeric signed scores, one per cluster.
#' @export
#' @examples
#' cwtr_score(c(0, 1), c(2, 4), method = "ODRL", propensity = 0.5, m = c(3, 3))
cwtr_score <- function(a, y, method = "ODRL", propensity, m = NULL,
                        mu1 = NULL, mu0 = NULL, weights = NULL, positive = NULL) {
  method <- match.arg(toupper(method), c("ODRL", "AIPW", "IPW"))
  action <- .cwtr_treatment(a, positive)$action
  n <- length(action)
  y <- .cwtr_numeric(y, n, "y")
  p <- .cwtr_numeric(propensity, n, "propensity", TRUE)
  if (any(p <= 0 | p >= 1)) .cwtr_stop("`propensity` must lie strictly between 0 and 1.")
  w <- if (is.null(weights)) rep(1, n) else .cwtr_numeric(weights, n, "weights", TRUE)
  if (any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0)
    .cwtr_stop("Weights must be nonnegative with a finite positive total.")
  z <- switch(method,
    IPW = action * y / ifelse(action == 1, p, 1 - p),
    ODRL = (action - (2 * p - 1)) * (y - .cwtr_numeric(m, n, "m")),
    AIPW = {
      mu1 <- .cwtr_numeric(mu1, n, "mu1"); mu0 <- .cwtr_numeric(mu0, n, "mu0")
      mu1 - mu0 + (action == 1) * (y - mu1) / p - (action == -1) * (y - mu0) / (1 - p)
    })
  z <- w * z
  if (any(!is.finite(z))) .cwtr_stop("Cluster scores overflowed. Check outcome, weight, and propensity scales.")
  z
}

.cwtr_folds <- function(a, folds, fold_id, seed, need_arms = TRUE) {
  n <- length(a)
  if (is.null(fold_id)) {
    if (!is.numeric(folds) || length(folds) != 1L || !is.finite(folds) ||
        folds != floor(folds) || folds < 2L) .cwtr_stop("`folds` must be an integer of at least 2.")
    k <- min(folds, n)
    if (need_arms) k <- min(k, min(table(a)))
    if (k < 2L) .cwtr_stop("Cross-fitting needs at least two clusters in each treatment arm. Supply externally trained nuisance predictions for smaller samples.")
    fold_id <- .cwtr_seed(seed, {
      f <- integer(n)
      # Stratification keeps both arms in each training complement.
      if (need_arms) for (arm in unique(a)) {
        idx <- which(a == arm)
        idx <- idx[sample.int(length(idx))]
        f[idx] <- rep(seq_len(k), length.out = length(idx))
      } else f[sample.int(n)] <- rep(seq_len(k), length.out = n)
      f
    })
  }
  if (!is.atomic(fold_id) || length(fold_id) != n || anyNA(fold_id) ||
      length(unique(fold_id)) < 2L) .cwtr_stop("`fold_id` must contain at least two nonmissing folds, one identifier per cluster.")
  if (need_arms && any(vapply(unique(fold_id), function(f)
    length(unique(a[fold_id != f])) < 2L, logical(1))))
    .cwtr_stop("Every nuisance training fold must contain both treatment arms.")
  fold_id
}

.cwtr_regress <- function(x, y, newx, binomial = FALSE) {
  center <- colMeans(x)
  scale <- apply(x, 2L, stats::sd)
  scale[!is.finite(scale) | scale < 1e-10] <- 1
  design <- cbind(1, sweep(sweep(x, 2L, center, "-"), 2L, scale, "/"))
  newdesign <- cbind(1, sweep(sweep(newx, 2L, center, "-"), 2L, scale, "/"))
  fit <- if (binomial) suppressWarnings(stats::glm.fit(design, y,
    family = stats::binomial(), control = stats::glm.control(maxit = 100))) else stats::lm.fit(design, y)
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  pred <- drop(newdesign %*% beta)
  if (binomial) pred <- stats::plogis(pred)
  list(prediction = pred, rank_deficient = fit$rank < ncol(design),
       converged = if (binomial) isTRUE(fit$converged) else TRUE)
}

.cwtr_resolve_nuisance <- function(x, a, y, method, propensity = NULL,
    nuisance = NULL, folds = 5, fold_id = NULL, seed = 1,
    propensity_bounds = c(0.01, 0.99)) {
  n <- length(y)
  if (is.null(nuisance)) nuisance <- cwtr_nuisance()
  if (!inherits(nuisance, "cwtr_nuisance")) .cwtr_stop("Use `cwtr_nuisance()` to supply external predictions.")
  if (!is.null(propensity_bounds) && (!is.numeric(propensity_bounds) ||
      length(propensity_bounds) != 2L || any(!is.finite(propensity_bounds)) ||
      propensity_bounds[1L] <= 0 || propensity_bounds[2L] >= 1 ||
      propensity_bounds[1L] >= propensity_bounds[2L]))
    .cwtr_stop("`propensity_bounds` must be NULL or two increasing probabilities strictly between 0 and 1.")
  result <- nuisance
  for (nm in c("pi", "m", "mu1", "mu0"))
    if (!is.null(result[[nm]])) result[[nm]] <- .cwtr_numeric(result[[nm]], n, nm)
  if (!is.null(propensity)) {
    p <- .cwtr_numeric(propensity, n, "propensity", TRUE)
    if (any(p <= 0 | p >= 1)) .cwtr_stop("Known propensity must lie strictly between 0 and 1.")
    if (!is.null(result$pi) && !isTRUE(all.equal(p, result$pi, check.attributes = FALSE)))
      .cwtr_stop("Known `propensity` and supplied nuisance `pi` disagree.")
    result$pi <- p
  }
  need <- c("pi", switch(method, ODRL = "m", AIPW = c("mu1", "mu0"), IPW = character()))
  estimate <- need[vapply(need, function(nm) is.null(result[[nm]]), logical(1))]
  external <- intersect(need, names(nuisance)[!vapply(nuisance, is.null, logical(1))])
  if (length(external) && !isTRUE(nuisance$out_of_fold)) warning(
    "External nuisance predictions are not marked out_of_fold = TRUE. Use held-out or known predictions for the cross-fitted procedure.", call. = FALSE)
  if (!is.null(nuisance$fold_id)) {
    if (length(nuisance$fold_id) != n) .cwtr_stop("External `fold_id` must have one entry per cluster.")
    if (!is.null(fold_id) && !identical(as.character(fold_id), as.character(nuisance$fold_id)))
      .cwtr_stop("External and requested fold identifiers disagree.")
    fold_id <- nuisance$fold_id
  }
  diagnostics <- list(propensity_source = if (!is.null(propensity)) "known" else
    if (!is.null(nuisance$pi)) "external" else "estimated", estimated = estimate,
    external = external, clipped = 0L, rank_deficient_fits = 0L, nonconverged_fits = 0L,
    requested_folds = folds, propensity_bounds = if ("pi" %in% estimate) propensity_bounds else NULL)
  if (length(estimate)) {
    fold_id <- .cwtr_folds(a, folds, fold_id, seed,
      need_arms = any(c("pi", "mu1", "mu0") %in% estimate))
    for (nm in estimate) result[[nm]] <- numeric(n)
    for (f in unique(fold_id)) {
      test <- which(fold_id == f); train <- which(fold_id != f)
      for (nm in estimate) {
        idx <- switch(nm, mu1 = train[a[train] == 1], mu0 = train[a[train] == -1], train)
        fit <- .cwtr_regress(x[idx, , drop = FALSE],
          if (nm == "pi") as.numeric(a[idx] == 1) else y[idx],
          x[test, , drop = FALSE], binomial = nm == "pi")
        result[[nm]][test] <- fit$prediction
        diagnostics$rank_deficient_fits <- diagnostics$rank_deficient_fits + fit$rank_deficient
        diagnostics$nonconverged_fits <- diagnostics$nonconverged_fits + !fit$converged
      }
    }
    if ("pi" %in% estimate && !is.null(propensity_bounds)) {
      old <- result$pi
      result$pi <- pmin(propensity_bounds[2L], pmax(propensity_bounds[1L], old))
      diagnostics$clipped <- sum(old != result$pi)
    }
  } else if (!is.null(fold_id)) fold_id <- .cwtr_folds(a, folds, fold_id, seed, FALSE)
  for (nm in need) .cwtr_numeric(result[[nm]], n, nm)
  if (any(result$pi <= 0 | result$pi >= 1))
    .cwtr_stop("Propensity predictions reached 0 or 1. Use a stable external model or set `propensity_bounds`.")
  diagnostics$folds <- if (is.null(fold_id)) 0L else length(unique(fold_id))
  diagnostics$propensity_range <- range(result$pi)
  if (diagnostics$nonconverged_fits > 0L) warning("Some logistic nuisance fits did not converge. Inspect `fit$nuisance$diagnostics` and consider external nuisance predictions.", call. = FALSE)
  result$fold_id <- fold_id
  result$out_of_fold <- !length(external) || isTRUE(nuisance$out_of_fold)
  result$diagnostics <- diagnostics
  result
}
