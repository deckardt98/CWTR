# Predictions use the baseline encoding stored during fitting. Treatment
# recommendations are translated back to the labels in the user's data.

#' Predict a common treatment for each new cluster
#'
#' Pass the baseline profiles of new clusters to get one recommendation per
#' row. The default output uses the treatment labels supplied during fitting.
#'
#' @param object A fitted [cwtr()] object.
#' @param newdata Data frame with one row per cluster and the baseline
#'   variables used to fit the rule. Outcomes and treatments are unnecessary.
#'   If omitted, training predictions are returned.
#' @param type `"treatment"` returns the original treatment labels;
#'   `"action"` returns -1/+1; `"score"` returns the decision score whose
#'   sign chooses the treatment. This score measures the fitted rule's
#'   preference and has no interpretation as a probability or treatment effect.
#' @param ... Reserved for compatibility with R generics.
#' @return One treatment recommendation or score per cluster row.
#' @export
predict.cwtr_fit <- function(object, newdata = NULL,
                             type = c("treatment", "action", "score"), ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    if (type == "score") {
      prediction <- object$policy$training_score
    } else {
      prediction <- object$training$action
    }
  } else {
    if (!is.data.frame(newdata)) {
      .cwtr_stop("`newdata` must be a data frame of cluster baseline profiles.")
    }
    features <- .cwtr_new_design(newdata, object$blueprint)
    policy_output <- if (type == "score") "score" else "action"
    prediction <- .cwtr_predict_policy(object$policy, features, policy_output)
  }

  if (type == "treatment") {
    prediction <- .cwtr_decode(prediction, object$treatment_map)
  }
  prediction
}

#' @rdname predict.cwtr_fit
#' @export
fitted.cwtr_fit <- function(object, ...) {
  predict(object)
}

#' Summarize a fitted cluster-wide treatment rule
#'
#' Shows the treatment labels, population target, nuisance fits, and learned
#' rule. For a tree, the printed summary gives the decisions in the original
#' treatment labels. Numerical fitting details remain available in
#' `summary(fit)$diagnostics`. Use [cwtr_value()] to assess performance on
#' independent clusters.
#'
#' @param object A fitted [cwtr()] object.
#' @param x A fitted object or its summary.
#' @param ... Reserved for compatibility with R generics.
#' @return `summary()` returns a `summary.cwtr_fit` list. Print methods return
#'   their input invisibly.
#' @export
summary.cwtr_fit <- function(object, ...) {
  summary <- list(
    method = object$method,
    learner = object$learner,
    n = object$n,
    p = object$p,
    target = object$target,
    maximize = object$maximize,
    treatment_map = object$treatment_map,
    nuisance = object$nuisance$diagnostics,
    recommendations = table(predict(object)),
    diagnostics = object$policy$diagnostics,
    tree_text = object$policy$tree_text
  )
  structure(summary, class = "summary.cwtr_fit")
}

#' @rdname summary.cwtr_fit
#' @export
print.cwtr_fit <- function(x, ...) {
  direction <- if (x$maximize) "larger" else "smaller"
  cat("CWTR ", x$method, " with ", x$learner, " policy\n", sep = "")
  cat(x$n, "clusters |", x$target, "target |", direction, "outcomes preferred\n")
  cat(
    "Positive treatment ", as.character(x$treatment_map$positive),
    " | negative treatment ", as.character(x$treatment_map$negative), "\n",
    sep = ""
  )
  cat("Use predict() for recommendations and summary() for diagnostics.\n")
  invisible(x)
}

#' @rdname summary.cwtr_fit
#' @export
print.summary.cwtr_fit <- function(x, ...) {
  positive_treatment <- as.character(x$treatment_map$positive)
  negative_treatment <- as.character(x$treatment_map$negative)
  nuisance <- x$nuisance
  diagnostics <- x$diagnostics

  cat("CWTR ", x$method, " with ", x$learner, " policy\n", sep = "")
  cat(x$n, "clusters |", x$p, "encoded features |", x$target, "target\n")
  cat(
    "Positive treatment ", positive_treatment,
    " | negative treatment ", negative_treatment, "\n",
    sep = ""
  )
  cat(
    "Propensity ", nuisance$propensity_source, " | range ",
    paste(format(nuisance$propensity_range, digits = 3), collapse = " to "),
    " | clipped ", nuisance$clipped, "\n",
    sep = ""
  )
  cat(
    "Nuisance folds ", nuisance$folds,
    " | rank-deficient fits ", nuisance$rank_deficient_fits,
    " | nonconverged fits ", nuisance$nonconverged_fits, "\n",
    sep = ""
  )
  cat("Training recommendations\n")
  print(x$recommendations)

  if (!is.null(x$tree_text)) {
    # Match the original text in both replacements. Treatment labels may
    # themselves be '-1' and '+1' in the opposite order to our internal coding.
    rule <- x$tree_text
    positive_leaves <- grepl("Assign +1", x$tree_text, fixed = TRUE)
    negative_leaves <- grepl("Assign -1", x$tree_text, fixed = TRUE)
    rule[positive_leaves] <- sub(
      "Assign +1", paste("Assign", positive_treatment),
      x$tree_text[positive_leaves], fixed = TRUE
    )
    rule[negative_leaves] <- sub(
      "Assign -1", paste("Assign", negative_treatment),
      x$tree_text[negative_leaves], fixed = TRUE
    )
    cat("Treatment rule\n")
    cat(rule, sep = "\n")
    cat("\n")
  }

  cat("Optimizer ", diagnostics$optimization, "\n", sep = "")
  cat(
    "Converged ", diagnostics$converged,
    " | certified optimum ", diagnostics$certified_global_optimum,
    " | objective gap ", format(diagnostics$optimization_gap, digits = 3), "\n",
    sep = ""
  )
  cat(
    "Training classification loss ",
    format(diagnostics$weighted_classification_loss, digits = 4),
    " | elapsed ", format(diagnostics$seconds, digits = 3), " seconds\n",
    sep = ""
  )
  cat("Full numerical details are retained in $diagnostics.\n")
  invisible(x)
}
