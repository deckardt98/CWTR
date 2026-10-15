# At each candidate split, optimize both children and add their objectives.
# Checking every such split gives the best tree within the requested depth
# and candidate cuts. A leaf chooses the sign of its summed cluster scores.
.cwtr_policy_tree_fit <- function(x, z, control) {
  tolerance <- 64 * .Machine$double.eps * max(1, sum(abs(z)))
  candidate_count <- 0L

  make_leaf <- function(rows) {
    score_sum <- sum(z[rows])
    list(
      type = "leaf",
      action = .cwtr_policy_sign(score_sum),
      n = length(rows),
      score_sum = score_sum,
      leaves = 1L,
      objective_sum = abs(score_sum)
    )
  }

  improves_tree <- function(objective, leaves, best) {
    improves_objective <- objective > best$objective_sum + tolerance
    tied_objective <- abs(objective - best$objective_sum) <= tolerance
    simpler_tree <- leaves < best$leaves
    improves_objective || (tied_objective && simpler_tree)
  }

  search <- function(rows, remaining_depth) {
    best <- make_leaf(rows)
    too_small_to_split <- length(rows) < 2 * control$min_leaf
    leaf_is_optimal <- abs(best$score_sum) >= sum(abs(z[rows])) - tolerance
    if (remaining_depth == 0L || too_small_to_split || leaf_is_optimal) {
      return(best)
    }

    for (feature in seq_len(ncol(x))) {
      cuts <- .cwtr_policy_cuts(x[rows, feature], control$max_cuts, control$min_leaf)
      for (cut in cuts) {
        left_rows <- rows[x[rows, feature] <= cut]
        right_rows <- rows[x[rows, feature] > cut]
        candidate_count <<- candidate_count + 1L
        left <- search(left_rows, remaining_depth - 1L)
        right <- search(right_rows, remaining_depth - 1L)
        objective <- left$objective_sum + right$objective_sum
        leaves <- left$leaves + right$leaves

        if (improves_tree(objective, leaves, best)) {
          best <- list(
            type = "split",
            feature = feature,
            feature_name = colnames(x)[feature],
            cut = cut,
            left = left,
            right = right,
            n = length(rows),
            leaves = leaves,
            objective_sum = objective
          )
        }
      }
    }
    best
  }

  best <- search(seq_len(nrow(x)), control$tree_depth)
  diagnostics <- list(
    exact = TRUE,
    converged = TRUE,
    certified_global_optimum = TRUE,
    optimization = "exhaustive search over the specified tree candidates",
    optimum_sum = best$objective_sum,
    optimization_gap_sum = 0,
    leaves = best$leaves,
    candidate_count = candidate_count,
    tree_depth = control$tree_depth,
    max_cuts = control$max_cuts,
    min_leaf = control$min_leaf
  )
  list(
    kind = "tree",
    tree = best,
    tree_text = .cwtr_policy_tree_text(best),
    diagnostics = diagnostics
  )
}

.cwtr_policy_cuts <- function(x, max_cuts, min_leaf) {
  values <- sort(unique(x))
  if (length(values) < 2L) {
    return(numeric())
  }

  # Count all observations at a tied value before deciding if a cut leaves
  # enough observations in both children.
  counts <- tabulate(match(x, values), nbins = length(values))
  left_count <- head(cumsum(counts), -1L)
  right_count <- length(x) - left_count
  admissible <- left_count >= min_leaf & right_count >= min_leaf
  cuts <- .cwtr_policy_midpoints(head(values, -1L), tail(values, -1L))
  cuts <- cuts[admissible]

  if (length(cuts) > max_cuts) {
    selected <- seq(1, length(cuts), length.out = max_cuts)
    selected <- unique(as.integer(round(selected)))
    cuts <- cuts[selected]
  }
  cuts
}

.cwtr_policy_tree_predict <- function(tree, x) {
  action <- numeric(nrow(x))
  visit <- function(node, rows) {
    if (!length(rows)) {
      return(invisible(NULL))
    }
    if (node$type == "leaf") {
      action[rows] <<- node$action
    } else {
      goes_left <- x[rows, node$feature] <= node$cut
      visit(node$left, rows[goes_left])
      visit(node$right, rows[!goes_left])
    }
  }
  visit(tree, seq_len(nrow(x)))
  action
}

.cwtr_policy_tree_text <- function(tree, indent = "") {
  if (tree$type == "leaf") {
    treatment <- if (tree$action == 1) "+1" else "-1"
    return(paste0(indent, "Assign ", treatment, " (", tree$n, " training clusters)"))
  }
  child_indent <- paste0(indent, "  ")
  c(
    paste0(indent, "If ", tree$feature_name, " <= ", format(tree$cut, digits = 6)),
    .cwtr_policy_tree_text(tree$left, child_indent),
    paste0(indent, "Otherwise"),
    .cwtr_policy_tree_text(tree$right, child_indent)
  )
}
