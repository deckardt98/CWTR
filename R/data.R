#' Aggregate member records into one row per cluster
#'
#' Computes the arithmetic mean outcome within each cluster and keeps its
#' common treatment. Cluster covariates must be constant within a cluster.
#' Numeric member covariates are summarized using the requested functions.
#' All records must be complete for the variables used.
#'
#' @param data A data frame with one row per member.
#' @param cluster,treatment,outcome Names of the cluster identifier, common
#'   treatment, and numeric outcome columns.
#' @param cluster_covariates Names of baseline covariates constant within clusters.
#' @param member_covariates Names of numeric member baseline covariates.
#' @param summaries Any of `"mean"`, `"sd"`, `"min"`, or `"max"`.
#' @return A data frame with `id`, `treatment`, `outcome`, and `n`, followed by
#'   cluster covariates and summaries named, for example, `age_mean`.
#'   Cluster order follows first appearance in `data`. For a singleton
#'   cluster the member standard deviation is defined as zero.
#' @export
#' @examples
#' sim <- cwtr_simulate(n_clusters = 30, seed = 11)
#' clusters <- cwtr_aggregate(sim$members, "id", "treatment", "outcome",
#'   cluster_covariates = c("x1", "x2"), member_covariates = "member_x")
#' head(clusters)
cwtr_aggregate <- function(data, cluster, treatment, outcome,
                           cluster_covariates = NULL, member_covariates = NULL,
                           summaries = c("mean", "sd")) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
    .cwtr_stop("`data` must be a nonempty data frame with unique column names.")
  }
  selected_columns <- c(
    cluster, treatment, outcome, cluster_covariates, member_covariates
  )
  if (anyDuplicated(selected_columns)) {
    .cwtr_stop("Use distinct columns for identifiers, outcomes, treatment, and covariates.")
  }
  for (column in selected_columns) {
    .cwtr_column(data, column, column)
  }
  if (anyNA(data[, selected_columns, drop = FALSE])) {
    .cwtr_stop("Selected member records cannot contain missing values.")
  }
  allowed_summaries <- c("mean", "sd", "min", "max")
  if (!length(summaries) || anyNA(summaries) ||
      any(!summaries %in% allowed_summaries) || anyDuplicated(summaries)) {
    .cwtr_stop("Choose unique summaries from 'mean', 'sd', 'min', and 'max'.")
  }
  .cwtr_numeric(data[[outcome]], nrow(data), "outcome")
  for (column in member_covariates) {
    .cwtr_numeric(data[[column]], nrow(data), column)
  }

  # Keep clusters in the order in which they first appear in the member data.
  cluster_ids <- unique(data[[cluster]])
  cluster_index <- match(data[[cluster]], cluster_ids)
  member_rows <- split(
    seq_len(nrow(data)),
    factor(cluster_index, levels = seq_len(length(cluster_ids)))
  )
  first_row <- vapply(member_rows, function(rows) rows[1L], integer(1))

  # A cluster has one common treatment and one value of each cluster covariate.
  for (column in c(treatment, cluster_covariates)) {
    varies_within_cluster <- vapply(member_rows, function(rows) {
      length(unique(data[[column]][rows])) != 1L
    }, logical(1))
    if (any(varies_within_cluster)) {
      problem_cluster <- which(varies_within_cluster)[1L]
      .cwtr_stop(
        "Column '", column, "' varies within cluster '",
        as.character(data[[cluster]][first_row[problem_cluster]]), "'."
      )
    }
  }

  # Each learning observation uses the arithmetic mean outcome of its members.
  mean_outcomes <- vapply(member_rows, function(rows) {
    mean(data[[outcome]][rows])
  }, numeric(1))
  clusters <- data.frame(
    id = data[[cluster]][first_row],
    treatment = data[[treatment]][first_row],
    outcome = mean_outcomes,
    n = lengths(member_rows),
    row.names = NULL,
    check.names = FALSE
  )

  summary_names <- unlist(lapply(member_covariates, function(column) {
    paste(column, summaries, sep = "_")
  }))
  output_names <- c(names(clusters), cluster_covariates, summary_names)
  if (anyDuplicated(output_names)) {
    .cwtr_stop("Covariate names conflict with the output columns id, treatment, outcome, n, or a summary.")
  }
  for (column in cluster_covariates) {
    clusters[[column]] <- data[[column]][first_row]
  }
  for (column in member_covariates) {
    for (summary_name in summaries) {
      output_column <- paste(column, summary_name, sep = "_")
      clusters[[output_column]] <- vapply(member_rows, function(rows) {
        member_values <- data[[column]][rows]
        switch(
          summary_name,
          mean = mean(member_values),
          sd = if (length(member_values) > 1L) stats::sd(member_values) else 0,
          min = min(member_values),
          max = max(member_values)
        )
      }, numeric(1))
    }
  }
  clusters
}

#' Split data while keeping each cluster together
#'
#' Reserves a random subset of clusters for independent evaluation. When
#' data have one row per cluster, `cluster` may be omitted.
#' @param data A data frame.
#' @param cluster Optional name of the cluster identifier column.
#' @param proportion Fraction of clusters assigned to training, strictly between 0 and 1.
#' @param seed Random seed. The caller's random-number state is restored.
#' @return A list with data frames `train` and `test`.
#' @export
#' @examples
#' dat <- cwtr_simulate(60, seed = 2)$clusters
#' split <- cwtr_split(dat, cluster = "id", seed = 3)
#' c(nrow(split$train), nrow(split$test))
cwtr_split <- function(data, cluster = NULL, proportion = 0.7, seed = 1) {
  if (!is.data.frame(data) || nrow(data) < 2L) {
    .cwtr_stop("At least two rows are needed to split data.")
  }
  if (!is.numeric(proportion) || length(proportion) != 1L ||
      !is.finite(proportion) || proportion <= 0 || proportion >= 1) {
    .cwtr_stop("`proportion` must lie strictly between 0 and 1.")
  }

  if (is.null(cluster)) {
    row_cluster <- seq_len(nrow(data))
  } else {
    row_cluster <- .cwtr_column(data, cluster, "cluster")
  }
  if (anyNA(row_cluster) || length(unique(row_cluster)) < 2L) {
    .cwtr_stop("At least two nonmissing cluster identifiers are required.")
  }

  # Sample cluster IDs rather than rows, so member records stay together.
  cluster_ids <- unique(row_cluster)
  n_clusters <- length(cluster_ids)
  n_training <- floor(proportion * n_clusters)
  n_training <- max(1L, min(n_clusters - 1L, n_training))
  training_indices <- .cwtr_seed(seed, sample.int(n_clusters, n_training))
  in_training <- row_cluster %in% cluster_ids[training_indices]

  list(
    train = data[in_training, , drop = FALSE],
    test = data[!in_training, , drop = FALSE]
  )
}

#' Simulate a clustered treatment study for learning and examples
#'
#' Generates independent clusters with common binary treatment, correlated
#' member outcomes, and a linear cluster-average treatment contrast. Member
#' effects vary around this contrast and may have opposite signs. The
#' cluster outcome is the arithmetic mean of the generated member outcomes.
#' This teaching simulation is separate from the paper's simulation study.
#'
#' @param n_clusters Number of clusters, at least 4.
#' @param cluster_size A fixed positive integer or a two-element inclusive
#'   range of positive integers for cluster size.
#' @param design `"randomized"` for probability 0.5 or `"observational"`
#'   for covariate-dependent treatment assignment.
#' @param seed Random seed. The caller's random-number state is restored.
#' @return A list with `clusters`, `members`, and `design`. Cluster data contain
#'   `id`, `n`, `treatment` (0/1), `outcome`, baseline `x1` and `x2`, and
#'   simulation truths `pi`, `mu1`, `mu0`, `m`, and `tau`. Use an explicit
#'   formula such as `outcome ~ x1 + x2` to keep truth columns out of the rule.
#' @export
#' @examples
#' sim <- cwtr_simulate(80, design = "observational", seed = 7)
#' head(sim$clusters)
cwtr_simulate <- function(n_clusters = 120, cluster_size = c(8, 20),
                          design = c("randomized", "observational"), seed = 1) {
  design <- match.arg(design)
  if (!is.numeric(n_clusters) || length(n_clusters) != 1L ||
      !is.finite(n_clusters) || n_clusters < 4 || n_clusters != floor(n_clusters)) {
    .cwtr_stop("`n_clusters` must be an integer of at least 4.")
  }
  if (!is.numeric(cluster_size) || !length(cluster_size) %in% 1:2 ||
      any(!is.finite(cluster_size)) ||
      any(cluster_size < 1 | cluster_size != floor(cluster_size)) ||
      (length(cluster_size) == 2L && cluster_size[1L] > cluster_size[2L])) {
    .cwtr_stop("`cluster_size` must be a positive integer or an ordered pair of positive integers.")
  }

  .cwtr_seed(seed, {
    # Baseline profiles and treatment are generated once per cluster.
    n_clusters <- as.integer(n_clusters)
    if (length(cluster_size) == 1L) {
      cluster_sizes <- rep(cluster_size, n_clusters)
    } else {
      n_possible_sizes <- diff(cluster_size) + 1L
      cluster_sizes <- sample.int(n_possible_sizes, n_clusters, replace = TRUE) +
        cluster_size[1L] - 1L
    }
    x1 <- stats::rnorm(n_clusters)
    x2 <- stats::rnorm(n_clusters)
    if (design == "randomized") {
      propensity <- rep(0.5, n_clusters)
    } else {
      propensity <- stats::plogis(0.5 * x1 - 0.4 * x2)
    }
    treatment <- stats::rbinom(n_clusters, 1L, propensity)
    cluster_effect <- 1.2 * x1 - 0.8 * x2
    baseline_mean <- 1 + 0.5 * x1 + 0.3 * x2 + 0.02 * cluster_sizes
    cluster_noise <- stats::rnorm(n_clusters, sd = 0.5)

    # Centering the member covariate makes the mean member effect equal to
    # cluster_effect. Individual effects can still have opposing signs.
    members_by_cluster <- lapply(seq_len(n_clusters), function(i) {
      member_x <- stats::rnorm(cluster_sizes[i])
      centered_member_x <- member_x - mean(member_x)
      member_effect <- cluster_effect[i] + 1.5 * centered_member_x
      member_outcome <- baseline_mean[i] + treatment[i] * member_effect +
        cluster_noise[i] + stats::rnorm(cluster_sizes[i])
      data.frame(
        id = i,
        treatment = treatment[i],
        outcome = member_outcome,
        x1 = x1[i],
        x2 = x2[i],
        member_x = member_x
      )
    })
    members <- do.call(rbind, members_by_cluster)
    clusters <- cwtr_aggregate(
      members,
      cluster = "id", treatment = "treatment", outcome = "outcome",
      cluster_covariates = c("x1", "x2")
    )

    # Save the known means for teaching examples and checks of score formulas.
    clusters$pi <- propensity
    clusters$mu1 <- baseline_mean + cluster_effect
    clusters$mu0 <- baseline_mean
    clusters$m <- baseline_mean + propensity * cluster_effect
    clusters$tau <- cluster_effect
    list(clusters = clusters, members = members, design = design)
  })
}
