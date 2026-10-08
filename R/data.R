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
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
    .cwtr_stop("`data` must be a nonempty data frame with unique column names.")
  cols <- c(cluster, treatment, outcome, cluster_covariates, member_covariates)
  if (anyDuplicated(cols)) .cwtr_stop("Use distinct columns for identifiers, outcomes, treatment, and covariates.")
  for (nm in cols) .cwtr_column(data, nm, nm)
  if (anyNA(data[, cols, drop = FALSE])) .cwtr_stop("Selected member records cannot contain missing values.")
  if (!length(summaries) || anyNA(summaries) ||
      any(!summaries %in% c("mean", "sd", "min", "max")) || anyDuplicated(summaries))
    .cwtr_stop("Choose unique summaries from 'mean', 'sd', 'min', and 'max'.")
  .cwtr_numeric(data[[outcome]], nrow(data), "outcome")
  for (nm in member_covariates) .cwtr_numeric(data[[nm]], nrow(data), nm)
  group <- match(data[[cluster]], unique(data[[cluster]]))
  indices <- split(seq_len(nrow(data)), factor(group, levels = seq_len(max(group))))
  first <- vapply(indices, `[`, integer(1), 1L)
  for (nm in c(treatment, cluster_covariates)) {
    bad <- vapply(indices, function(i) length(unique(data[[nm]][i])) != 1L, logical(1))
    if (any(bad)) .cwtr_stop("Column '", nm, "' varies within cluster '",
      as.character(data[[cluster]][first[which(bad)[1L]]]), "'.")
  }
  out <- data.frame(id = data[[cluster]][first], treatment = data[[treatment]][first],
    outcome = vapply(indices, function(i) mean(data[[outcome]][i]), numeric(1)),
    n = lengths(indices), row.names = NULL, check.names = FALSE)
  new_names <- c(cluster_covariates, unlist(lapply(member_covariates,
    function(nm) paste(nm, summaries, sep = "_"))))
  if (anyDuplicated(c(names(out), new_names)))
    .cwtr_stop("Covariate names conflict with the output columns id, treatment, outcome, n, or a summary.")
  for (nm in cluster_covariates) out[[nm]] <- data[[nm]][first]
  for (nm in member_covariates) for (s in summaries) {
    out[[paste(nm, s, sep = "_")]] <- vapply(indices, function(i) {
      x <- data[[nm]][i]
      switch(s, mean = mean(x), sd = if (length(x) > 1L) stats::sd(x) else 0,
        min = min(x), max = max(x))
    }, numeric(1))
  }
  out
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
  if (!is.data.frame(data) || nrow(data) < 2L) .cwtr_stop("At least two rows are needed to split data.")
  if (!is.numeric(proportion) || length(proportion) != 1L || !is.finite(proportion) ||
      proportion <= 0 || proportion >= 1) .cwtr_stop("`proportion` must lie strictly between 0 and 1.")
  id <- if (is.null(cluster)) seq_len(nrow(data)) else .cwtr_column(data, cluster, "cluster")
  if (anyNA(id) || length(unique(id)) < 2L) .cwtr_stop("At least two nonmissing cluster identifiers are required.")
  ids <- unique(id)
  n <- max(1L, min(length(ids) - 1L, floor(proportion * length(ids))))
  chosen <- .cwtr_seed(seed, sample.int(length(ids), n))
  inside <- id %in% ids[chosen]
  list(train = data[inside, , drop = FALSE], test = data[!inside, , drop = FALSE])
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
  if (!is.numeric(n_clusters) || length(n_clusters) != 1L || !is.finite(n_clusters) ||
      n_clusters < 4 || n_clusters != floor(n_clusters)) .cwtr_stop("`n_clusters` must be an integer of at least 4.")
  if (!is.numeric(cluster_size) || !length(cluster_size) %in% 1:2 ||
      any(!is.finite(cluster_size)) || any(cluster_size < 1 | cluster_size != floor(cluster_size)) ||
      (length(cluster_size) == 2L && cluster_size[1L] > cluster_size[2L]))
    .cwtr_stop("`cluster_size` must be a positive integer or an ordered pair of positive integers.")
  .cwtr_seed(seed, {
    M <- as.integer(n_clusters)
    n <- if (length(cluster_size) == 1L) rep(cluster_size, M) else
      sample.int(diff(cluster_size) + 1L, M, replace = TRUE) + cluster_size[1L] - 1L
    x1 <- stats::rnorm(M); x2 <- stats::rnorm(M)
    pi <- if (design == "randomized") rep(0.5, M) else stats::plogis(0.5 * x1 - 0.4 * x2)
    a <- stats::rbinom(M, 1L, pi)
    tau <- 1.2 * x1 - 0.8 * x2
    baseline <- 1 + 0.5 * x1 + 0.3 * x2 + 0.02 * n
    shock <- stats::rnorm(M, sd = 0.5)
    members <- lapply(seq_len(M), function(i) {
      member_x <- stats::rnorm(n[i]); centered <- member_x - mean(member_x)
      effect <- tau[i] + 1.5 * centered
      data.frame(id = i, treatment = a[i], outcome = baseline[i] +
        a[i] * effect + shock[i] + stats::rnorm(n[i]), x1 = x1[i], x2 = x2[i],
        member_x = member_x)
    })
    members <- do.call(rbind, members)
    clusters <- cwtr_aggregate(members, "id", "treatment", "outcome",
      cluster_covariates = c("x1", "x2"))
    clusters$pi <- pi; clusters$mu1 <- baseline + tau; clusters$mu0 <- baseline
    clusters$m <- baseline + pi * tau; clusters$tau <- tau
    list(clusters = clusters, members = members, design = design)
  })
}
