# Convert member records to a cluster-wide decision problem.
library(CWTR)

study <- cwtr_simulate(n_clusters = 180, design = "randomized", seed = 301)

# Split member records by cluster so every member stays with their cluster.
split_members <- cwtr_split(
  study$members,
  cluster = "id",
  proportion = 0.7,
  seed = 302
)
stopifnot(!any(split_members$train$id %in% split_members$test$id))

aggregate_members <- function(members) {
  cwtr_aggregate(
    members,
    cluster = "id",
    treatment = "treatment",
    outcome = "outcome",
    cluster_covariates = c("x1", "x2"),
    member_covariates = "member_x",
    summaries = c("mean", "sd")
  )
}
training <- aggregate_members(split_members$train)
evaluation <- aggregate_members(split_members$test)
print(head(training))

# Means and standard deviations summarize the members' baseline composition.
# The learned treatment still applies to everyone in a cluster.
fit <- cwtr(
  outcome ~ x1 + x2 + member_x_mean + member_x_sd,
  data = training,
  cluster = "id",
  method = "AIPW",
  propensity = 0.5,
  target = "individual",
  size = "n"
)

print(summary(fit))
print(head(data.frame(
  id = evaluation$id,
  members = evaluation$n,
  recommended_treatment = predict(fit, evaluation)
)))
print(cwtr_value(
  fit,
  newdata = evaluation,
  propensity = 0.5,
  target = "individual",
  size = "n"
))
