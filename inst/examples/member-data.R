# Start with member records and recommend a treatment for each whole cluster.
library(CWTR)

# 1. Split by cluster so all its members stay together.
study <- cwtr_simulate(n_clusters = 180, design = "randomized", seed = 301)
member_split <- cwtr_split(study$members, cluster = "id", seed = 302)

# 2. Average the outcomes and summarize the baseline member characteristics.
# This helper applies the same aggregation to training and evaluation records.
aggregate_members <- function(member_data) {
  cwtr_aggregate(
    member_data,
    cluster = "id",
    treatment = "treatment",
    outcome = "outcome",
    cluster_covariates = c("x1", "x2"),
    member_covariates = "member_x",
    summaries = c("mean", "sd")
  )
}

training_data <- aggregate_members(member_split$train)
evaluation_data <- aggregate_members(member_split$test)
print(head(training_data))

# 3. Use the cluster profile to learn one common decision.
# The individual target weights cluster means in proportion to baseline size.
treatment_rule <- cwtr(
  outcome ~ x1 + x2 + member_x_mean + member_x_sd,
  data = training_data,
  method = "AIPW",
  propensity = 0.5,
  target = "individual",
  size = "n"
)
rule_summary <- summary(treatment_rule)
print(rule_summary)

# 4. Predict the common treatment for each evaluation cluster.
recommendations <- predict(treatment_rule, newdata = evaluation_data)
recommendation_table <- data.frame(
  cluster = evaluation_data$id,
  members = evaluation_data$n,
  recommended_treatment = recommendations
)
print(head(recommendation_table))

# 5. Evaluate the mean outcome for a typical individual under this rule.
policy_value <- cwtr_value(
  treatment_rule,
  newdata = evaluation_data,
  propensity = 0.5,
  target = "individual",
  size = "n"
)
print(policy_value)
