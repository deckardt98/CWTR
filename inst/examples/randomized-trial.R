# Compare IPW, ODRL, and AIPW in a simulated randomized trial.
library(CWTR)

# 1. Reserve whole clusters for evaluation.
study <- cwtr_simulate(n_clusters = 240, design = "randomized", seed = 101)
data_split <- cwtr_split(study$clusters, cluster = "id", seed = 102)
training_data <- data_split$train
evaluation_data <- data_split$test

# 2. Use the same nuisance folds and tree settings for all three methods.
set.seed(103)
fold_id <- rep(1:5, length.out = nrow(training_data))
fold_id <- sample(fold_id)
method_names <- c("IPW", "ODRL", "AIPW")
tree_settings <- cwtr_control(tree_depth = 2, min_leaf = 5, seed = 103)
fitted_rules <- list()

for (method_name in method_names) {
  fitted_rules[[method_name]] <- cwtr(
    outcome ~ x1 + x2,
    data = training_data,
    method = method_name,
    learner = "tree",
    propensity = 0.5,
    nuisance_formula = ~ x1 + x2 + n,
    fold_id = fold_id,
    control = tree_settings
  )
}

# 3. Obtain one treatment recommendation for each evaluation cluster.
recommendation_table <- data.frame(cluster = evaluation_data$id)

for (method_name in method_names) {
  treatment_rule <- fitted_rules[[method_name]]
  recommendation_table[[method_name]] <- predict(
    treatment_rule,
    newdata = evaluation_data
  )
}

print(head(recommendation_table))
rule_summary <- summary(fitted_rules$ODRL)
print(rule_summary)

# 4. Estimate the value of each prespecified rule with AIPW.
# Each estimate is the mean outcome under that rule, in the original units.
# Selecting a winner here would require a further sample for its final interval.
policy_values <- list()

for (method_name in method_names) {
  treatment_rule <- fitted_rules[[method_name]]
  policy_values[[method_name]] <- cwtr_value(
    treatment_rule,
    newdata = evaluation_data,
    propensity = 0.5
  )
}

print(policy_values)

# 5. Give each member equal population weight by using baseline cluster size.
individual_rule <- cwtr(
  outcome ~ x1 + x2,
  data = training_data,
  method = "AIPW",
  propensity = 0.5,
  nuisance_formula = ~ x1 + x2 + n,
  target = "individual",
  size = "n",
  fold_id = fold_id
)

individual_value <- cwtr_value(
  individual_rule,
  newdata = evaluation_data,
  propensity = 0.5,
  target = "individual",
  size = "n"
)
print(individual_value)
