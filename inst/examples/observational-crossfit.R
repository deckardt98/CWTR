# Use external nuisance regressions for a simulated observational study.
# The same fold structure works with other regression tools.
library(CWTR)

# 1. Separate policy development from value evaluation.
study <- cwtr_simulate(n_clusters = 300, design = "observational", seed = 201)
data_split <- cwtr_split(study$clusters, cluster = "id", seed = 202)
training_data <- data_split$train
evaluation_data <- data_split$test

# 2. Allocate one held-out prediction of each kind to every training cluster.
set.seed(203)
number_of_clusters <- nrow(training_data)
fold_id <- rep(1:5, length.out = number_of_clusters)
fold_id <- sample(fold_id)

treatment_probability <- rep(NA_real_, number_of_clusters)
marginal_outcome <- rep(NA_real_, number_of_clusters)
positive_outcome <- rep(NA_real_, number_of_clusters)
other_outcome <- rep(NA_real_, number_of_clusters)

# 3. Fit on the other folds and predict the held-out clusters.
for (fold in sort(unique(fold_id))) {
  held_out <- fold_id == fold
  nuisance_training_data <- training_data[!held_out, ]
  nuisance_prediction_data <- training_data[held_out, ]

  propensity_model <- glm(
    treatment ~ x1 + x2,
    data = nuisance_training_data,
    family = binomial()
  )
  marginal_model <- lm(
    outcome ~ x1 + x2 + I(x1^2) + I(x2^2) + x1:x2 + n,
    data = nuisance_training_data
  )

  positive_arm <- nuisance_training_data$treatment == 1
  positive_model <- lm(
    outcome ~ x1 + x2 + n,
    data = nuisance_training_data[positive_arm, ]
  )
  other_model <- lm(
    outcome ~ x1 + x2 + n,
    data = nuisance_training_data[!positive_arm, ]
  )

  treatment_probability[held_out] <- predict(
    propensity_model,
    newdata = nuisance_prediction_data,
    type = "response"
  )
  marginal_outcome[held_out] <- predict(
    marginal_model,
    newdata = nuisance_prediction_data
  )
  positive_outcome[held_out] <- predict(
    positive_model,
    newdata = nuisance_prediction_data
  )
  other_outcome[held_out] <- predict(
    other_model,
    newdata = nuisance_prediction_data
  )
}

# 4. Examine overlap and apply the chosen bounds to external probabilities.
# CWTR uses external probabilities as supplied.
print(range(treatment_probability))
clipped <- treatment_probability < 0.01 | treatment_probability > 0.99
print(sum(clipped))
treatment_probability <- pmax(0.01, treatment_probability)
treatment_probability <- pmin(0.99, treatment_probability)

nuisance_predictions <- cwtr_nuisance(
  pi = treatment_probability,
  m = marginal_outcome,
  mu1 = positive_outcome,
  mu0 = other_outcome,
  fold_id = fold_id,
  out_of_fold = TRUE
)

# 5. Pass these predictions to each direct learner.
# Estimated probabilities belong in nuisance$pi. The propensity argument
# supplies known probabilities from a trial design.
method_names <- c("IPW", "ODRL", "AIPW")
fitted_rules <- list()

for (method_name in method_names) {
  fitted_rules[[method_name]] <- cwtr(
    outcome ~ x1 + x2,
    data = training_data,
    method = method_name,
    learner = "kernel",
    nuisance = nuisance_predictions,
    fold_id = fold_id,
    control = cwtr_control(bandwidth = 1, seed = 203)
  )
}

# 6. Evaluate on independent clusters with fresh nuisance predictions.
# CWTR uses its default regressions for evaluation here. Supply external
# evaluation predictions when the analysis needs other regression models.
policy_values <- list()

for (method_name in method_names) {
  treatment_rule <- fitted_rules[[method_name]]
  policy_values[[method_name]] <- cwtr_value(
    treatment_rule,
    newdata = evaluation_data,
    method = "AIPW"
  )
}

print(policy_values)
