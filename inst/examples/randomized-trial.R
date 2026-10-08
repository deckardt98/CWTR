# Learn and independently evaluate a common treatment rule in a randomized trial.
# Run after installing CWTR. All observations in this example are simulated.
library(CWTR)

study <- cwtr_simulate(n_clusters = 240, design = "randomized", seed = 101)
split <- cwtr_split(study$clusters, cluster = "id", proportion = 0.7, seed = 102)

# The formula lists the baseline features available when making the decision.
# A known design probability refers to treatment 1 in these simulated data.
# Reuse nuisance folds to make comparisons among methods easier to interpret.
set.seed(103)
fold_id <- sample(rep(1:5, length.out = nrow(split$train)))
methods <- c("IPW", "ODRL", "AIPW")

fits <- setNames(lapply(methods, function(method) {
  cwtr(
    outcome ~ x1 + x2,
    data = split$train,
    treatment = "treatment",
    cluster = "id",
    method = method,
    learner = "tree",
    propensity = 0.5,
    nuisance_formula = ~ x1 + x2 + n,
    fold_id = fold_id,
    control = cwtr_control(tree_depth = 2, min_leaf = 5, seed = 103)
  )
}), methods)

# The prediction is one treatment label per evaluation cluster.
recommendations <- data.frame(id = split$test$id)
for (method in methods) {
  recommendations[[method]] <- predict(fits[[method]], split$test)
}
print(head(recommendations))
print(summary(fits$ODRL))

# Evaluate every prespecified rule on independent clusters using AIPW.
# If evaluation selects a winner, use a further sample for its final interval.
values <- lapply(fits, function(fit) {
  cwtr_value(fit, newdata = split$test, propensity = 0.5, method = "AIPW")
})
print(values)

# Change the welfare target by weighting each cluster by its baseline size.
fit_individual <- cwtr(
  outcome ~ x1 + x2,
  data = split$train,
  method = "AIPW",
  propensity = 0.5,
  nuisance_formula = ~ x1 + x2 + n,
  target = "individual",
  size = "n",
  fold_id = fold_id
)
print(cwtr_value(
  fit_individual,
  newdata = split$test,
  propensity = 0.5,
  target = "individual",
  size = "n"
))

# Save a fitted rule for later use if needed.
# saveRDS(fits$ODRL, "cwtr-rule.rds")
# restored <- readRDS("cwtr-rule.rds")
# predict(restored, newdata = split$test)
