# Learn from observational assignment with external nuisance cross-fitting.
# Replace the base R regressions with your preferred prediction tools.
library(CWTR)

study <- cwtr_simulate(n_clusters = 300, design = "observational", seed = 201)
split <- cwtr_split(study$clusters, cluster = "id", proportion = 0.7, seed = 202)
training <- split$train

set.seed(203)
fold_id <- sample(rep(1:5, length.out = nrow(training)))
pi <- m <- mu1 <- mu0 <- rep(NA_real_, nrow(training))

# Each cluster's predictions come from models fitted outside its whole fold.
for (fold in sort(unique(fold_id))) {
  held_out <- fold_id == fold
  nuisance_train <- training[!held_out, ]
  nuisance_test <- training[held_out, ]

  propensity_fit <- glm(
    treatment ~ x1 + x2,
    data = nuisance_train,
    family = binomial()
  )
  marginal_fit <- lm(
    outcome ~ x1 + x2 + I(x1^2) + I(x2^2) + x1:x2 + n,
    data = nuisance_train
  )
  positive_fit <- lm(
    outcome ~ x1 + x2 + n,
    data = nuisance_train[nuisance_train$treatment == 1, ]
  )
  other_fit <- lm(
    outcome ~ x1 + x2 + n,
    data = nuisance_train[nuisance_train$treatment == 0, ]
  )

  pi[held_out] <- predict(propensity_fit, nuisance_test, type = "response")
  m[held_out] <- predict(marginal_fit, nuisance_test)
  mu1[held_out] <- predict(positive_fit, nuisance_test)
  mu0[held_out] <- predict(other_fit, nuisance_test)
}

# Inspect overlap before applying any chosen stabilization to external pi.
print(range(pi))
clipped <- pi < 0.01 | pi > 0.99
print(sum(clipped))
pi <- pmin(0.99, pmax(0.01, pi))

external <- cwtr_nuisance(
  pi = pi,
  m = m,
  mu1 = mu1,
  mu0 = mu0,
  fold_id = fold_id,
  out_of_fold = TRUE
)

# Keep estimated probabilities in nuisance$pi. The propensity argument is
# reserved for known trial probabilities and bypasses probability fitting.
methods <- c("IPW", "ODRL", "AIPW")
fits <- setNames(lapply(methods, function(method) {
  cwtr(
    outcome ~ x1 + x2,
    data = training,
    method = method,
    learner = "kernel",
    nuisance = external,
    fold_id = fold_id,
    control = cwtr_control(bandwidth = 1, seed = 203)
  )
}), methods)

print(lapply(fits, function(fit) head(predict(fit, split$test))))

# Evaluation builds new nuisance predictions on independent test clusters.
# For a real analysis, specify nuisance models adequate for confounding
# adjustment and inspect their overlap and fit on the evaluation population.
values <- lapply(fits, function(fit) {
  cwtr_value(fit, newdata = split$test, method = "AIPW")
})
print(values)
