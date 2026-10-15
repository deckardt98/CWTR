# A guide to the CWTR code

The implementation follows the statistical analysis. Prepare one observation per cluster, obtain nuisance predictions, compute a cluster score, and fit a treatment rule. Evaluate the resulting rule on separate clusters.

Start with `cwtr()` to see how those steps fit together. Then read the calculation you want to understand. Public functions have ordinary names such as `cwtr_score()`; internal helpers begin with `.cwtr_`.

## Read the main path first

| Read | What to look for |
| --- | --- |
| [R/fit.R](R/fit.R) | `cwtr()` coordinates data preparation, nuisance prediction, score construction, and policy fitting. |
| [R/nuisance.R](R/nuisance.R) | `cwtr_score()` contains the IPW, ODRL, and AIPW formulas. Read this before the fitting helpers. |
| [R/nuisance.R](R/nuisance.R) | `.cwtr_resolve_nuisance()` obtains the predictions needed by the selected method. Its loop fits on other folds and predicts the held-out fold. |
| [R/policy.R](R/policy.R) | `.cwtr_fit_policy()` passes the cluster scores to the selected policy learner. `.cwtr_predict_policy()` applies the learned rule to new features. |
| [R/methods.R](R/methods.R) | `predict.cwtr_fit()` returns treatment labels, actions, or decision scores. The summary methods explain a fitted object. |
| [R/value.R](R/value.R) | `cwtr_value()` computes the estimated outcome under the rule and its cluster-level uncertainty. |

In `nuisance.R`, `.cwtr_folds()` assigns folds and `.cwtr_regress()` fits one regression and predicts new rows. `cwtr_nuisance()` is the public container for predictions supplied by another regression tool.

Data preparation lives in [R/data.R](R/data.R). Read `cwtr_aggregate()` for member-to-cluster averaging, `cwtr_split()` for a split that preserves clusters, and `cwtr_simulate()` for a small reproducible study. [R/utils.R](R/utils.R) handles treatment coding, population weights, and the feature matrix constructed from a formula.

## Follow one fit in R

```r
library(CWTR)

study <- cwtr_simulate(n_clusters = 120, seed = 17)
data_split <- cwtr_split(study$clusters, seed = 18)
training_data <- data_split$train
evaluation_data <- data_split$test

treatment_rule <- cwtr(
  outcome ~ x1 + x2,
  data = training_data,
  method = "ODRL",
  learner = "tree",
  propensity = 0.5
)
```

For this fit, the treatment probabilities are known. The nuisance stage estimates the marginal outcome mean, the score stage multiplies treatment and outcome residuals, and the policy stage fits a tree to those scores.

The returned object keeps the steps available for inspection.

| Object component | Contents |
| --- | --- |
| `treatment_rule$nuisance` | Predictions, fold identifiers, and nuisance fitting diagnostics |
| `treatment_rule$score` | Constructed learning scores, their signs, magnitudes, and scaling |
| `treatment_rule$policy` | The fitted policy and optimizer diagnostics |
| `treatment_rule$training` | Training recommendations, population weights, and empirical criterion |
| `treatment_rule$treatment_map` | Correspondence between original labels and internal actions |

## Inspect the cluster scores

The constructed score says how a training cluster contributes to learning. Its sign favors one treatment and its magnitude gives the cost of the opposite choice.

```r
score_table <- data.frame(
  cluster = training_data$id,
  observed_treatment = training_data$treatment,
  observed_outcome = training_data$outcome,
  predicted_outcome = treatment_rule$nuisance$m,
  learning_score = treatment_rule$score$raw
)
head(score_table)
```

For the ODRL fit above, the following calculation reproduces the raw score. It uses the package's internal signed treatment coding.

```r
observed_action <- ifelse(training_data$treatment == 1, 1, -1)
predicted_probability <- treatment_rule$nuisance$pi
predicted_outcome <- treatment_rule$nuisance$m
population_weight <- treatment_rule$training$weights

treatment_mean <- 2 * predicted_probability - 1
treatment_residual <- observed_action - treatment_mean
outcome_residual <- training_data$outcome - predicted_outcome
odrl_score <- population_weight * treatment_residual * outcome_residual

all.equal(odrl_score, treatment_rule$score$raw)
```

`cwtr_score()` performs this calculation for ODRL and the corresponding calculations for IPW and AIPW. When `maximize = FALSE`, `cwtr()` reverses the constructed score before policy fitting so the learner prefers lower outcomes.

## Inspect the cross-fitting folds

```r
fold_id <- treatment_rule$nuisance$fold_id
table(fold_id)

first_fold <- sort(unique(fold_id))[1]
held_out <- fold_id == first_fold

held_out_clusters <- training_data$id[held_out]
nuisance_training_clusters <- training_data$id[!held_out]

head(held_out_clusters)
head(nuisance_training_clusters)
```

For this fold, the outcome regression is fitted using `nuisance_training_clusters` and predicts `held_out_clusters`. The nuisance loop repeats the calculation for each fold and puts predictions back in the original row order. This is the structure to retain when substituting another regression method.

The [external cross-fitting example](inst/examples/observational-crossfit.R) spells out the full loop with logistic and linear regressions. Its descriptive prediction names are mapped to the `pi`, `m`, `mu1`, and `mu0` arguments of `cwtr_nuisance()` at the end.

## Inspect the fitted rule

```r
summary(treatment_rule)

recommended_treatment <- predict(treatment_rule, newdata = evaluation_data)
decision_score <- predict(treatment_rule, newdata = evaluation_data, type = "score")

prediction_table <- data.frame(
  cluster = evaluation_data$id,
  decision_score = decision_score,
  recommended_treatment = recommended_treatment
)
head(prediction_table)
```

Two kinds of scores appear in the implementation. The **learning score** is computed from a training cluster's treatment, outcome, and nuisance predictions. The **decision score** is the function learned from baseline features and used to recommend treatment for a new cluster. The policy stage connects them by favoring decisions aligned with the learning scores.

## Read one policy learner at a time

| File | Main function and idea |
| --- | --- |
| [R/policy-tree.R](R/policy-tree.R) | `.cwtr_policy_tree_fit()` searches small trees over candidate cutpoints. |
| [R/policy-kernel.R](R/policy-kernel.R) | `.cwtr_policy_kernel_fit()` constructs the bounded Gaussian kernel score. |
| [R/policy-threshold.R](R/policy-threshold.R) | `.cwtr_policy_threshold_fit()` enumerates one-feature thresholds and constant decisions. |
| [R/policy-linear.R](R/policy-linear.R) | `.cwtr_policy_linear_fit()` uses the optional HiGHS solver for a multivariable affine rule. |
| [R/policy-neural.R](R/policy-neural.R) | `.cwtr_policy_neural_fit()` fits a bounded network from several initializations. `.cwtr_policy_neural_objective()` gives its objective and gradient. |
| [R/control.R](R/control.R) | `cwtr_control()` documents the settings for each learner. |

The tree and threshold searches are good starting points because the candidate decisions can be followed directly. The kernel and neural learners use bounded decision scores. All three direct learning methods can use any of these policy learners because they supply the same kind of signed cluster score.

## Finish with value evaluation

```r
policy_value <- cwtr_value(
  treatment_rule,
  newdata = evaluation_data,
  propensity = 0.5
)
policy_value

head(policy_value$response)
head(policy_value$influence)
```

In `value.R`, follow the recommended actions, augmented outcomes, weighted mean, and influence values in that order. The estimate describes the mean outcome under the rule. The influence values support its cluster-level standard error. Evaluation clusters are independent of policy development, including selection of features and tuning parameters.

The fitted object retains training records. Keep saved objects under the study's permissions for access to data, and keep this unpublished package within the private collaboration.
