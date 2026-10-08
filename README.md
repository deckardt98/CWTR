# CWTR

**Learn one treatment decision for each cluster.**

CWTR is an R package for learning cluster-wide treatment rules from cluster randomized trials and clustered observational studies. A rule uses baseline information to recommend one of two treatments for a whole clinic, school, household, or other cluster. The package provides three direct learners, IPW, ODRL, and AIPW, through one interface.

Choose whose outcomes define success, fit a rule, and evaluate its value on independent clusters. CWTR handles cluster aggregation, nuisance cross-fitting, treatment labels, and prediction while keeping the statistical choices visible.

> This repository accompanies an unpublished research project and is private. Keep the repository and its documentation restricted to authorized collaborators until the authors approve public release.

## Install

An authorized collaborator can install from the private repository using an authenticated GitHub environment.

```r
install.packages("remotes")
remotes::install_github("deckardt98/CWTR")
```

The GitHub CLI provides another route if it is already authenticated.

```sh
gh repo clone deckardt98/CWTR
R CMD INSTALL CWTR
```

Authentication stays in your local credential manager or authenticated environment. Keep credentials out of scripts and the repository.

## Fit your first rule

This example creates a randomized study, reserves clusters for evaluation, and fits ODRL with a small decision tree. `propensity = 0.5` supplies the known chance of receiving treatment 1.

```r
library(CWTR)

study <- cwtr_simulate(n_clusters = 180, design = "randomized", seed = 42)
split <- cwtr_split(study$clusters, cluster = "id", proportion = 0.7, seed = 42)

fit <- cwtr(
  outcome ~ x1 + x2,
  data = split$train,
  treatment = "treatment",
  cluster = "id",
  method = "ODRL",
  learner = "tree",
  propensity = 0.5
)

summary(fit)
predict(fit, newdata = split$test)

cwtr_value(
  fit,
  newdata = split$test,
  treatment = "treatment",
  outcome = "outcome",
  propensity = 0.5
)
```

`predict()` returns treatment labels in the original coding. `cwtr_value()` estimates the mean outcome if the evaluation population followed the fitted rule, using AIPW by default. The reported uncertainty uses clusters as the independent units. Larger outcomes are preferred by default. Set `maximize = FALSE` when a smaller outcome is better.

The policy formula contains only features available when making a treatment decision. The simulated data also contain true nuisance functions for demonstrations. Use explicit formulas such as `outcome ~ x1 + x2` to keep these truth columns out of the fitted rule.

## Choose a direct learner

All three methods convert each cluster into a signed score. Its sign favors one treatment, and its magnitude measures how much that cluster contributes to the learning objective.

| Method | What enters the cluster score | Practical interpretation |
| --- | --- | --- |
| `"IPW"` | Outcome and treatment assignment probability | Direct inverse probability weighting. Use the trial's known assignment probabilities when available. |
| `"ODRL"` | Treatment residual multiplied by outcome residual | Orthogonal double residual learning. Avoids inverse probability weights and emphasizes profiles with stronger treatment overlap. |
| `"AIPW"` | Treatment-specific outcome predictions and inverse weighted residuals | Augmented inverse probability weighting. Compares rules using an estimate of the chosen policy value. |

Switch methods with one argument. Reusing folds makes the comparison easier to interpret.

```r
set.seed(20)
fold_id <- sample(rep(1:5, length.out = nrow(split$train)))
methods <- c("IPW", "ODRL", "AIPW")

fits <- setNames(lapply(methods, function(method) {
  cwtr(
    outcome ~ x1 + x2,
    data = split$train,
    method = method,
    propensity = 0.5,
    fold_id = fold_id
  )
}), methods)

recommendations <- lapply(fits, predict, newdata = split$test)
```

AIPW and ODRL have orthogonal population score comparisons. Under the paper's identification and regularity conditions, their nuisance bias has a product form. AIPW requires the assignment function or both arm-specific outcome means to be correct. ODRL requires the assignment function or the marginal outcome mean to be correct. With varying treatment probabilities, ODRL's additional overlap weighting can produce a different best rule within a restricted policy class. The methods vignette explains this distinction and the centering needed for identical empirical AIPW and ODRL fits under constant randomization.

## Choose the population target

The target determines how cluster means contribute to learning and evaluation.

| Target | Arguments | Question answered by its policy value |
| --- | --- | --- |
| Typical cluster | `target = "cluster"` | What is the mean cluster outcome when every cluster has equal weight? |
| Typical individual | `target = "individual", size = "n"` | What is the mean member outcome when clusters contribute in proportion to their size? |
| Prespecified weighted population | `target = "cluster", weights = "target_weight"` | What is the mean outcome under these nonnegative baseline population weights? |

```r
fit_individual <- cwtr(
  outcome ~ x1 + x2,
  data = split$train,
  method = "AIPW",
  propensity = 0.5,
  target = "individual",
  size = "n"
)

cwtr_value(
  fit_individual,
  newdata = split$test,
  propensity = 0.5,
  target = "individual",
  size = "n"
)
```

State the evaluation target explicitly. A rule learned for one target can also be evaluated for another. Cluster and individual weighting share the unrestricted optimal rule under the paper's assumptions, but their fitted rules can differ because the available policy class and data are finite. Size and custom weights must describe the population before treatment.

## Start with your own data

`cwtr()` uses one row per cluster, with the cluster's mean outcome, common treatment, and baseline features. Cluster identifiers should be unique across the study, including the training and evaluation sets. Specify the column names in `treatment`, `cluster`, and the formula. Use `positive` to name the treatment corresponding to the internal action `+1` when the treatment labels need an explicit ordering.

If your data have one row per member, aggregate them first.

```r
clusters <- cwtr_aggregate(
  study$members,
  cluster = "id",
  treatment = "treatment",
  outcome = "outcome",
  cluster_covariates = c("x1", "x2")
)

head(clusters)
```

Aggregation returns `id`, `treatment`, `outcome`, and `n`, followed by the requested baseline features. Add `member_covariates` to summarize member profiles by means and standard deviations. Every member of a cluster must have the same observed treatment. All members stay together when data are split or nuisance models are cross-fitted.

## Supply the study design and nuisance models

For a randomized trial, supply its known treatment probability through `propensity`, either as a single number or as a vector aligned with the data rows. These probabilities refer to the treatment selected by `positive`. Known probabilities are used as supplied.

For observational data, leaving `propensity = NULL` fits a logistic regression within each nuisance training fold. The default outcome nuisance models are linear regressions. Use `nuisance_formula` to make those regressions richer while keeping the treatment rule easy to explain.

```r
observed <- cwtr_simulate(n_clusters = 180, design = "observational", seed = 8)

fit_observed <- cwtr(
  outcome ~ x1 + x2,
  data = observed$clusters,
  method = "AIPW",
  nuisance_formula = ~ x1 + x2 + I(x1^2) + x1:x2 + n,
  folds = 5
)
```

The default nuisance models provide a simple starting point. For flexible regression, use your preferred modeling tools to produce predictions for clusters excluded from nuisance training, then pass them through `cwtr_nuisance(..., out_of_fold = TRUE)`. ODRL uses `m`, the predicted marginal mean outcome. AIPW uses `mu1` and `mu0`, the predicted means under the positive and other treatment. Internally estimated probabilities are clipped to `propensity_bounds`, which defaults to `c(0.01, 0.99)`; fitting diagnostics report clipping. External probabilities are used as supplied and must lie strictly between zero and one. Inspect overlap and reconsider the model or target when clipping is frequent.

## Choose how the rule is represented

The `method` selects the statistical score. The `learner` selects the family of treatment rules.

| Learner | Representation and fitting |
| --- | --- |
| `"tree"` | Small decision trees. Searches the candidate cutpoints up to depth two; the default retains up to 20 cutpoints per feature at each node. |
| `"kernel"` | Smooth Gaussian kernel score. Fits a bounded hinge objective over a unit ball in its kernel function space. |
| `"linear"` | Affine decision boundary. One-feature rules use threshold enumeration; multiple features require the optional `highs` package. |
| `"neural"` | One hidden ReLU layer with a bounded output. Uses penalized numerical optimization with reproducible multiple starts. |

```r
fit_smooth <- cwtr(
  outcome ~ x1 + x2,
  data = split$train,
  method = "ODRL",
  learner = "kernel",
  propensity = 0.5,
  control = cwtr_control(bandwidth = 1)
)
```

Tune complexity on development clusters and reserve a final evaluation sample for the chosen rule. The package exposes controls and optimization diagnostics; it does not automatically choose a learner or tune its complexity. Prediction scores describe the decision function, not a probability or a treatment effect.

## Learn more

Read the [getting started guide](vignettes/getting-started.Rmd) and [methods guide](vignettes/methods.Rmd) in the private repository. To make the guides available through R, install with `build_vignettes = TRUE` in an environment with `knitr`, `rmarkdown`, and Pandoc, such as RStudio. Then open them with the following commands.

```r
vignette("getting-started", package = "CWTR")
vignette("methods", package = "CWTR")
help(package = "CWTR")
```

- The getting started vignette walks through data preparation, fitting, treatment labels, targets, external nuisance predictions, and independent evaluation.
- The methods vignette connects the estimand, three learning scores, cross-fitting, policy optimization, and value uncertainty.
- The `inst/examples` directory contains complete scripts for a randomized trial, observational data with external cross-fitting, and aggregation of member data.

The package develops the common cluster decision framework of the accompanying unpublished manuscript. The earlier [`odrlITR`](https://github.com/deckardt98/odrlITR) project informed the implementation. The package examples use simulated data, and manuscript files and study data are maintained outside this repository.
