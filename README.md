# CWTR

**Learn one treatment decision for a whole cluster.**

CWTR helps researchers learn which clinics, schools, households, or other groups should receive a treatment. It uses baseline characteristics to recommend one of two treatments for everyone in each cluster. Three direct learning methods, IPW, ODRL, and AIPW, share the same fitting and prediction interface.

This package accompanies *Estimating optimal cluster-wide treatment rules* by Jiaqi Tong and Fan Li. The [methods guide](vignettes/methods.Rmd) describes the estimators, and the [worked examples](inst/examples) use simulated data.

## Install

To install CWTR from GitHub, run

```r
install.packages("remotes")
remotes::install_github("deckardt98/CWTR")
```

## Reproduce the examples

Run the following commands from the root of a downloaded copy of this repository after installing CWTR.

```r
source("inst/examples/randomized-trial.R", echo = TRUE)
source("inst/examples/observational-crossfit.R", echo = TRUE)
source("inst/examples/member-data.R", echo = TRUE)
```

The first example compares all three methods on the same simulated trial. The second uses cross-fitted nuisance predictions in an observational study. The third starts with individual records and constructs cluster summaries.

## Try a complete analysis

This example creates a randomized study, learns a rule from some clusters, and evaluates it on the remaining clusters. The known probability of treatment 1 is `0.5`.

```r
library(CWTR)

study <- cwtr_simulate(n_clusters = 180, seed = 42)
data_split <- cwtr_split(study$clusters, seed = 42)

treatment_rule <- cwtr(
  outcome ~ x1 + x2,
  data = data_split$train,
  propensity = 0.5
)

recommendations <- predict(treatment_rule, newdata = data_split$test)
head(recommendations)

policy_value <- cwtr_value(
  treatment_rule,
  newdata = data_split$test,
  propensity = 0.5
)
policy_value
```

Each prediction is a treatment label, `0` or `1` here, for an entire cluster. The value estimate is the mean outcome expected if the evaluation population followed this rule. It is reported in the outcome's original units, with a standard error and confidence interval based on independent clusters.

The defaults fit ODRL with a small decision tree and give each cluster equal weight. Larger outcomes are preferred. To see the learned tree and a short fitting summary, run `summary(treatment_rule)`.

## Understand the two main choices

A **method** determines how observed treatments, outcomes, and fitted regressions contribute to learning. A **learner** determines the form of the treatment rule. You can change either argument independently.

| `method` | How it learns from a cluster |
| --- | --- |
| `"IPW"` | Inverse probability weighting uses the observed outcome and the probability of its treatment. |
| `"ODRL"` | Orthogonal double residual learning multiplies a treatment residual by an outcome residual. |
| `"AIPW"` | Augmented inverse probability weighting combines outcome predictions under both treatments with weighted residuals. |

```r
aipw_rule <- cwtr(
  outcome ~ x1 + x2,
  data = data_split$train,
  method = "AIPW",
  learner = "tree",
  propensity = 0.5
)
```

| `learner` | Form of the rule |
| --- | --- |
| `"tree"` | A short sequence of threshold decisions, with depth at most two. |
| `"kernel"` | A smooth decision boundary from a Gaussian kernel. |
| `"linear"` | An affine boundary. Multiple features require the optional `highs` package. |
| `"neural"` | A nonlinear boundary from a neural network with one hidden layer. |

ODRL gives greater emphasis to profiles where both treatments are well represented. When treatment probabilities vary, this can affect the best rule within a chosen policy class. The [methods guide](vignettes/methods.Rmd) explains the score formulas, robustness properties, and fitting algorithms.

## Use your own data

Supply one row per cluster. The outcome should be the arithmetic mean of its members' outcomes, and each formula predictor should be available before treatment. Keep cluster identifiers unique across the study.

| Argument | What to supply |
| --- | --- |
| `formula` | The cluster mean outcome and baseline predictors, such as `outcome ~ age_mean + clinic_size`. |
| `treatment` | The treatment column name. The default is `"treatment"`. |
| `cluster` | The cluster identifier column. A column named `id` is recognized automatically. |
| `propensity` | A known trial probability, as a number, column name, or vector. Leave it unset to estimate assignment probabilities. |
| `positive` | The label for the treatment whose probability is supplied, such as `"program"`. Numeric 0/1 treatment uses 1. |
| `maximize` | Use `TRUE` for larger outcomes being better, or `FALSE` for outcomes such as costs or symptom burden. |
| `target` | Use `"cluster"` for equal cluster weights or `"individual"` to weight clusters by size. |
| `size` | The baseline cluster-size column, such as `"n"`, for the individual target. |

If you have one row per member, aggregate the records first.

```r
cluster_data <- cwtr_aggregate(
  study$members,
  cluster = "id",
  treatment = "treatment",
  outcome = "outcome",
  cluster_covariates = c("x1", "x2"),
  member_covariates = "member_x"
)
head(cluster_data)
```

This returns the cluster mean outcome, common treatment, size, and requested baseline features. Member characteristics become summaries such as `member_x_mean` and `member_x_sd` that can be used in the treatment rule. The [member data example](inst/examples/member-data.R) shows the complete workflow.

## Decide whose outcomes receive equal weight

The cluster target describes a typical cluster. The individual target describes a typical member by giving larger clusters proportionally more weight. For the latter, specify the target in both fitting and evaluation.

```r
individual_rule <- cwtr(
  outcome ~ x1 + x2,
  data = data_split$train,
  method = "AIPW",
  propensity = 0.5,
  target = "individual",
  size = "n"
)

cwtr_value(
  individual_rule,
  newdata = data_split$test,
  propensity = 0.5,
  target = "individual",
  size = "n"
)
```

A rule can also be evaluated under a different target from the one used to learn it. Custom nonnegative baseline population weights are available through `weights` with `target = "cluster"`.

## Adjust the regressions when needed

The package fits assignment and outcome regressions as intermediate steps. These are called **nuisance models**. By default, it uses logistic regression for an unknown treatment probability and linear regression for outcomes. Each cluster receives predictions from models trained on other folds of clusters, a procedure called **cross-fitting**.

Use `nuisance_formula` to give these regressions more baseline information while keeping the treatment rule simple. For other regression tools, supply held-out predictions through `cwtr_nuisance()`. The [observational example](inst/examples/observational-crossfit.R) shows each step with base R.

Choose features and tuning parameters using development clusters, then evaluate the chosen rule on independent clusters. The [getting started guide](vignettes/getting-started.Rmd) explains the data split, output, and modeling choices in more detail.

## Find your next step

| I want to | Start here |
| --- | --- |
| Walk through an analysis | [Getting started](vignettes/getting-started.Rmd) |
| Understand the statistical methods | [Methods guide](vignettes/methods.Rmd) |
| Read or modify the implementation | [Code guide](CODE_GUIDE.md) |
| Compare IPW, ODRL, and AIPW in a trial | [Randomized trial example](inst/examples/randomized-trial.R) |
| Use my own nuisance regressions | [Observational example](inst/examples/observational-crossfit.R) |
| Work from member records | [Member data example](inst/examples/member-data.R) |

Use `help(package = "CWTR")` for the function reference. To open the guides with `vignette("getting-started", package = "CWTR")`, install with `build_vignettes = TRUE` and have `knitr`, `rmarkdown`, and Pandoc available.

The earlier [`odrlITR`](https://github.com/deckardt98/odrlITR) package informed this implementation. The paper’s simulation scripts, school data, and application-specific analysis code are maintained separately.
