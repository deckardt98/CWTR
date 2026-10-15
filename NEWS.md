# CWTR 0.1.1

- Reorganize fitting, score construction, and value evaluation into readable statistical steps.
- Give each policy algorithm its own source file and explain the main calculations.
- Add a code guide for following a fit, inspecting its scores, and understanding its folds.
- Simplify the README, tutorials, examples, and function help while preserving the existing interface and methods.

# CWTR 0.1.0

Initial private development release.

- Learn cluster-wide treatment rules with IPW, ODRL, and AIPW through `cwtr()`.
- Fit decision tree, Gaussian kernel, affine, and neural policy representations.
- Choose cluster, individual, or prespecified weighted population targets.
- Aggregate member data, retain whole clusters in data splits, and cross-fit nuisance predictions.
- Use known randomization probabilities or estimated observational propensities.
- Supply external nuisance predictions from preferred regression tools.
- Evaluate a learned rule on independent clusters with IPW or AIPW value estimation.
- Follow complete simulated examples and two detailed vignettes.
