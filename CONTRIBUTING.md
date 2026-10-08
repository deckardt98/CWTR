# Contributing to CWTR

CWTR supports research on common treatment decisions for clusters. Changes should make the statistical target explicit and help a new user complete a sound analysis with a small amount of code.

The repository accompanies an unpublished manuscript. Collaborate through the private repository, share access only with authorized collaborators, and keep manuscript sources, real study data, credentials, and generated research results outside the package. Build the documentation locally while the work remains private.

## Develop locally

Clone the repository through your authenticated GitHub environment and open its directory in R.

```r
install.packages(c("devtools", "roxygen2", "testthat", "knitr", "rmarkdown"))
devtools::load_all()
devtools::test()
devtools::check()
```

Use `devtools::document()` after changing roxygen comments. Build the vignettes with `devtools::build_vignettes()`. Run the scripts in `inst/examples` against the installed package when changing the public interface.

## Preserve the statistical contract

Each row passed to the learning engine represents an independent cluster. Aggregate member outcomes before constructing the direct learning score. Split and cross-fit by whole clusters. Keep population weights distinct from inverse treatment probabilities.

Treat IPW, ODRL, and AIPW as separate score constructions that share a policy interface. A change to ODRL centering, propensity handling, outcome direction, or treatment coding needs a test against the corresponding score identity. Compare optimizers with independent enumeration in small problems where an exact answer is available. Record numerical optimization limits in diagnostics.

Value uncertainty must reflect the evaluation design. Tests of evaluation should use clusters independent of policy selection. Nuisance cross-fitting alone does not make a training sample suitable for ordinary fixed-policy inference.

## Write documentation for the next user

Start with the question a function answers, then explain its inputs and returned objects. Define technical terms when they first become useful. Examples should run with seeded simulated data and name only the baseline features used by the rule. Explain which treatment `positive` denotes and whether larger or smaller outcomes are preferred.

Use direct prose, short paragraphs, and precise mathematical conditions. Give every displayed formula a central relationship and explain its supporting definitions afterward. Distinguish an estimated policy value from a training score, and a numerical stopping criterion from a proof of global optimization. Describe concrete limitations where they affect an analysis.

## Propose a change

Open a branch and submit a pull request to the private repository. Describe the user-visible problem, resulting behavior, and relevant validation. Include an example when adding an argument or function. Keep review discussions and any unreleased methodological detail inside the private collaboration.
