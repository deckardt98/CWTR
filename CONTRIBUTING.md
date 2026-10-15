# Contributing to CWTR

CWTR is research software for learning one treatment decision per cluster. Favor code that another researcher can read, check against the statistical formulas, and adapt for an analysis.

This repository accompanies an unpublished manuscript. Keep contributions and review discussions within the private collaboration. Manuscript files, study data, and credentials belong outside the package repository.

## Start with a small example

Read the [code guide](CODE_GUIDE.md), then run the example closest to your change. Use descriptive variable names and one logical step per line. Comment on the statistical role of a calculation or a choice that would otherwise be hard to understand. Keep a helper function when it makes that calculation easier to follow.

The fitting sequence is preparation, nuisance prediction, cluster score construction, and policy fitting. Preserve that sequence in the implementation and its explanation. Each learning observation is a whole cluster, its outcome is the arithmetic member mean, and its population weight is distinct from the probability of its observed treatment.

## Check a change locally

From the package directory, run

```r
devtools::load_all()
devtools::test()
devtools::check()
```

After changing function documentation, run `devtools::document()`. After changing an example or the public interface, run the affected script in `inst/examples` against the installed package. Use `devtools::build_vignettes()` to check the guides.

Tests should answer a useful question about the change. For a score calculation, compare with its mathematical identity. For an optimizer, compare a small problem with direct enumeration. For a prediction change, check that a saved and reloaded rule gives the same recommendations. Keep tests focused on behavior that a researcher relies on.

## Explain the result

Describe the question a function answers, the data it expects, and what its output means. Introduce technical terms when they become useful. Use seeded simulations and explicit baseline formulas in examples. Distinguish the score used to fit a rule from its value on independent evaluation clusters.

Submit a pull request to the private repository with the problem, the resulting behavior, and the checks performed. Include a short example for a new argument or function.
