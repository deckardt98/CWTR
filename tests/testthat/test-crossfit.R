test_that("held-out outcomes cannot enter their nuisance predictions", {
  n <- 36
  dat <- data.frame(x = seq(-1, 1, length.out = n),
                    a = rep(c(0, 1), length.out = n))
  dat$y <- 1 + dat$x + dat$a * (dat$x - 0.1) + sin(seq_len(n)) / 3
  fold <- rep(seq_len(3), length.out = n)
  heldout <- fold == 2
  changed <- dat
  changed$y[heldout] <- changed$y[heldout] + seq_len(sum(heldout)) * 100

  fit <- cwtr(y ~ x, data = dat, treatment = "a", method = "AIPW",
              learner = "tree", propensity = 0.5, folds = 3, fold_id = fold)
  perturbed <- cwtr(y ~ x, data = changed, treatment = "a", method = "AIPW",
                    learner = "tree", propensity = 0.5, folds = 3, fold_id = fold)
  expect_equal(fit$nuisance$fold_id, fold)
  for (name in c("pi", "mu1", "mu0")) {
    expect_equal(fit$nuisance[[name]][heldout],
                 perturbed$nuisance[[name]][heldout], info = name)
  }

  odrl <- cwtr(y ~ x, data = dat, treatment = "a", method = "ODRL",
               learner = "tree", propensity = 0.5, folds = 3, fold_id = fold)
  odrl_changed <- cwtr(y ~ x, data = changed, treatment = "a", method = "ODRL",
                       learner = "tree", propensity = 0.5, folds = 3,
                       fold_id = fold)
  expect_equal(odrl$nuisance$m[heldout], odrl_changed$nuisance$m[heldout])
})

test_that("supplied folds are used consistently for every learner", {
  n <- 24
  dat <- data.frame(x = seq(-1, 1, length.out = n),
                    a = rep(c(0, 1), length.out = n))
  dat$y <- dat$x + 2 * dat$a * dat$x + cos(seq_len(n)) / 4
  fold <- rep(seq_len(3), length.out = n)
  for (method in c("IPW", "ODRL", "AIPW")) {
    fit <- cwtr(y ~ x, data = dat, treatment = "a", method = method,
                learner = "tree", propensity = 0.003, folds = 3, fold_id = fold)
    # Known allocation is preserved even beyond the estimated-propensity bounds.
    expect_equal(fit$nuisance$pi, rep(0.003, n))
    expect_equal(fit$nuisance$fold_id, fold)
  }
})

test_that("estimated propensity also excludes a whole held-out fold", {
  n <- 36
  dat <- data.frame(x = seq(-1, 1, length.out = n),
                    a = rep(c(0, 1), length.out = n))
  dat$y <- dat$x + dat$a + sin(seq_len(n)) / 5
  fold <- rep(seq_len(3), length.out = n)
  heldout <- fold == 1
  changed <- dat
  changed$a[heldout] <- 1 - changed$a[heldout]

  fit <- cwtr(y ~ x, data = dat, treatment = "a", method = "IPW",
              learner = "tree", folds = 3, fold_id = fold)
  perturbed <- cwtr(y ~ x, data = changed, treatment = "a", method = "IPW",
                    learner = "tree", folds = 3, fold_id = fold)
  expect_equal(fit$nuisance$pi[heldout], perturbed$nuisance$pi[heldout])
})

test_that("invalid fold assignments are rejected", {
  dat <- data.frame(y = seq_len(12), a = rep(c(0, 1), 6), x = seq_len(12))
  expect_error(cwtr(y ~ x, data = dat, treatment = "a", fold_id = rep(1, 12)))
  expect_error(cwtr(y ~ x, data = dat, treatment = "a", fold_id = rep(1:3, 3)))
})

test_that("outcome direction changes scores while nuisances retain their scale", {
  n <- 24
  dat <- data.frame(x = seq(-1, 1, length.out = n),
                    a = rep(c(0, 1), length.out = n))
  dat$y <- 10 + dat$x + 2 * dat$a + sin(seq_len(n)) / 4
  fold <- rep(seq_len(3), length.out = n)
  for (method in c("IPW", "ODRL", "AIPW")) {
    larger <- cwtr(y ~ x, data = dat, treatment = "a", method = method,
                   propensity = 0.5, fold_id = fold, maximize = TRUE)
    smaller <- cwtr(y ~ x, data = dat, treatment = "a", method = method,
                    propensity = 0.5, fold_id = fold, maximize = FALSE)
    expect_equal(smaller$nuisance, larger$nuisance)
    expect_equal(smaller$score$raw, -larger$score$raw)
  }
})
