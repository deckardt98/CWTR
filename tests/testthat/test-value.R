value_fixture <- function(maximize = TRUE) {
  training <- data.frame(id = seq_len(12), x = seq(-1, 1, length.out = 12),
                         treatment = rep(c(0, 1), 6))
  training$outcome <- 3 + training$x + 4 * training$treatment
  known <- cwtr_nuisance(pi = rep(0.5, 12), mu1 = 7 + training$x,
                         mu0 = 3 + training$x, out_of_fold = TRUE)
  fit <- cwtr(outcome ~ x, training, method = "AIPW", nuisance = known,
              maximize = maximize, control = cwtr_control(tree_depth = 0))
  evaluation <- data.frame(id = 101:106, x = seq(-0.8, 0.8, length.out = 6),
                           treatment = c(0, 1, 1, 0, 1, 0),
                           outcome = c(2, 11, 7, 9, 4, 8), n = c(2, 3, 4, 6, 8, 12))
  p <- c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8)
  mu1 <- 4:9
  mu0 <- 2:7
  nuisance <- cwtr_nuisance(mu1 = mu1, mu0 = mu0, out_of_fold = TRUE)
  list(fit = fit, train = training, data = evaluation, p = p,
       mu1 = mu1, mu0 = mu0, nuisance = nuisance)
}

test_that("IPW with externally estimated propensities does not report a fixed-propensity interval", {
  fixture <- value_fixture()
  nuisance <- cwtr_nuisance(pi = fixture$p, out_of_fold = TRUE)
  value <- cwtr_value(fixture$fit, fixture$data, nuisance = nuisance, method = "IPW")
  expect_true(is.finite(value$estimate))
  expect_true(is.na(value$std_error))
  expect_true(is.na(value$conf_low))
  expect_true(is.na(value$conf_high))
  expect_match(value$inference, "known assignment")
})

test_that("AIPW value and ratio influence variance use independent clusters", {
  fixture <- value_fixture()
  dat <- fixture$data
  w <- c(0, 2, 1, 4, 3, 5)
  value <- cwtr_value(fixture$fit, dat, propensity = fixture$p,
                      nuisance = fixture$nuisance, weights = w, conf_level = 0.9)
  # The fixture's constant policy chooses treatment 1. Construct its potential
  # outcome response directly using only the observations in that arm.
  response <- fixture$mu1
  treated <- dat$treatment == 1
  response[treated] <- response[treated] +
    (dat$outcome[treated] - fixture$mu1[treated]) / fixture$p[treated]
  expected <- sum(w * response) / sum(w)
  influence <- w / mean(w) * (response - expected)
  M <- nrow(dat)
  expected_se <- sqrt(sum(influence^2) / (M * (M - 1)))

  expect_equal(value$action, rep(1, M))
  expect_equal(value$response, as.numeric(response))
  expect_equal(value$estimate, expected)
  expect_equal(value$influence, influence)
  expect_equal(sum(value$influence), 0, tolerance = 1e-12)
  expect_equal(value$std_error, expected_se)
  expect_equal(value$conf_low, expected - qnorm(0.95) * expected_se)
  expect_equal(value$conf_high, expected + qnorm(0.95) * expected_se)
  expect_equal(value$n, M)
  expect_equal(value$effective_n, sum(w)^2 / sum(w^2))
})

test_that("value and uncertainty are unchanged by a common weight scale", {
  fixture <- value_fixture()
  w <- c(0, 2, 1, 4, 3, 5)
  first <- cwtr_value(fixture$fit, fixture$data, propensity = fixture$p,
                      nuisance = fixture$nuisance, weights = w)
  scaled <- cwtr_value(fixture$fit, fixture$data, propensity = fixture$p,
                       nuisance = fixture$nuisance, weights = 13 * w)
  for (nm in c("estimate", "std_error", "conf_low", "conf_high", "influence", "effective_n")) {
    expect_equal(first[[nm]], scaled[[nm]], info = nm)
  }
})

test_that("IPW value uses the selected welfare denominator", {
  fixture <- value_fixture()
  dat <- fixture$data
  response <- numeric(nrow(dat))
  treated <- dat$treatment == 1
  response[treated] <- dat$outcome[treated] / fixture$p[treated]
  cluster <- cwtr_value(fixture$fit, dat, propensity = fixture$p, method = "IPW")
  individual <- cwtr_value(fixture$fit, dat, propensity = fixture$p,
                           method = "IPW", target = "individual", size = "n")
  expect_equal(cluster$estimate, mean(response))
  expect_equal(individual$estimate, sum(dat$n * response) / sum(dat$n))
  expect_equal(individual$n, nrow(dat))
  expect_equal(individual$weights, dat$n)
  expect_false(isTRUE(all.equal(cluster$estimate, individual$estimate)))
})

test_that("minimizing outcomes retains the original scale in value evaluation", {
  fixture <- value_fixture(maximize = FALSE)
  dat <- fixture$data
  response <- fixture$mu0
  untreated <- dat$treatment == 0
  response[untreated] <- response[untreated] +
    (dat$outcome[untreated] - fixture$mu0[untreated]) / (1 - fixture$p[untreated])
  value <- cwtr_value(fixture$fit, dat, propensity = fixture$p,
                      nuisance = fixture$nuisance)
  expect_equal(value$action, rep(-1, nrow(dat)))
  expect_equal(value$response, as.numeric(response))
  expect_equal(value$estimate, mean(response))
  expect_gt(value$estimate, 0)
})

test_that("evaluation accepts a single observed arm with known nuisance means", {
  fixture <- value_fixture()
  dat <- fixture$data
  dat$treatment[] <- 0
  value <- cwtr_value(fixture$fit, dat, propensity = fixture$p,
                      nuisance = fixture$nuisance)
  expect_equal(value$response, as.numeric(fixture$mu1))
  expect_equal(value$estimate, mean(fixture$mu1))
})

test_that("overlapping and duplicate evaluation clusters are rejected", {
  fixture <- value_fixture()
  expect_error(cwtr_value(fixture$fit, fixture$train, propensity = 0.5), "overlap")
  dat <- fixture$data
  dat$id[1] <- fixture$train$id[1]
  expect_error(cwtr_value(fixture$fit, dat, propensity = fixture$p,
                          nuisance = fixture$nuisance), "overlap")
  dat <- fixture$data
  dat$id[2] <- dat$id[1]
  expect_error(cwtr_value(fixture$fit, dat, propensity = fixture$p,
                          nuisance = fixture$nuisance), "unique")
})
