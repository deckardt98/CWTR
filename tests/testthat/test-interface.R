test_that("member aggregation preserves cluster order and baseline summaries", {
  members <- data.frame(id = c("b", "a", "b", "c", "a"),
    treatment = factor(c("usual", "new", "usual", "new", "new")),
    outcome = c(2, 1, 6, 7, 5),
    region = factor(c("west", "east", "west", "north", "east")),
    age = c(10, 20, 30, 50, 40))
  aggregated <- cwtr_aggregate(members, "id", "treatment", "outcome",
    cluster_covariates = "region", member_covariates = "age",
    summaries = c("mean", "sd", "min", "max"))
  expect_equal(aggregated$id, c("b", "a", "c"))
  expect_equal(aggregated$n, c(2L, 2L, 1L))
  expect_equal(aggregated$outcome, c(4, 3, 7))
  expect_equal(aggregated$age_mean, c(20, 30, 50))
  expect_equal(aggregated$age_sd, c(sqrt(200), sqrt(200), 0))
  expect_equal(aggregated$age_min, c(10, 20, 50))
  expect_equal(aggregated$age_max, c(30, 40, 50))
  expect_s3_class(aggregated$treatment, "factor")
  expect_s3_class(aggregated$region, "factor")
})

test_that("aggregation rejects inconsistent and incomplete member records", {
  members <- data.frame(id = c(1, 1, 2, 2), treatment = c(0, 0, 1, 1),
                        outcome = 1:4, region = c("a", "a", "b", "b"), age = 20:23)
  mixed <- members
  mixed$treatment[2] <- 1
  expect_error(cwtr_aggregate(mixed, "id", "treatment", "outcome"), "varies within")
  mixed <- members
  mixed$region[2] <- "b"
  expect_error(cwtr_aggregate(mixed, "id", "treatment", "outcome",
    cluster_covariates = "region"), "varies within")
  incomplete <- members
  incomplete$outcome[1] <- NA
  expect_error(cwtr_aggregate(incomplete, "id", "treatment", "outcome"), "missing")
  incomplete <- members
  incomplete$age[1] <- Inf
  expect_error(cwtr_aggregate(incomplete, "id", "treatment", "outcome",
    member_covariates = "age"), "finite")
  expect_error(cwtr_aggregate(members, "id", "treatment", "outcome",
    cluster_covariates = "id"), "distinct")
  members$n <- 5
  expect_error(cwtr_aggregate(members, "id", "treatment", "outcome",
    cluster_covariates = "n"), "conflict")
  expect_error(cwtr_aggregate(members, "id", "treatment", "outcome",
    member_covariates = "region"), "finite numeric")
})

test_that("formulas preserve transformations, factors, and training encodings", {
  dat <- data.frame(id = seq_len(24), x = seq(-2, 2, length.out = 24),
    region = factor(rep(c("east", "west", "north"), 8)),
    treatment = rep(c(0, 1), 12))
  dat$outcome <- 2 + dat$x + dat$treatment * dat$x
  fit <- cwtr(outcome ~ poly(x, 2) + region + x:region, dat,
    method = "IPW", learner = "kernel", propensity = 0.5)
  expect_equal(predict(fit, dat, type = "score"), predict(fit, type = "score"))
  expect_equal(predict(fit, dat[, c("region", "x")], type = "action"),
               predict(fit, type = "action"))
  new <- data.frame(x = c(-0.8, 0.8), region = factor(c("west", "east")))
  expect_length(predict(fit, new), 2)
  expect_equal(predict(fit, new, type = "score")[1],
               predict(fit, new[1, , drop = FALSE], type = "score"))
  expect_error(predict(fit, data.frame(x = 0, region = "south")), "new level")
  expect_error(predict(fit, data.frame(x = NA_real_, region = "west")), "missing")
  expect_error(predict(fit, data.frame(region = "west")))
})

test_that("serialized fits preserve decisions without outcomes or treatment", {
  dat <- cwtr_simulate(36, seed = 10)$clusters
  fit <- cwtr(outcome ~ I(x1^2) + x2, dat, method = "IPW", propensity = 0.5,
              learner = "kernel")
  restored <- unserialize(serialize(fit, NULL))
  baseline <- dat[seq_len(8), c("x2", "x1")]
  expect_equal(predict(restored, baseline), predict(fit, baseline))
  expect_equal(predict(restored, baseline, type = "score"),
               predict(fit, baseline, type = "score"))
  expect_equal(fitted(restored), predict(restored))
  expect_length(predict(restored, baseline[FALSE, ]), 0)
  expect_equal(predict(restored, baseline[1, , drop = FALSE]), predict(fit, baseline)[1])
  duplicated <- data.frame(x1 = 0.1, x1 = 2, x2 = 0, check.names = FALSE)
  expect_error(predict(restored, duplicated), "unique")
})

test_that("treatment labels round-trip through positive-arm mapping", {
  dat <- data.frame(x = seq(-1, 1, length.out = 20), treatment = rep(c(0, 1), 10))
  dat$outcome <- dat$treatment * ifelse(dat$x > 0, 2, -2)
  fit <- cwtr(outcome ~ x, dat, method = "IPW", learner = "linear", propensity = 0.5)
  action <- predict(fit, type = "action")
  expect_equal(predict(fit), (action + 1) / 2)
  dat$treatment <- factor(ifelse(dat$treatment == 1, "active", "usual"),
                          levels = c("active", "usual"))
  labeled <- cwtr(outcome ~ x, dat, method = "IPW", learner = "linear",
                  propensity = 0.5, positive = "active")
  expect_equal(predict(labeled, type = "action"), action)
  expect_s3_class(predict(labeled), "factor")
  expect_equal(as.character(predict(labeled)), ifelse(action == 1, "active", "usual"))
  expect_equal(labeled$treatment_map$positive, "active")
  dat$treatment <- dat$treatment == "active"
  logical_fit <- cwtr(outcome ~ x, dat, method = "IPW", learner = "linear", propensity = 0.5)
  expect_type(predict(logical_fit), "logical")
  expect_equal(predict(logical_fit), action == 1)
})

test_that("one-row-per-cluster requirements and baseline availability are enforced", {
  dat <- cwtr_simulate(20, seed = 1)$clusters
  repeated <- rbind(dat, dat[1, ])
  expect_error(cwtr(outcome ~ x1, repeated, method = "IPW", propensity = 0.5), "one row per cluster")
  expect_error(cwtr(outcome ~ x1, dat[1, ], method = "IPW", propensity = 0.5), "at least two")
  expect_error(cwtr(outcome ~ treatment + x1, dat, method = "IPW", propensity = 0.5), "Exclude")
  expect_error(cwtr(outcome ~ id + x1, dat, method = "IPW", propensity = 0.5), "Exclude")
  expect_error(cwtr(outcome ~ I(outcome) + x1, dat, method = "IPW", propensity = 0.5))
  expect_error(cwtr(log(outcome + 20) ~ I(outcome) + x1, dat,
    method = "IPW", propensity = 0.5))
  baseline <- dat[, c("id", "treatment", "outcome", "x1", "x2")]
  dot <- cwtr(outcome ~ ., baseline, method = "IPW", propensity = 0.5)
  expect_setequal(dot$blueprint$columns, c("x1", "x2"))
})

test_that("intercept-only rules and single-cluster predictions work", {
  dat <- data.frame(id = 1:8, treatment = rep(0:1, 4), outcome = rep(c(1, 3), 4))
  fit <- cwtr(outcome ~ 1, dat, method = "AIPW", propensity = 0.5,
    nuisance = cwtr_nuisance(mu1 = rep(3, 8), mu0 = rep(1, 8), out_of_fold = TRUE))
  expect_equal(predict(fit), rep(1, 8))
  expect_equal(predict(fit, data.frame(unused = "one cluster")), 1)
  expect_equal(predict(fit, data.frame(unused = 1:3)), rep(1, 3))
})

test_that("weights change the welfare target and are invariant to common scaling", {
  dat <- data.frame(id = 1:6, x = seq(-1, 1, length.out = 6),
    treatment = c(0, 1, 0, 1, 0, 1), n = c(8, 8, 8, 1, 1, 1),
    tau = c(-1, -1, -1, 2, 2, 2))
  dat$outcome <- dat$treatment * dat$tau
  nuis <- cwtr_nuisance(mu1 = dat$tau, mu0 = rep(0, 6), out_of_fold = TRUE)
  cluster_fit <- cwtr(outcome ~ 1, dat, method = "AIPW", propensity = 0.5, nuisance = nuis)
  individual_fit <- cwtr(outcome ~ 1, dat, method = "AIPW", propensity = 0.5,
    nuisance = nuis, target = "individual", size = "n")
  custom_fit <- cwtr(outcome ~ 1, dat, method = "AIPW", propensity = 0.5,
    nuisance = nuis, weights = 9 * dat$n)
  expect_equal(predict(cluster_fit), rep(1, 6))
  expect_equal(predict(individual_fit), rep(0, 6))
  expect_equal(predict(custom_fit), predict(individual_fit))
  expect_equal(custom_fit$score$raw, 9 * individual_fit$score$raw)
  expect_equal(custom_fit$score$scaled, individual_fit$score$scaled)
  expect_error(cwtr(outcome ~ x, dat, method = "IPW", propensity = 0.5,
    target = "individual", size = "n", weights = 1), "either")
  expect_error(cwtr(outcome ~ x, dat, method = "IPW", propensity = 0.5,
    weights = rep(0, 6)), "positive total")
})

test_that("baseline weights may also be explicit tailoring covariates", {
  dat <- cwtr_simulate(30, seed = 11)$clusters
  fit <- cwtr(outcome ~ x1 + n, dat, method = "IPW", propensity = 0.5, weights = "n")
  expect_setequal(fit$blueprint$columns, c("x1", "n"))
  expect_equal(fit$training$weights, as.numeric(dat$n))
  expect_length(predict(fit, dat[1:3, c("n", "x1")]), 3)
  base <- dat[, c("id", "outcome", "treatment", "x1", "n")]
  dot <- cwtr(outcome ~ ., base, method = "IPW", propensity = 0.5, weights = "n")
  expect_equal(dot$blueprint$columns, "x1")
})

test_that("tree summaries preserve treatment labels that resemble internal coding", {
  dat <- data.frame(x = rep(c(-1, 1), each = 6), treatment = factor(rep(c("-1", "+1"), 6)))
  dat$outcome <- ifelse(dat$treatment == "-1", ifelse(dat$x < 0, -2, 2), 0)
  fit <- cwtr(outcome ~ x, dat, method = "AIPW", positive = "-1", propensity = 0.5,
    nuisance = cwtr_nuisance(mu1 = ifelse(dat$x < 0, -2, 2), mu0 = rep(0, 12),
                            out_of_fold = TRUE), control = cwtr_control(min_leaf = 1))
  printed <- capture.output(print(summary(fit)))
  expect_true(any(grepl("Assign +1", printed, fixed = TRUE)))
  expect_true(any(grepl("Assign -1", printed, fixed = TRUE)))
})

test_that("outcome minimization keeps nuisance means and evaluated value on their original scale", {
  train <- data.frame(id = 1:12, x = seq(-1, 1, length.out = 12), treatment = rep(0:1, 6))
  train$outcome <- 2 + train$x + 3 * train$treatment
  nuisance <- cwtr_nuisance(mu0 = 2 + train$x, mu1 = 5 + train$x, out_of_fold = TRUE)
  fit <- cwtr(outcome ~ x, train, method = "AIPW", nuisance = nuisance,
    propensity = 0.5, maximize = FALSE)
  expect_equal(predict(fit), rep(0, nrow(train)))
  expect_equal(fit$nuisance$mu1, 5 + train$x)
  test <- data.frame(id = 101:112, x = seq(0, 1, length.out = 12), treatment = rep(0:1, 6))
  test$outcome <- 2 + test$x + 3 * test$treatment
  value <- cwtr_value(fit, test, propensity = 0.5,
    nuisance = cwtr_nuisance(mu0 = 2 + test$x, mu1 = 5 + test$x, out_of_fold = TRUE))
  expect_equal(value$response, 2 + test$x)
  expect_equal(value$estimate, 2 + mean(test$x))
  expect_equal(value$std_error, stats::sd(test$x) / sqrt(nrow(test)))
  expect_false(value$maximize)
})

test_that("independent value evaluation rejects overlapping or repeated clusters", {
  dat <- cwtr_simulate(36, seed = 10)$clusters
  parts <- cwtr_split(dat, cluster = "id", seed = 3)
  fit <- cwtr(outcome ~ x1 + x2, parts$train, method = "IPW", propensity = 0.5)
  expect_error(cwtr_value(fit, parts$train, method = "IPW", propensity = 0.5), "overlap")
  repeated <- rbind(parts$test, parts$test[1, ])
  expect_error(cwtr_value(fit, repeated, method = "IPW", propensity = 0.5), "unique")
  expect_error(cwtr_value(fit, parts$test[1, ], method = "IPW", propensity = 0.5), "at least two")
  value <- cwtr_value(fit, parts$test, method = "IPW", propensity = 0.5)
  expect_true(is.finite(value$estimate))
  expect_equal(value$n, nrow(parts$test))
})

test_that("value estimates and uncertainty are invariant to weight units", {
  dat <- cwtr_simulate(36, seed = 2)$clusters
  parts <- cwtr_split(dat, cluster = "id", seed = 3)
  fit <- cwtr(outcome ~ x1 + x2, parts$train, method = "IPW", propensity = 0.5)
  base <- cwtr_value(fit, parts$test, method = "IPW", propensity = 0.5, weights = 1)
  for (multiplier in c(20, 1e200)) {
    weighted <- cwtr_value(fit, parts$test, method = "IPW", propensity = 0.5,
      weights = multiplier)
    expect_equal(weighted$estimate, base$estimate)
    expect_equal(weighted$std_error, base$std_error)
    expect_equal(weighted$effective_n, base$effective_n)
    expect_equal(weighted$influence, base$influence)
  }
})

test_that("cluster splitting is reproducible, disjoint, and preserves RNG", {
  members <- data.frame(id = rep(c("c", "a", "b", "d", "e"), c(1, 3, 2, 4, 2)),
                        row = 1:12)
  set.seed(89)
  before <- .Random.seed
  parts <- cwtr_split(members, cluster = "id", proportion = 0.6, seed = 15)
  expect_identical(.Random.seed, before)
  expect_equal(parts, cwtr_split(members, cluster = "id", proportion = 0.6, seed = 15))
  expect_length(unique(parts$train$id), 3)
  expect_length(intersect(parts$train$id, parts$test$id), 0)
  expect_setequal(c(parts$train$row, parts$test$row), members$row)
  expect_true(all(diff(parts$train$row) > 0))
  expect_true(all(diff(parts$test$row) > 0))
  simulated <- cwtr_simulate(12, seed = 7)
  expect_identical(.Random.seed, before)
  expect_equal(simulated, cwtr_simulate(12, seed = 7))
  fit <- cwtr(outcome ~ x1 + x2, simulated$clusters, propensity = 0.5,
    learner = "neural", control = cwtr_control(neural_hidden = 3, neural_restarts = 1,
                                              neural_maxit = 50, seed = 9))
  expect_identical(.Random.seed, before)
  expect_equal(fit$training$action, predict(fit, type = "action"))
})
