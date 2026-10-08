test_that("score expectations recover the manuscript contrasts", {
  # Enumerate both possible assignments, so this is an exact conditional
  # expectation rather than a simulation or a copy of the score implementation.
  a <- c(-1, 1)
  mu0 <- -2
  mu1 <- 3
  pi <- 0.27
  y <- c(mu0, mu1)
  mass <- c(1 - pi, pi)
  w <- 4
  m <- pi * mu1 + (1 - pi) * mu0

  ipw <- cwtr_score(a, y, method = "IPW", propensity = pi, weights = w)
  aipw <- cwtr_score(a, y, method = "AIPW", propensity = pi,
                    mu1 = rep(mu1, 2), mu0 = rep(mu0, 2), weights = w)
  odrl <- cwtr_score(a, y, method = "ODRL", propensity = pi,
                    m = rep(m, 2), weights = w)

  expect_equal(sum(mass * ipw), w * (mu1 - mu0))
  expect_equal(sum(mass * aipw), w * (mu1 - mu0))
  expect_equal(sum(mass * odrl), w * 2 * pi * (1 - pi) * (mu1 - mu0))
})

test_that("orthogonal scores have the stated product bias", {
  a <- c(-1, 1)
  mu0 <- 1.1
  mu1 <- 4.4
  pi <- 0.31
  mass <- c(1 - pi, pi)
  y <- c(mu0, mu1)
  p <- 0.64
  m0 <- pi * mu1 + (1 - pi) * mu0
  m <- m0 - 1.3
  b1 <- mu1 + 0.8
  b0 <- mu0 - 0.6
  w <- 2.7

  z <- cwtr_score(a, y, method = "ODRL", propensity = p, m = rep(m, 2), weights = w)
  expected <- w * (2 * pi * (1 - pi) * (mu1 - mu0) +
                     2 * (p - pi) * (m - m0))
  expect_equal(sum(mass * z), expected)

  z <- cwtr_score(a, y, method = "AIPW", propensity = p,
                  mu1 = rep(b1, 2), mu0 = rep(b0, 2), weights = w)
  expected <- w * ((mu1 - mu0) + (p - pi) *
                     ((b1 - mu1) / p + (b0 - mu0) / (1 - p)))
  expect_equal(sum(mass * z), expected)

  # Each component of double robustness is checked while the other nuisance
  # is deliberately incorrect.
  for (p_fit in c(pi, p)) {
    z <- cwtr_score(a, y, method = "AIPW", propensity = p_fit,
                    mu1 = rep(mu1, 2), mu0 = rep(mu0, 2), weights = w)
    expect_equal(sum(mass * z), w * (mu1 - mu0))
    z <- cwtr_score(a, y, method = "ODRL", propensity = p_fit,
                    m = rep(m0, 2), weights = w)
    expect_equal(sum(mass * z), w * 2 * pi * (1 - pi) * (mu1 - mu0))
  }
  z <- cwtr_score(a, y, method = "AIPW", propensity = pi,
                  mu1 = rep(b1, 2), mu0 = rep(b0, 2), weights = w)
  expect_equal(sum(mass * z), w * (mu1 - mu0))
  z <- cwtr_score(a, y, method = "ODRL", propensity = pi, m = rep(m, 2), weights = w)
  expect_equal(sum(mass * z), w * 2 * pi * (1 - pi) * (mu1 - mu0))
})

test_that("balanced compatible centering gives identical score directions", {
  a <- c(-1, 1, -1, 1)
  y <- c(-3, 2, 7, -1)
  mu1 <- c(1, 2, -2, 4)
  mu0 <- c(-2, 5, 1, 0)
  w <- c(1, 3, 0, 2)
  odrl <- cwtr_score(a, y, method = "ODRL", propensity = 0.5,
                    m = (mu1 + mu0) / 2, weights = w)
  aipw <- cwtr_score(a, y, method = "AIPW", propensity = 0.5,
                    mu1 = mu1, mu0 = mu0, weights = w)
  expect_equal(aipw, 2 * odrl)
})

test_that("varying overlap can change the preferred restricted rule", {
  # The two profiles are equally common. Only constant policies are compared.
  # A large positive effect has little overlap, whereas the negative effect
  # occurs under balanced allocation.
  a <- rep(c(-1, 1), 2)
  p <- rep(c(0.5, 0.01), each = 2)
  mu0 <- rep(c(0, 0), each = 2)
  mu1 <- rep(c(-1, 4), each = 2)
  y <- ifelse(a == 1, mu1, mu0)
  mass <- c(0.25, 0.25, 0.495, 0.005)
  m <- p * mu1 + (1 - p) * mu0
  aipw <- cwtr_score(a, y, method = "AIPW", propensity = p,
                    mu1 = mu1, mu0 = mu0)
  odrl <- cwtr_score(a, y, method = "ODRL", propensity = p, m = m)
  expect_gt(sum(mass * aipw), 0)
  expect_lt(sum(mass * odrl), 0)
})

test_that("orthogonal scores preserve simultaneous outcome shifts", {
  a <- c(-1, 1, -1, 1)
  y <- c(-3, 2, 7, -1)
  p <- c(0.2, 0.7, 0.5, 0.8)
  mu1 <- c(1, 2, -2, 4)
  mu0 <- c(-2, 5, 1, 0)
  m <- c(2, 0, -1, 5)
  shift <- 17
  expect_equal(
    cwtr_score(a, y, method = "ODRL", propensity = p, m = m),
    cwtr_score(a, y + shift, method = "ODRL", propensity = p, m = m + shift)
  )
  expect_equal(
    cwtr_score(a, y, method = "AIPW", propensity = p, mu1 = mu1, mu0 = mu0),
    cwtr_score(a, y + shift, method = "AIPW", propensity = p,
               mu1 = mu1 + shift, mu0 = mu0 + shift)
  )
})

test_that("encoding and population weights have transparent effects", {
  a <- c(-1, 1, 1, -1)
  y <- c(2, -1, 4, -2)
  p <- c(0.3, 0.6, 0.4, 0.8)
  w <- c(2, 0, 1, 3)
  for (method in c("IPW", "ODRL", "AIPW")) {
    base <- cwtr_score(a, y, method = method, propensity = p,
                      m = rep(0.7, 4), mu1 = rep(1.5, 4), mu0 = rep(-0.2, 4))
    encoded <- cwtr_score((a + 1) / 2, y, method = method, propensity = p,
                         m = rep(0.7, 4), mu1 = rep(1.5, 4), mu0 = rep(-0.2, 4))
    weighted <- cwtr_score(a, y, method = method, propensity = p,
                          m = rep(0.7, 4), mu1 = rep(1.5, 4), mu0 = rep(-0.2, 4), weights = w)
    expect_equal(encoded, base)
    expect_equal(weighted, w * base)
  }
})

test_that("invalid scores fail before producing a policy", {
  expect_error(cwtr_score(c(-1, 1), c(1, 2), method = "IPW", propensity = 0))
  expect_error(cwtr_score(c(-1, 1), c(1, 2), method = "IPW", propensity = 1))
  expect_error(cwtr_score(c(-1, 1), c(1, Inf), method = "IPW", propensity = 0.5))
  expect_error(cwtr_score(c(-1, 1), c(1, 2), method = "ODRL", propensity = 0.5))
  expect_error(cwtr_score(c(-1, 1), c(1, 2), method = "AIPW", propensity = 0.5))
  expect_error(cwtr_score(c(-1, 1), c(1, 2), method = "IPW",
                         propensity = 0.5, weights = c(1, -1)))
})
