test_that("rtelliptical validates MCMC and truncation arguments cleanly", {
  mu <- c(0, 0)
  S <- diag(2)
  l <- c(-1, -1)
  u <- c(1, 1)

  expect_error(rtelliptical(n = 0, mu, S, l, u), "n must be an integer")
  expect_error(rtelliptical(n = 1.5, mu, S, l, u), "n must be an integer")
  expect_error(rtelliptical(n = c(10, 20), mu, S, l, u), "n must be an integer")
  expect_error(rtelliptical(n = NA_real_, mu, S, l, u), "n must be an integer")
  expect_error(rtelliptical(n = 10, mu, S, l, u, burn.in = -1), "burn.in")
  expect_error(rtelliptical(n = 10, mu, S, l, u, thinning = 0), "thinning")

  expect_error(rtelliptical(10, mu, S, lower = c(-1, NA), upper = u), "lower")
  expect_error(rtelliptical(10, mu, S, lower = l, upper = c(1, NA)), "upper")
  expect_error(rtelliptical(10, mu, S, lower = c(1, -1), upper = c(1, 1)), "smaller than upper")
  expect_error(rtelliptical(10, mu = c(0, NA), S, l, u), "mu")
  expect_error(rtelliptical(10, mu = c(0, Inf), S, l, u), "mu")
  expect_error(rtelliptical(10, mu = 0, S, l, u), "same dimension than mu")

  expect_error(rtelliptical(10, mu, Sigma = matrix(c(1, 2, 0, 1), 2, 2), l, u), "symmetrical")
  expect_error(rtelliptical(10, mu, Sigma = matrix(c(1, 2, 2, 1), 2, 2), l, u), "positive-definite")
  expect_error(rtelliptical(10, mu = 0, Sigma = 0, lower = -1, upper = 1), "positive")
  expect_error(rtelliptical(10, mu = 0, Sigma = -1, lower = -1, upper = 1), "positive")
  expect_error(rtelliptical(10, mu = 0, Sigma = diag(2), lower = -1, upper = 1), "Unconformable")

  expect_error(rtelliptical(10, mu, S, l, u, dist = "Unknown"), "dist values")
  expect_error(rtelliptical(10, mu, S, l, u, dist = NULL), "dist values")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "t", nu = -1), "positive")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "t", nu = c(1, 2)), "positive")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "PE", nu = 0), "positive")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "Slash", nu = -2), "positive")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "PVII", nu = c(1, 1)), "greater than p/2")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "PVII", nu = c(2, -1)), "positive")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "CN", nu = c(0, 0.5)), "between 0 and 1")
  expect_error(rtelliptical(10, mu, S, l, u, dist = "CN", nu = c(0.5, 1)), "between 0 and 1")
})

test_that("mvtelliptical catches mismatched lower/mu length and R>=4.2 vector checks", {
  expect_error(mvtelliptical(lower = c(-1, -1), upper = c(1, 1), mu = 0, Sigma = diag(2)),
               "same dimension than mu")
  expect_error(mvtelliptical(lower = -1, upper = 1, mu = 0, Sigma = 1, n = 1), "n must be an integer >= 2")
  expect_error(mvtelliptical(lower = c(-1, -1), upper = c(1, 1), dist = "Bad"), "dist values")
  expect_error(mvtelliptical(lower = c(-1, -1), upper = c(1, 1), dist = "t", nu = c(2, 3)), "positive")
})

test_that("gFun and expr validation handles singular-at-zero and underflow", {
  mu <- c(0, 0)
  S <- diag(2)
  l <- c(-2, -2)
  u <- c(2, 2)

  # Increasing function rejected
  expect_error(rtelliptical(10, mu, S, l, u, gFun = function(t) t), "decreasing")
  # Negative function rejected
  expect_error(rtelliptical(10, mu, S, l, u, gFun = function(t) -exp(-t)), "non-negative|decreasing")
  # Wrong inverse rejected
  expect_error(rtelliptical(10, mu, S, l, u, gFun = function(t) exp(-t), ginvFun = function(y) y),
               "not the inverse")
  # Empty expr rejected
  expect_error(rtelliptical(10, mu, S, l, u, expr = ""), "non-empty")
  # High dimension where exp(-qchisq(0.999, p)) underflows to 0
  p15 <- 15L
  expect_silent(
    rtelliptical(10, rep(0, p15), diag(p15), rep(-1, p15), rep(1, p15),
                 gFun = function(t) exp(-0.5 * t),
                 ginvFun = function(y) -2 * log(y))
  )
})
