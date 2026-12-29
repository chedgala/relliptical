test_that("rtelliptical generates valid in-bounds samples across all 7 distributions", {
  set.seed(101)
  mu2 <- c(0.2, -0.3)
  S2 <- matrix(c(1.5, 0.6, 0.6, 2.0), 2, 2)
  l2 <- c(-1.5, -2.0)
  u2 <- c(2.0, 1.5)

  configs <- list(
    list(dist = "Normal",  nu = NULL),
    list(dist = "t",       nu = 4),
    list(dist = "Laplace", nu = NULL),
    list(dist = "PE",      nu = 2),
    list(dist = "PVII",    nu = c(3, 4)),
    list(dist = "Slash",   nu = 2),
    list(dist = "CN",      nu = c(0.15, 0.25))
  )

  for (cfg in configs) {
    X <- rtelliptical(200, mu2, S2, l2, u2, dist = cfg$dist, nu = cfg$nu, burn.in = 20, thinning = 1)
    expect_equal(dim(X), c(200L, 2L))
    expect_true(all(is.finite(X)), info = cfg$dist)
    expect_true(all(X[, 1] >= l2[1] & X[, 1] <= u2[1]), info = cfg$dist)
    expect_true(all(X[, 2] >= l2[2] & X[, 2] <= u2[2]), info = cfg$dist)
  }
})

test_that("rtelliptical handles univariate, identity, correlated, and deep-tail cases", {
  set.seed(202)
  # Univariate
  x1 <- rtelliptical(300, mu = 1, Sigma = 4, lower = 0, upper = 3, dist = "Normal")
  expect_equal(dim(x1), c(300L, 1L))
  expect_true(all(x1 >= 0 & x1 <= 3))

  # Identity p=5
  p <- 5L
  x_id <- rtelliptical(200, rep(0, p), diag(p), rep(-1, p), rep(1, p), dist = "t", nu = 3)
  expect_equal(dim(x_id), c(200L, p))
  expect_true(all(x_id >= -1 & x_id <= 1))

  # Correlated deep tail (far from origin; mode-centered init keeps finite)
  S3 <- matrix(c(1, 0.7, 0.5, 0.7, 1, 0.6, 0.5, 0.6, 1), 3, 3)
  x_tail <- rtelliptical(200, rep(0, 3), S3, c(6, 6, 6), c(8, 8, 8), dist = "Normal", burn.in = 20)
  expect_true(all(is.finite(x_tail)))
  expect_true(all(x_tail >= 6 & x_tail <= 8))

  # One-sided infinite truncation
  x_inf <- rtelliptical(200, rep(0, 3), S3, c(-Inf, 2, -Inf), c(1, Inf, Inf), dist = "Laplace")
  expect_true(all(is.finite(x_inf)))
  expect_true(all(x_inf[, 1] <= 1 & x_inf[, 2] >= 2))

  # CN extreme parameters (check log-space Newton stability)
  x_cn <- rtelliptical(200, rep(0, 3), S3, c(5, 5, 5), c(10, 10, 10), dist = "CN", nu = c(0.1, 0.05))
  expect_true(all(is.finite(x_cn)))
  expect_true(all(x_cn >= 5 & x_cn <= 10))
})

test_that("rtelliptical supports custom gFun (with/without ginvFun) and expr", {
  set.seed(303)
  mu <- c(0, 0)
  S <- matrix(c(1, -0.5, -0.5, 1), 2, 2)
  l <- c(-2, -2)
  u <- c(3, 2)

  # Kotz singular at 0, numerical C++ Brent inverse
  x_kotz <- rtelliptical(200, mu, S, l, u,
                         gFun = function(t) t^(-0.5) * exp(-2 * t^(0.25)),
                         burn.in = 10)
  expect_equal(dim(x_kotz), c(200L, 2L))
  expect_true(all(is.finite(x_kotz)))
  expect_true(all(x_kotz[, 1] >= -2 & x_kotz[, 1] <= 3))
  expect_true(all(x_kotz[, 2] >= -2 & x_kotz[, 2] <= 2))

  # Logistic via expr (works whether Ryacas is installed or not!)
  x_log <- rtelliptical(200, mu, S, l, u, expr = "exp(-t)/(1+exp(-t))^2", burn.in = 10)
  expect_equal(dim(x_log), c(200L, 2L))
  expect_true(all(is.finite(x_log)))
  expect_true(all(x_log[, 1] >= -2 & x_log[, 1] <= 3))

  # Normal via gFun + analytic ginvFun
  x_g <- rtelliptical(200, mu, S, l, u,
                      gFun = function(t) exp(-0.5 * t),
                      ginvFun = function(y) -2 * log(y))
  expect_equal(dim(x_g), c(200L, 2L))
  expect_true(all(is.finite(x_g)))
})

test_that("rtelliptical distribution equivalences agree within Monte Carlo error", {
  skip_on_cran()
  mu <- c(0, 0.5)
  S <- matrix(c(1, 0.4, 0.4, 1.5), 2, 2)
  l <- c(-1.5, -1.0)
  u <- c(2.0, 2.5)
  n <- 50000L

  # PE(1) == Normal
  set.seed(11); x_n   <- rtelliptical(n, mu, S, l, u, dist = "Normal", burn.in = 200)
  set.seed(12); x_pe1 <- rtelliptical(n, mu, S, l, u, dist = "PE", nu = 1, burn.in = 200)
  expect_lt(max(abs(colMeans(x_pe1) - colMeans(x_n))), 0.025)
  expect_lt(max(abs(cov(x_pe1) - cov(x_n))), 0.03)

  # PE(0.5) == Laplace
  set.seed(13); x_lap  <- rtelliptical(n, mu, S, l, u, dist = "Laplace", burn.in = 200)
  set.seed(14); x_pe05 <- rtelliptical(n, mu, S, l, u, dist = "PE", nu = 0.5, burn.in = 200)
  expect_lt(max(abs(colMeans(x_pe05) - colMeans(x_lap))), 0.025)
  expect_lt(max(abs(cov(x_pe05) - cov(x_lap))), 0.03)

  # PVII((nu+p)/2, nu) == t(nu)
  set.seed(15); x_t    <- rtelliptical(n, mu, S, l, u, dist = "t", nu = 4, burn.in = 200)
  set.seed(16); x_pvii <- rtelliptical(n, mu, S, l, u, dist = "PVII", nu = c((4 + 2) / 2, 4), burn.in = 200)
  expect_lt(max(abs(colMeans(x_pvii) - colMeans(x_t))), 0.025)
  expect_lt(max(abs(cov(x_pvii) - cov(x_t))), 0.03)

  # Custom gFun Normal (numerical Brent) == analytic Normal
  set.seed(17); x_num <- rtelliptical(8000, mu, S, l, u, gFun = function(t) exp(-0.5 * t), burn.in = 100)
  expect_lt(max(abs(colMeans(x_num) - colMeans(x_n))), 0.04)
  expect_lt(max(abs(cov(x_num) - cov(x_n))), 0.05)

  # Slash moment accuracy
  set.seed(18); x_sl <- rtelliptical(n, mu, S, l, u, dist = "Slash", nu = 2, burn.in = 200)
  expect_true(all(is.finite(x_sl)))
  # Exact untruncated mean = mu; symmetric region [-1,1]^2 has mean 0
  set.seed(19); x_sl_sym <- rtelliptical(n, c(0, 0), S, c(-1, -1), c(1, 1), dist = "Slash", nu = 0.5, burn.in = 200)
  expect_lt(max(abs(colMeans(x_sl_sym))), 0.02)
})
