test_that("mvtelliptical returns symmetric consistent moments across all distributions", {
  set.seed(404)
  mu <- c(0.1, 0.2, 0.3)
  S <- matrix(c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1), 3, 3, byrow = TRUE)
  a_full <- c(-0.8, -0.7, -0.5)
  b_full <- c(0.5, 0.6, 0.8)
  a_part <- c(-0.8, -0.7, -Inf)
  b_part <- c(0.5, 0.6, Inf)
  a_one  <- c(-0.8, -Inf, -Inf)
  b_one  <- c(0.5, Inf, Inf)
  a_none <- c(-Inf, -Inf, -Inf)
  b_none <- c(Inf, Inf, Inf)

  # Untruncated exact formulas
  mn <- mvtelliptical(a_none, b_none, mu, S, "Normal")
  expect_equal(as.numeric(mn$EY), mu, tolerance = 1e-12)
  expect_equal(mn$VarY, S, tolerance = 1e-12)
  expect_equal(mn$EYY, S + tcrossprod(mu), tolerance = 1e-12)

  mt <- mvtelliptical(a_none, b_none, mu, S, "t", nu = 5)
  expect_equal(as.numeric(mt$EY), mu, tolerance = 1e-12)
  expect_equal(mt$VarY, S * 5 / 3, tolerance = 1e-12)

  # Large PE nu (tests lgamma fix replacing tgamma overflow)
  mpe_big <- mvtelliptical(a_none, b_none, mu, S, "PE", nu = 0.05)
  expect_true(all(is.finite(mpe_big$VarY)))

  ms <- mvtelliptical(a_none, b_none, mu, S, "Slash", nu = 3)
  expect_equal(ms$VarY, S * 3 / 2, tolerance = 1e-12)

  mcn <- mvtelliptical(a_none, b_none, mu, S, "CN", nu = c(0.1, 0.2))
  expect_equal(mcn$VarY, S * (0.1 / 0.2 + 0.9), tolerance = 1e-12)

  # Non-existence NaN semantics for Student-t with nu = 0.8
  mt1 <- mvtelliptical(a_one, b_one, mu, S, "t", nu = 0.8)
  expect_true(all(is.finite(mt1$EY)))
  expect_true(is.finite(mt1$VarY[1, 1]))
  expect_true(all(is.nan(mt1$VarY[2:3, 2:3])))

  mt_none_low <- mvtelliptical(a_none, b_none, mu, S, "t", nu = 0.8)
  expect_true(all(is.nan(mt_none_low$EY)))
  expect_true(all(is.nan(mt_none_low$VarY)))

  # 1-truncated, partial, full across distributions
  for (dist_spec in list(
    list("Normal", NULL),
    list("t", 4),
    list("Laplace", NULL),
    list("PVII", c(3.5, 4)),
    list("Slash", 2.5),
    list("CN", c(0.15, 0.25))
  )) {
    for (ab in list(list(a_one, b_one), list(a_part, b_part), list(a_full, b_full))) {
      res <- mvtelliptical(ab[[1]], ab[[2]], mu, S, dist = dist_spec[[1]], nu = dist_spec[[2]], n = 500, thinning = 1)
      expect_equal(names(res), c("EY", "EYY", "VarY"))
      expect_equal(res$VarY, t(res$VarY), tolerance = 1e-12)
      expect_equal(res$EYY, t(res$EYY), tolerance = 1e-12)
      expect_equal(res$EYY, res$VarY + tcrossprod(res$EY), tolerance = 1e-10)
    }
  }
})

test_that("univariate deep-tail moments stay finite and accurate", {
  # Deep Normal tail [30, Inf)
  m_tail <- mvtelliptical(lower = 30, upper = Inf, mu = 0, Sigma = 1, dist = "Normal")
  expect_true(is.finite(m_tail$EY[1]) && m_tail$EY[1] > 30 && m_tail$EY[1] < 30.04)
  expect_true(is.finite(m_tail$VarY[1, 1]) && m_tail$VarY[1, 1] > 0 && m_tail$VarY[1, 1] < 0.002)

  # Symmetric lower deep tail (-Inf, -30]
  m_low <- mvtelliptical(lower = -Inf, upper = -30, mu = 0, Sigma = 1, dist = "Normal")
  expect_equal(m_low$EY[1], -m_tail$EY[1], tolerance = 1e-10)
  expect_equal(m_low$VarY[1, 1], m_tail$VarY[1, 1], tolerance = 1e-10)

  # Finite deep tail [12, 14]
  m_fin <- mvtelliptical(lower = 12, upper = 14, mu = 0, Sigma = 1, dist = "Normal")
  expect_true(is.finite(m_fin$EY[1]) && m_fin$EY[1] > 12 && m_fin$EY[1] < 14)
  expect_true(is.finite(m_fin$VarY[1, 1]) && m_fin$VarY[1, 1] > 0)

  # Deep CN tail (previously underflowed pi0 to 0)
  m_cn <- mvtelliptical(lower = 25, upper = Inf, mu = 0, Sigma = 1, dist = "CN", nu = c(0.1, 0.2))
  expect_true(is.finite(m_cn$EY[1]) && m_cn$EY[1] > 25)
  expect_true(is.finite(m_cn$VarY[1, 1]) && m_cn$VarY[1, 1] > 0)

  # Exact Student-t nu = 1, nu = 2, nu = 4 (large nu via lgamma)
  mt_cauchy <- mvtelliptical(lower = -2, upper = 2, mu = 0, Sigma = 1, dist = "t", nu = 1, n = 2000)
  expect_equal(mt_cauchy$EY[1], 0, tolerance = 1e-12)
  expect_true(is.finite(mt_cauchy$VarY[1, 1]) && mt_cauchy$VarY[1, 1] > 0)

  mt_nu2 <- mvtelliptical(lower = -2, upper = 2, mu = 0, Sigma = 1, dist = "t", nu = 2)
  expect_equal(mt_nu2$EY[1], 0, tolerance = 1e-12)
  expect_true(is.finite(mt_nu2$VarY[1, 1]) && mt_nu2$VarY[1, 1] > 0)
})

test_that("mvtelliptical matches MomTrunc analytical moments", {
  skip_on_cran()
  skip_if_not_installed("MomTrunc")

  mu <- c(0.1, 0.2, 0.3)
  S <- matrix(c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1), 3, 3, byrow = TRUE)
  a <- c(-0.8, -0.7, -0.5)
  b <- c(0.5, 0.6, 0.8)

  # Normal
  ref_n <- MomTrunc::meanvarTMD(a, b, mu, S, dist = "normal")
  set.seed(501)
  got_n <- mvtelliptical(a, b, mu, S, dist = "Normal", n = 3e4, burn.in = 200, thinning = 2)
  expect_lt(max(abs(as.numeric(got_n$EY) - as.numeric(ref_n$mean))), 0.01)
  expect_lt(max(abs(unname(got_n$VarY) - unname(ref_n$varcov))), 0.01)

  # Student-t (nu = 4)
  ref_t <- MomTrunc::meanvarTMD(a, b, mu, S, dist = "t", nu = 4)
  set.seed(502)
  got_t <- mvtelliptical(a, b, mu, S, dist = "t", nu = 4, n = 3e4, burn.in = 200, thinning = 2)
  expect_lt(max(abs(as.numeric(got_t$EY) - as.numeric(ref_t$mean))), 0.01)
  expect_lt(max(abs(unname(got_t$VarY) - unname(ref_t$varcov))), 0.01)

  # Contaminated Normal (partial truncation — tests inline omega1)
  a_p <- c(-0.8, -0.7, -Inf)
  b_p <- c(0.5, 0.6, Inf)
  ref_cn <- MomTrunc::meanvarTMD(a_p, b_p, mu, S, dist = "CN", nu = c(0.15, 0.25))
  set.seed(503)
  got_cn <- mvtelliptical(a_p, b_p, mu, S, dist = "CN", nu = c(0.15, 0.25), n = 3e4, burn.in = 200, thinning = 2)
  expect_lt(max(abs(as.numeric(got_cn$EY) - as.numeric(ref_cn$mean))), 0.02)
  expect_lt(max(abs(unname(got_cn$VarY) - unname(ref_cn$varcov))), 0.03)

  # Univariate Normal vs MomTrunc
  ref_u <- MomTrunc::meanvarTMD(-0.5, 1.5, 0.2, 2.0, dist = "normal")
  got_u <- mvtelliptical(-0.5, 1.5, 0.2, 2.0, dist = "Normal")
  expect_equal(as.numeric(got_u$EY), as.numeric(ref_u$mean), tolerance = 1e-10)
  expect_equal(as.numeric(got_u$VarY), as.numeric(ref_u$varcov), tolerance = 1e-10)
})
