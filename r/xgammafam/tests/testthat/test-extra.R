test_that("moments agree with closed forms and report non-existence", {
  th <- 1.5
  m <- xg_moments("xgamma", theta = th)
  expect_equal(m[["mean"]], (th + 3) / (th * (1 + th)), tolerance = 1e-7)
  expect_true(is.infinite(xg_moments("xgamma_inverse", theta = 1)[["mean"]]))
  k <- 0:400
  p <- dxgamma_poisson(k, 1.5, 2)
  expect_equal(xg_moments("xgamma_poisson", theta = 1.5, alpha = 2)[["mean"]], sum(k * p), tolerance = 1e-10)
})

test_that("a user baseline reproduces the built-in families", {
  g <- xg_g(function(q) stats::pexp(q, 0.9), function(x) stats::dexp(x, 0.9), theta = 1.3)
  x <- c(0.2, 1, 3)
  expect_equal(g$d(x), dxg_exponential(x, theta = 1.3, rate = 0.9), tolerance = 1e-8)
  expect_equal(g$p(g$q(c(0.1, 0.9))), c(0.1, 0.9), tolerance = 1e-8)
  o <- odds_xg_g(stats::punif, stats::dunif, theta = 1.3, support = c(0, 1))
  expect_equal(o$d(c(0.2, 0.7)), dxgamma_unit(c(0.2, 0.7), 1.3), tolerance = 1e-8)
})

test_that("aliases of the two-parameter law and the bivariate law are consistent", {
  expect_equal(alpha_from_quasi(0.5, 1.5), 3)
  expect_equal(alpha_from_new_extended(3, 1.5), 2)
  expect_equal(dbxg(1, 2, 1.5, 1, 0), dxgamma(1, 1.5) * dxgamma(2, 1))
  set.seed(1)
  expect_equal(dim(rbxg(10, 1.5, 1, 0.5)), c(10L, 2L))
  expect_error(dbxg(1, 1, 1, 1, 2))
})
