set.seed(3)
y <- rxgamma(500, theta = 1.5)

test_that("all seven methods recover the parameter", {
  for (m in c("mle", "mom", "lse", "wlse", "cvm", "ad", "mps")) {
    fit <- xg_fit(y, "xgamma", method = m)
    expect_true(fit$converged, label = m)
    expect_lt(abs(coef(fit)[["theta"]] - 1.5), 0.2, label = m)
  }
})

test_that("the maximum likelihood estimate is a maximum", {
  fit <- xg_fit(y, "xgamma")
  ll <- function(t) sum(dxgamma(y, t, log = TRUE))
  th <- coef(fit)[["theta"]]
  expect_gt(ll(th), ll(th * 1.01))
  expect_gt(ll(th), ll(th * 0.99))
  expect_equal(as.numeric(logLik(fit)), ll(th))
  expect_equal(AIC(fit), fit$aic)
  expect_equal(BIC(fit), fit$bic)
  expect_equal(unname(sqrt(diag(vcov(fit)))), unname(fit$se))
  ci <- confint(fit)
  expect_true(ci[1, 1] < th && th < ci[1, 2])
  expect_equal(nobs(fit), 500)
})

test_that("censored data of the three kinds can be fitted", {
  cens <- stats::rexp(500, 0.2)
  right <- xg_fit(pmin(y, cens), "xgamma", censored = cens < y)
  expect_lt(abs(coef(right) - 1.5), 0.25)
  left <- xg_fit(pmax(y, 0.3), "xgamma", left = y < 0.3)
  expect_lt(abs(coef(left) - 1.5), 0.25)
  interval <- xg_fit(name = "xgamma", data = NULL,
                     interval = cbind(floor(y * 4) / 4, floor(y * 4) / 4 + 0.25))
  expect_lt(abs(coef(interval) - 1.5), 0.25)
  expect_error(xg_fit(y, "xgamma", method = "ad", censored = cens < y), "mle")
})

test_that("fixed parameters, counts and truncation work", {
  fit <- xg_fit(y, "xgamma2", fixed = list(alpha = 1))
  expect_equal(unname(coef(fit)), unname(coef(xg_fit(y, "xgamma"))), tolerance = 1e-5)
  set.seed(4)
  k <- rxgamma_poisson(400, theta = 1.5, alpha = 2)
  expect_true(xg_fit(k, "xgamma_poisson", fixed = list(alpha = 2))$converged)
  expect_error(xg_fit(y, "xgamma_truncated"), "fixed")
  tr <- xg_fit(y[y < 3], "xgamma_truncated", fixed = list(lower = 0, upper = 3))
  expect_lt(abs(coef(tr) - 1.5), 0.4)
})

test_that("the unit xgamma example is reproduced", {
  data <- c(0.338936, 0.431915, 0.759932, 0.724626, 0.757583, 0.811556, 0.785339, 0.783660, 0.815627, 0.847413,
            0.768007, 0.843485, 0.787408, 0.849868, 0.695970, 0.842316, 0.828689, 0.580194, 0.430681, 0.742563)
  expect_equal(coef(xg_fit(data, "xgamma_unit"))[["theta"]], 0.681, tolerance = 1e-3)
})

test_that("comparison, goodness of fit, printing and plotting work", {
  tab <- xg_compare(y, c("xgamma2", "xgamma"))
  expect_equal(nrow(tab), 2)
  expect_false(is.unsorted(tab$AIC))
  fit <- xg_fit(y[1:60], "xgamma")
  set.seed(5)
  g <- xg_gof(fit, B = 19)
  expect_true(all(g$p.value > 0 & g$p.value <= 1))
  expect_output(print(fit), "logLik")
  expect_s3_class(summary(fit), "data.frame")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
})
