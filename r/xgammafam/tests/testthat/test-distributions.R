ref <- utils::read.csv(test_path("reference.csv"), stringsAsFactors = FALSE)

pars_of <- function(string) {
  rename <- c(p = "prob", n = "m")
  kv <- strsplit(strsplit(string, ";")[[1]], "=")
  stats::setNames(lapply(kv, function(z) as.numeric(z[2])),
                  vapply(kv, function(z) if (z[1] %in% names(rename)) rename[[z[1]]] else z[1], ""))
}

test_that("every distribution has reference values", {
  expect_setequal(xg_catalogue()$name, unique(ref$name))
})

test_that("densities and distribution functions agree with the Python implementation", {
  for (nm in unique(ref$name)) {
    r <- ref[ref$name == nm, ]
    a <- pars_of(r$params[1])
    d <- do.call(xg_d, c(list(r$x, nm), a))
    p <- do.call(xg_p, c(list(r$x, nm), a))
    expect_lt(max(abs(d - r$density) / pmax(abs(r$density), 1e-3)), 1e-7, label = paste(nm, "density"))
    expect_lt(max(abs(p - r$cdf)), 1e-7, label = paste(nm, "cdf"))
  }
})

test_that("quantiles invert the distribution function and sampling is finite", {
  u <- c(0.05, 0.5, 0.95)
  discrete <- with(xg_catalogue(), stats::setNames(discrete, name))
  for (nm in unique(ref$name)) {
    a <- pars_of(ref$params[ref$name == nm][1])
    q <- do.call(xg_q, c(list(u, nm), a))
    back <- do.call(xg_p, c(list(q, nm), a))
    if (discrete[[nm]]) expect_true(all(back >= u - 1e-10), label = paste(nm, "quantile")) else
      expect_lt(max(abs(back - u)), 1e-7, label = paste(nm, "quantile"))
    set.seed(1)
    s <- do.call(xg_r, c(list(50, nm), a))
    expect_true(all(is.finite(s)), label = paste(nm, "sample"))
  }
})

test_that("named functions match the generic ones for every distribution", {
  for (nm in xg_catalogue()$name) {
    a <- pars_of(ref$params[ref$name == nm][1])
    x <- ref$x[ref$name == nm][1:3]
    for (w in c("d", "p", "s", "h")) {
      f <- get(paste0(w, nm), envir = asNamespace("xgammafam"))
      g <- get(paste0("xg_", w), envir = asNamespace("xgammafam"))
      expect_equal(do.call(f, c(list(x), a)), do.call(g, c(list(x, nm), a)), label = paste0(w, nm))
    }
  }
})

test_that("parameters are recycled", {
  expect_equal(dxgamma(c(1, 2), theta = c(1, 2)), c(dxgamma(1, 1), dxgamma(2, 2)))
  expect_equal(pxgamma(1, theta = c(1, 2)), c(pxgamma(1, 1), pxgamma(1, 2)))
  expect_length(rxgamma(4, theta = c(1, 2)), 4)
  expect_equal(dim(dxgamma(matrix(1:4, 2), 1)), c(2L, 2L))
})

test_that("tails and limits behave", {
  expect_equal(qxgamma(c(0, 1), 1.3), c(0, Inf))
  expect_equal(pxgamma(c(-1, 0, Inf), 1.3), c(0, 0, 1))
  expect_true(sxgamma(200, 1.3) > 0)
  expect_equal(dxgamma(1, 1.3, log = TRUE), log(dxgamma(1, 1.3)))
  expect_equal(qxgamma(0.1, 1.3, lower.tail = FALSE), qxgamma(0.9, 1.3))
})

test_that("invalid parameters give NaN with a warning or an error", {
  expect_warning(v <- dxgamma(1, -1), "NaN")
  expect_true(is.nan(v))
  expect_warning(pxgamma_truncated(1, 1, lower = 2, upper = 1), "NaN")
  expect_error(xg_d(1, "nothing", theta = 1), "unknown distribution")
  expect_error(xg_d(1, "xgamma"), "needs parameters")
  expect_error(xg_d(1, "xgamma", beta = 1), "unknown parameter")
})
