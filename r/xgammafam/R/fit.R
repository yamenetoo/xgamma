# Estimation and goodness of fit.

.edf <- function(u) {
  n <- length(u); u <- pmin(pmax(u, 1e-15), 1 - 1e-15); i <- seq_len(n)
  c(KS = max(i / n - u, u - (i - 1) / n), CvM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2),
    AD = -n - sum((2 * i - 1) * (log(u) + log1p(-rev(u)))) / n)
}

#' Fit a member of the family to data
#'
#' Estimates the parameters by maximum likelihood (complete, right-, left- or
#' interval-censored data), by moments, least squares, weighted least squares,
#' Cramer-von Mises, Anderson-Darling or maximum product of spacings.
#'
#' @param data Numeric vector of observations. May be empty if only \code{interval} is given.
#' @param name Name of the distribution, see \code{\link{xg_catalogue}}.
#' @param method One of \code{"mle"}, \code{"mom"}, \code{"lse"}, \code{"wlse"},
#'   \code{"cvm"}, \code{"ad"}, \code{"mps"}. Censored data need \code{"mle"}; count
#'   distributions support \code{"mle"} and \code{"mom"}.
#' @param censored Logical vector, \code{TRUE} where the entry of \code{data} is
#'   right-censored.
#' @param left Logical vector, \code{TRUE} where the entry of \code{data} is left-censored.
#' @param interval Two-column matrix (lower, upper) of interval-censored observations.
#' @param fixed Named list of parameters held fixed.
#' @param start Named list of starting values.
#'
#' @details The limits of the truncated distributions and the number of terms \code{m} of
#'   \code{xgamma_sum} are known constants: give them in \code{fixed}. Standard errors come
#'   from the observed information and are reported for \code{"mle"} only. They are
#'   \code{NA} when the information matrix is not positive definite, for instance when an
#'   estimate lies on the boundary of its domain.
#'
#' @return An object of class \code{"xgfit"}: a list with components \code{distribution},
#'   \code{method}, \code{estimate}, \code{se}, \code{vcov}, \code{loglik}, \code{n},
#'   \code{aic}, \code{bic}, \code{converged}, \code{gof} (Kolmogorov-Smirnov,
#'   Cramer-von Mises and Anderson-Darling statistics, for complete continuous data),
#'   \code{fixed}, \code{free} and \code{data}. Methods exist for \code{print},
#'   \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik}, \code{nobs},
#'   \code{AIC}, \code{BIC} and \code{plot}.
#'
#' @examples
#' set.seed(3)
#' y <- rxgamma(200, theta = 1.5)
#' fit <- xg_fit(y, "xgamma")
#' fit
#' confint(fit)
#' coef(xg_fit(y, "xgamma", method = "ad"))
#'
#' # right-censored data
#' cens <- rexp(200, 0.2)
#' coef(xg_fit(pmin(y, cens), "xgamma", censored = cens < y))
#' @export
xg_fit <- function(data, name = "xgamma", method = c("mle", "mom", "lse", "wlse", "cvm", "ad", "mps"),
                   censored = NULL, left = NULL, interval = NULL, fixed = list(), start = list()) {
  method <- match.arg(method)
  f <- FAMILY[[name]]
  if (is.null(f)) stop("unknown distribution: ", name, "; see xg_catalogue()")
  x <- if (missing(data) || is.null(data)) numeric(0) else as.numeric(data)
  rc <- if (is.null(censored)) rep(FALSE, length(x)) else as.logical(censored)
  lc <- if (is.null(left)) rep(FALSE, length(x)) else as.logical(left)
  if (length(rc) != length(x) || length(lc) != length(x)) stop("'censored' and 'left' must match 'data'")
  if (anyNA(x) || anyNA(rc) || anyNA(lc)) stop("missing values are not allowed")
  if (any(rc & lc)) stop("an observation cannot be both right- and left-censored")
  iv <- NULL
  if (!is.null(interval)) {
    iv <- matrix(as.numeric(as.matrix(interval)), ncol = 2L)
    if (anyNA(iv) || any(iv[, 1L] >= iv[, 2L])) stop("'interval' needs lower < upper in every row")
  }
  cens <- any(rc | lc) || !is.null(iv)
  n <- length(x) + if (is.null(iv)) 0L else nrow(iv)
  if (n == 0L) stop("no data")
  if (cens && method != "mle") stop("censored data need method = 'mle'")
  if (f$discrete && !method %in% c("mle", "mom")) stop("discrete distributions support 'mle' and 'mom'")
  for (p in intersect(f$pars, c("lower", "upper", "m")))
    if (is.null(fixed[[p]])) {
      if (is.null(start[[p]])) stop("give '", p, "' in 'fixed'")
      fixed[[p]] <- start[[p]]
    }
  if (length(setdiff(c(names(fixed), names(start)), f$pars)))
    stop(name, " has parameters: ", paste(f$pars, collapse = ", "))
  free <- setdiff(f$pars, names(fixed))
  dom <- lapply(free, function(p) .dom(name, p))
  to_free <- function(d, v) if (is.finite(d[1]) && is.finite(d[2])) stats::qlogis(min(max((v - d[1]) / (d[2] - d[1]), 1e-6), 1 - 1e-6)) else
    if (is.finite(d[1])) log(max(v - d[1], 1e-8)) else v
  from_free <- function(d, z) if (is.finite(d[1]) && is.finite(d[2])) d[1] + (d[2] - d[1]) * stats::plogis(max(min(z, 30), -30)) else
    if (is.finite(d[1])) d[1] + exp(max(min(z, 30), -30)) else z
  full <- function(v) { out <- c(fixed, stats::setNames(as.list(v), free)); stats::setNames(as.numeric(out[f$pars]), f$pars) }
  nat <- function(z) vapply(seq_along(free), function(i) from_free(dom[[i]], z[i]), 0)
  exact <- x[!(rc | lc)]
  loglik <- function(v) {
    law <- .law(name, full(v))
    if (is.null(law)) return(-Inf)
    ll <- sum(log(law$d(exact)))
    if (any(rc)) ll <- ll + sum(log(law$s(x[rc])))
    if (any(lc)) ll <- ll + sum(log(law$p(x[lc])))
    if (!is.null(iv)) {
      lo <- law$p(iv[, 1L]); up <- law$p(iv[, 2L])
      mass <- ifelse(lo < 0.5, up - lo, law$s(iv[, 1L]) - law$s(iv[, 2L]))
      ll <- ll + sum(log(pmax(mass, 0)))
    }
    ll
  }
  sx <- sort(x); i <- seq_along(x)
  obj <- function(z) {
    v <- nat(z)
    val <- tryCatch(suppressWarnings({
      if (method == "mle") -loglik(v) else {
        law <- .law(name, full(v))
        if (is.null(law)) Inf else if (method == "mom") {
          sum(vapply(seq_along(free), function(r) {
            m <- if (f$discrete) { k <- 0:max(200, 10 * max(x)); sum(k^r * law$d(k)) } else
              stats::integrate(function(u) law$q(u)^r, 0, 1, rel.tol = 1e-8, subdivisions = 200L)$value
            e <- mean(x^r); ((m - e) / (abs(e) + 1e-12))^2 }, 0))
        } else {
          u <- law$p(sx)
          switch(method,
            lse = sum((u - i / (n + 1))^2),
            wlse = sum((n + 1)^2 * (n + 2) / (i * (n - i + 1)) * (u - i / (n + 1))^2),
            cvm = .edf(u)[["CvM"]], ad = .edf(u)[["AD"]],
            mps = { d <- diff(c(0, u, 1)); ties <- d <= 0
                    if (any(ties)) d[ties] <- pmax(law$d(c(sx, sx[n])[ties]), 1e-300)
                    -sum(log(d)) })
        }
      }
    }), error = function(e) 1e12)
    if (is.finite(val)) val else 1e12
  }
  est <- numeric(0); converged <- TRUE
  if (length(free)) {
    z0 <- vapply(seq_along(free), function(j) to_free(dom[[j]], if (is.null(start[[free[j]]])) dom[[j]][3] else start[[free[j]]]), 0)
    starts <- if (length(start)) list(z0) else list(z0, z0 + 1, z0 - 1)
    centre <- mean(c(x, if (!is.null(iv)) rowMeans(iv)))
    if (!length(start) && free[1] == "theta" && is.finite(centre) && centre > 0) {
      z1 <- z0; z1[1] <- log(1.5 / centre); starts <- c(starts, list(z1))
    }
    run <- function(s) {
      if (length(free) == 1L) {
        o <- stats::optimize(obj, c(s - 8, s + 8), tol = 1e-10)
        list(par = o$minimum, value = o$objective, convergence = 0L)
      } else stats::optim(s, obj, method = "Nelder-Mead", control = list(reltol = 1e-13, maxit = 1000L * length(free)))
    }
    fits <- lapply(starts, run)
    best <- fits[[which.min(vapply(fits, function(o) o$value, 0))]]
    if (length(free) > 1L) best <- run(best$par)
    converged <- best$convergence == 0L && best$value < 1e12
    est <- nat(best$par)
  }
  par <- full(est)
  ll <- loglik(est)
  k <- length(free)
  se <- stats::setNames(rep(NA_real_, k), free)
  V <- matrix(NA_real_, k, k, dimnames = list(free, free))
  if (method == "mle" && k) {
    h <- 1e-4 * pmax(abs(est), 0.1); H <- matrix(0, k, k)
    g <- function(v) -suppressWarnings(loglik(v))
    for (a in seq_len(k)) for (b in a:k) {
      ea <- replace(numeric(k), a, h[a]); eb <- replace(numeric(k), b, h[b])
      H[a, b] <- H[b, a] <- (g(est + ea + eb) - g(est + ea - eb) - g(est - ea + eb) + g(est - ea - eb)) / (4 * h[a] * h[b])
    }
    W <- if (all(is.finite(H))) tryCatch(solve(H), error = function(e) NULL) else NULL
    if (!is.null(W) && all(diag(W) > 0)) {
      V[] <- W
      se[] <- sqrt(diag(W))
    }
  }
  structure(list(distribution = name, method = method, estimate = par, se = se, vcov = V, loglik = ll, n = n,
                 aic = 2 * k - 2 * ll, bic = k * log(n) - 2 * ll, converged = converged,
                 gof = if (!f$discrete && !cens) .edf(.law(name, par)$p(sx)) else NULL,
                 fixed = fixed, free = free, data = x, censored = cens),
            class = "xgfit")
}

#' Compare several distributions on the same data
#'
#' @inheritParams xg_fit
#' @param names Character vector of distribution names.
#' @param ... Further arguments passed to \code{\link{xg_fit}}.
#' @return A data frame with one row per distribution (\code{logLik}, \code{AIC},
#'   \code{BIC} and, for complete continuous data, the goodness-of-fit statistics), sorted
#'   by \code{AIC}.
#' @examples
#' set.seed(3)
#' y <- rxgamma(200, theta = 1.5)
#' xg_compare(y, c("xgamma", "xgamma2", "xg_weibull"))
#' @export
xg_compare <- function(data, names, ...) {
  fits <- lapply(names, function(nm) xg_fit(data, nm, ...))
  stat <- function(z, key) if (is.null(z$gof)) NA_real_ else z$gof[[key]]
  tab <- data.frame(distribution = names, logLik = vapply(fits, function(z) z$loglik, 0),
                    AIC = vapply(fits, function(z) z$aic, 0), BIC = vapply(fits, function(z) z$bic, 0),
                    KS = vapply(fits, stat, 0, "KS"), CvM = vapply(fits, stat, 0, "CvM"),
                    AD = vapply(fits, stat, 0, "AD"), stringsAsFactors = FALSE)
  tab <- tab[order(tab$AIC), ]
  row.names(tab) <- NULL
  tab
}

#' Goodness of fit with a parametric bootstrap
#'
#' The usual p-values of the Kolmogorov-Smirnov, Cramer-von Mises and Anderson-Darling
#' tests are not valid when parameters are estimated from the same data. This function
#' refits the model to samples drawn from the fitted distribution.
#'
#' @param object An \code{"xgfit"} object fitted to complete continuous data.
#' @param B Number of bootstrap samples; \code{0} returns the statistics only.
#' @return A data frame with the statistics and, if \code{B > 0}, the bootstrap p-values.
#' @examples
#' set.seed(3)
#' y <- rxgamma(100, theta = 1.5)
#' xg_gof(xg_fit(y, "xgamma"), B = 49)
#' @export
xg_gof <- function(object, B = 0) {
  if (!inherits(object, "xgfit")) stop("'object' must be an xgfit")
  if (is.null(object$gof)) stop("goodness-of-fit statistics need complete continuous data")
  out <- data.frame(statistic = names(object$gof), value = unname(object$gof), stringsAsFactors = FALSE)
  if (B > 0) {
    law <- .law(object$distribution, object$estimate)
    hits <- rep(1, 3L)
    for (b in seq_len(B)) {
      y <- law$q(stats::runif(object$n))
      r <- xg_fit(y, object$distribution, method = object$method, fixed = object$fixed,
                  start = as.list(object$estimate[object$free]))
      hits <- hits + (r$gof >= object$gof)
    }
    out$p.value <- unname(hits / (B + 1))
  }
  out
}

#' Methods for fitted xgamma-family models
#'
#' @param x,object An object of class \code{"xgfit"}.
#' @param digits Number of significant digits.
#' @param level Confidence level.
#' @param ... Ignored, or passed to \code{plot}.
#' @return \code{coef} returns the estimated parameters (fixed ones excluded), \code{vcov}
#'   their covariance matrix, \code{logLik} an object of class \code{"logLik"},
#'   \code{nobs} the sample size, and \code{summary} a data frame of estimates with
#'   standard errors and Wald limits. \code{print} and \code{plot} return \code{x}
#'   invisibly.
#' @examples
#' set.seed(3)
#' fit <- xg_fit(rxgamma(200, theta = 1.5), "xgamma")
#' summary(fit)
#' logLik(fit)
#' AIC(fit)
#' plot(fit)
#' @name xgfit-methods
NULL

#' @rdname xgfit-methods
#' @export
print.xgfit <- function(x, digits = 4, ...) {
  cat("Distribution: ", x$distribution, "   method: ", x$method, "   n = ", x$n, "\n", sep = "")
  print(data.frame(estimate = x$estimate, se = x$se[names(x$estimate)]), digits = digits)
  cat("logLik = ", format(x$loglik, digits = 6), "   AIC = ", format(x$aic, digits = 6),
      "   BIC = ", format(x$bic, digits = 6), "\n", sep = "")
  if (!is.null(x$gof)) cat("KS = ", format(x$gof[["KS"]], digits = digits), "   CvM = ",
                           format(x$gof[["CvM"]], digits = digits), "   AD = ",
                           format(x$gof[["AD"]], digits = digits), "\n", sep = "")
  if (!x$converged) cat("Warning: the optimiser did not converge\n")
  invisible(x)
}

#' @rdname xgfit-methods
#' @export
summary.xgfit <- function(object, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  est <- coef.xgfit(object)
  data.frame(estimate = est, se = object$se, lower = est - z * object$se, upper = est + z * object$se,
             row.names = object$free)
}

#' @rdname xgfit-methods
#' @export
coef.xgfit <- function(object, ...) object$estimate[object$free]

#' @rdname xgfit-methods
#' @export
vcov.xgfit <- function(object, ...) object$vcov

#' @rdname xgfit-methods
#' @export
logLik.xgfit <- function(object, ...)
  structure(object$loglik, df = length(object$free), nobs = object$n, class = "logLik")

#' @rdname xgfit-methods
#' @export
nobs.xgfit <- function(object, ...) object$n

#' @rdname xgfit-methods
#' @export
plot.xgfit <- function(x, ...) {
  if (x$censored || !length(x$data)) stop("plot() needs complete data")
  law <- .law(x$distribution, x$estimate)
  if (FAMILY[[x$distribution]]$discrete) {
    k <- 0:max(x$data)
    obs <- tabulate(x$data + 1L, nbins = length(k)) / length(x$data)
    graphics::plot(k, obs, type = "h", lwd = 3, xlab = "count", ylab = "probability", main = x$distribution, ...)
    graphics::points(k, law$d(k), pch = 19, col = "firebrick")
  } else {
    g <- seq(min(x$data), max(x$data), length.out = 400L)
    h <- graphics::hist(x$data, plot = FALSE, breaks = "FD")
    y <- law$d(g)
    args <- list(...)
    defaults <- list(x = h, freq = FALSE, main = x$distribution, xlab = "x",
                     ylim = c(0, max(h$density, y[is.finite(y)])))
    do.call(graphics::plot, c(args, defaults[setdiff(names(defaults), names(args))]))
    graphics::lines(g, y, lwd = 2, col = "firebrick")
  }
  invisible(x)
}
