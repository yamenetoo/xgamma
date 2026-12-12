#' Bivariate xgamma distribution with a Farlie-Gumbel-Morgenstern copula
#'
#' Two xgamma margins joined by the FGM copula,
#' \eqn{C(u,v) = uv\{1 + \rho(1-u)(1-v)\}}.
#'
#' @param x,y Vectors of quantiles.
#' @param n Number of pairs to generate.
#' @param theta1,theta2 Rates of the two xgamma margins, positive.
#' @param rho Dependence parameter in \eqn{[-1, 1]}.
#' @return \code{dbxg} and \code{pbxg} return the joint density and distribution function;
#'   \code{rbxg} returns a matrix with columns \code{x} and \code{y}.
#' @examples
#' dbxg(1, 2, theta1 = 1.5, theta2 = 1, rho = 0.5)
#' set.seed(1)
#' rbxg(3, 1.5, 1, 0.5)
#' @export
dbxg <- function(x, y, theta1, theta2, rho) {
  .check_bxg(theta1, theta2, rho)
  a <- xg_law(theta1); b <- xg_law(theta2)
  a$d(x) * b$d(y) * (1 + rho * (1 - 2 * a$p(x)) * (1 - 2 * b$p(y)))
}

#' @rdname dbxg
#' @export
pbxg <- function(x, y, theta1, theta2, rho) {
  .check_bxg(theta1, theta2, rho)
  u <- xg_law(theta1)$p(x); v <- xg_law(theta2)$p(y)
  u * v * (1 + rho * (1 - u) * (1 - v))
}

#' @rdname dbxg
#' @export
rbxg <- function(n, theta1, theta2, rho) {
  .check_bxg(theta1, theta2, rho)
  u <- stats::runif(n); t <- stats::runif(n); a <- rho * (1 - 2 * u)
  v <- 2 * t / (1 + a + sqrt((1 + a)^2 - 4 * a * t))
  cbind(x = xg_law(theta1)$q(u), y = xg_law(theta2)$q(v))
}

.check_bxg <- function(theta1, theta2, rho) {
  stopifnot(length(theta1) == 1L, length(theta2) == 1L, length(rho) == 1L,
            theta1 > 0, theta2 > 0, abs(rho) <= 1)
}

#' Parameters of the quasi and new extended xgamma distributions
#'
#' The quasi xgamma and the new extended xgamma distributions are the two-parameter
#' xgamma law (\code{xgamma2}) written with other parameters. These functions return the
#' \code{alpha} of \code{xgamma2} that gives the same distribution.
#'
#' @param eta Parameter of the quasi xgamma distribution.
#' @param b Parameter of the new extended xgamma distribution.
#' @param theta Rate parameter.
#' @return A numeric vector of values of \code{alpha}.
#' @examples
#' dxgamma2(1, theta = 1.5, alpha = alpha_from_quasi(eta = 0.7, theta = 1.5))
#' alpha_from_new_extended(b = 2, theta = 1.5)
#' @export
alpha_from_quasi <- function(eta, theta) theta / eta

#' @rdname alpha_from_quasi
#' @export
alpha_from_new_extended <- function(b, theta) b / theta

#' XG-G and odds XG-G distributions on any baseline
#'
#' Build the XG-G family, \eqn{F(x) = F_{XG}(-\log(1 - G(x)))}, or the odds XG-G family,
#' \eqn{F(x) = F_{XG}(G(x) / (1 - G(x)))}, on a continuous baseline with distribution
#' function \eqn{G} and density \eqn{g} that you supply.
#'
#' @param pbase Distribution function of the baseline, a function of \code{q}.
#' @param dbase Density of the baseline, a function of \code{x}.
#' @param theta Rate of the xgamma generator, positive.
#' @param qbase Optional quantile function of the baseline. Without it the quantiles are
#'   found numerically.
#' @param support Lower and upper ends of the support of the baseline.
#'
#' @return A list of functions \code{d}, \code{p}, \code{s} (survival), \code{q} and
#'   \code{r}.
#'
#' @examples
#' g <- xg_g(pbase = function(q) pgamma(q, 2), dbase = function(x) dgamma(x, 2), theta = 1.2)
#' g$d(1)
#' g$q(0.5)
#' set.seed(1)
#' g$r(3)
#' @export
xg_g <- function(pbase, dbase, theta, qbase = NULL, support = c(0, Inf)) {
  .custom(xg_g_law, pbase, dbase, theta, qbase, support)
}

#' @rdname xg_g
#' @export
odds_xg_g <- function(pbase, dbase, theta, qbase = NULL, support = c(0, Inf)) {
  .custom(odds_xg_g_law, pbase, dbase, theta, qbase, support)
}

.custom <- function(family, pbase, dbase, theta, qbase, support) {
  stopifnot(is.function(pbase), is.function(dbase), length(theta) == 1L, theta > 0,
            length(support) == 2L, support[1L] < support[2L])
  b <- new_law(dbase, pbase, lo = support[1L], hi = support[2L])
  if (!is.null(qbase)) {
    b$q <- qbase
    b$isf <- function(u) qbase(1 - u)
  }
  law <- family(xg_law(theta), b)
  list(d = law$d, p = law$p, s = law$s, q = law$q,
       r = function(n) law$q(stats::runif(if (length(n) > 1L) length(n) else n)))
}

#' Moments of a family member
#'
#' Mean, variance, standard deviation, skewness and kurtosis, computed numerically
#' (integration of the quantile function, or summation for counts).
#'
#' @inheritParams xg_d
#' @param ... Scalar parameters of the distribution.
#' @return A named numeric vector \code{c(mean, variance, sd, skewness, kurtosis)}.
#'   An entry is \code{Inf} or \code{NA} when the moment does not exist or the numerical
#'   computation does not converge.
#' @examples
#' xg_moments("xgamma", theta = 1.5)
#' xg_moments("xgamma_poisson", theta = 1.5, alpha = 2)
#' @export
xg_moments <- function(name, ...) {
  a <- .check_pars(name, list(...))
  if (any(lengths(a) != 1L)) stop("xg_moments() needs scalar parameters")
  law <- .law(name, unlist(a))
  if (is.null(law)) stop("parameters are outside their domain")
  raw <- vapply(1:4, function(r) {
    if (FAMILY[[name]]$discrete) {
      k <- 0
      total <- 0
      repeat {
        j <- k:(k + 999)
        term <- j^r * law$d(j)
        total <- total + sum(term)
        k <- k + 1000
        if (law$s(k - 1) < 1e-14 && sum(term) <= 1e-10 * max(total, 1)) break
        if (k > 1e6) return(NA_real_)
      }
      total
    } else {
      # the upper half is integrated through the survival quantile, which keeps precision in the tail
      one <- function(f) stats::integrate(function(u) f(u)^r, 0, 0.5, rel.tol = 1e-9, subdivisions = 500L)$value
      tryCatch(one(law$q) + one(law$isf), error = function(e) NA_real_)
    }
  }, 0)
  # moments of these laws do not exist beyond a tail index
  limit <- .tail_index(name, unlist(a))
  raw[seq_len(4) >= limit] <- Inf
  m <- raw[1L]
  v <- raw[2L] - m^2
  if (!is.finite(raw[2L])) v <- if (is.finite(m)) Inf else NA_real_
  c(mean = m, variance = v, sd = sqrt(v),
    skewness = if (is.finite(raw[3L]) && is.finite(v)) (raw[3L] - 3 * m * raw[2L] + 2 * m^3) / v^1.5 else NA_real_,
    kurtosis = if (is.finite(raw[4L]) && is.finite(v))
      (raw[4L] - 4 * m * raw[3L] + 6 * m^2 * raw[2L] - 3 * m^4) / v^2 else NA_real_)
}

# smallest order r for which E[X^r] is infinite
.tail_index <- function(name, a) {
  if (name == "xgamma_inverse") return(1)
  if (name == "xgamma_inverse_transmuted") return(if (a[["lam"]] == 1) 2 else 1)
  if (name %in% c("xg_lomax", "xg_frechet")) return(a[["k"]] * a[["theta"]])
  if (name == "xg_burr12") return(a[["c"]] * a[["k"]] * a[["theta"]])
  if (name == "xgamma_geninverse") return(a[["power"]])
  if (name == "xgamma_ratio") return(1)
  Inf
}
