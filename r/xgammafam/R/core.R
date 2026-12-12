# Parameter checking, recycling and evaluation shared by every family member.

.check_pars <- function(name, a) {
  f <- FAMILY[[name]]
  if (is.null(f)) stop("unknown distribution: ", name, "; see xg_catalogue()", call. = FALSE)
  if (length(a) != length(f$pars))
    stop(name, " needs parameters: ", paste(f$pars, collapse = ", "), call. = FALSE)
  nm <- names(a)
  if (is.null(nm)) nm <- rep("", length(a))
  unknown <- setdiff(nm[nm != ""], f$pars)
  if (length(unknown)) stop("unknown parameter(s) for ", name, ": ", paste(unknown, collapse = ", "), call. = FALSE)
  nm[nm == ""] <- setdiff(f$pars, nm[nm != ""])
  names(a) <- nm
  a <- a[f$pars]
  if (any(vapply(a, function(v) !(is.numeric(v) || all(is.na(v))), TRUE)))
    stop("parameters must be numeric", call. = FALSE)
  lapply(a, as.numeric)
}

# parameter domains: c(lower, upper, start, closed)
.dom <- function(name, par) {
  if (par == "mu") return(c(-Inf, Inf, 0, 0))
  if (par == "lam" && grepl("transmuted", name)) return(c(-1, 1, 0, 1))
  if (par == "prob") return(c(0, 1, 0.5, 0))
  if (par == "pzero") return(c(0, 1, 0.2, 1))
  if (par %in% c("alpha", "mix", "r")) return(c(0, Inf, 1, 1))
  if (par %in% c("c", "k") && name != "xgamma_doubleweighted") return(c(0, Inf, 2, 0))
  if (par == "a" && name == "xgamma_alphapower") return(c(0, Inf, 1.5, 0))
  c(0, Inf, 1, 0)
}

# the law for one set of scalar parameters, or NULL when they are outside the domain
.law <- function(name, a) {
  a <- stats::setNames(as.numeric(a), names(a))
  if (anyNA(a)) return(NULL)
  for (p in setdiff(names(a), c("lower", "upper", "m"))) {
    d <- .dom(name, p)
    ok <- if (d[4] == 1) a[[p]] >= d[1] && a[[p]] <= d[2] else a[[p]] > d[1] && a[[p]] < d[2]
    if (!isTRUE(ok) || is.infinite(a[[p]])) return(NULL)
  }
  if ("m" %in% names(a) && (a[["m"]] < 1 || abs(a[["m"]] - round(a[["m"]])) > 1e-8)) return(NULL)
  if ("upper" %in% names(a)) {
    lower <- if ("lower" %in% names(a)) a[["lower"]] else 0
    if (!(a[["upper"]] > lower) || lower < 0) return(NULL)
  }
  if (grepl("lindleyquasi", name) && !lq_valid(a[["theta"]], a[["lam"]])) return(NULL)
  FAMILY[[name]]$build(unname(a))
}

# evaluate 'what' (d, p, s, q, isf) at x, recycling x and the parameters as R does
.eval <- function(name, what, x, a) {
  a <- .check_pars(name, a)
  keep <- attributes(x)
  x <- as.numeric(x)
  lens <- lengths(a)
  if (all(lens == 1L)) {
    law <- .law(name, unlist(a))
    if (is.null(law)) {
      warning("NaNs produced", call. = FALSE)
      out <- rep(NaN, length(x))
    } else out <- law[[what]](x)
    if (length(out) == length(keep$names) || !is.null(keep$dim)) attributes(out) <- keep
    return(out)
  }
  if (any(lens == 0L) || length(x) == 0L) return(numeric(0))
  n <- max(length(x), lens)
  x <- rep_len(x, n)
  par <- do.call(cbind, lapply(a, rep_len, n))
  key <- do.call(paste, c(lapply(seq_len(ncol(par)), function(j) sprintf("%.17g", par[, j])), sep = "|"))
  out <- numeric(n)
  bad <- FALSE
  for (i in split(seq_len(n), key)) {
    law <- .law(name, par[i[1L], ])
    if (is.null(law)) {
      out[i] <- NaN
      bad <- TRUE
    } else out[i] <- law[[what]](x[i])
  }
  if (bad) warning("NaNs produced", call. = FALSE)
  out
}

#' Evaluate any member of the family by name
#'
#' Generic forms of the functions \code{d<name>()}, \code{p<name>()}, \code{q<name>()},
#' \code{r<name>()}, \code{h<name>()} and \code{s<name>()}. Use them when the distribution
#' is chosen at run time. \code{\link{xg_catalogue}} lists the names and their parameters.
#'
#' @param x,q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of observations. If \code{length(n) > 1}, the length is used.
#' @param name Name of the distribution, for example \code{"xgamma2"}.
#' @param ... Parameters of the distribution, preferably named. Vectors are recycled.
#' @param log,log.p Logical; if \code{TRUE}, probabilities are given as logarithms.
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are \eqn{P(X \le x)},
#'   otherwise \eqn{P(X > x)}.
#'
#' @return A numeric vector: the density or mass (\code{xg_d}), the distribution function
#'   (\code{xg_p}), quantiles (\code{xg_q}), random values (\code{xg_r}), the hazard rate
#'   (\code{xg_h}) or the survival function (\code{xg_s}). Parameters outside their domain
#'   give \code{NaN} with a warning.
#'
#' @examples
#' xg_d(1, "xgamma", theta = 1.5)
#' xg_q(c(0.25, 0.5, 0.75), "xgamma2", theta = 1.5, alpha = 2)
#' set.seed(1)
#' xg_r(5, "xgamma_unit", theta = 2)
#' @export
xg_d <- function(x, name, ..., log = FALSE) {
  v <- .eval(name, "d", x, list(...))
  if (log) base::log(v) else v
}

#' @rdname xg_d
#' @export
xg_p <- function(q, name, ..., lower.tail = TRUE, log.p = FALSE) {
  v <- .eval(name, if (lower.tail) "p" else "s", q, list(...))
  if (log.p) base::log(v) else v
}

#' @rdname xg_d
#' @export
xg_q <- function(p, name, ..., lower.tail = TRUE, log.p = FALSE) {
  if (log.p) p <- exp(p)
  .eval(name, if (lower.tail) "q" else "isf", p, list(...))
}

#' @rdname xg_d
#' @export
xg_r <- function(n, name, ...) {
  if (length(n) > 1L) n <- length(n)
  .eval(name, "q", stats::runif(n), lapply(list(...), function(v) if (length(v) > 1L) rep_len(v, n) else v))
}

#' @rdname xg_d
#' @export
xg_h <- function(x, name, ...) xg_d(x, name, ...) / xg_p(x, name, ..., lower.tail = FALSE)

#' @rdname xg_d
#' @export
xg_s <- function(x, name, ...) xg_p(x, name, ..., lower.tail = FALSE)

#' The distributions of the family
#'
#' @return A data frame with one row per distribution: its \code{name}, its
#'   \code{parameters}, whether it is \code{discrete}, and its verification \code{status}:
#'   \code{"checked"} (formulas compared with a source that was read), \code{"definition"}
#'   (built from the standard definition of the construction, not compared with the paper)
#'   or \code{"assumed"} (the source was not read or its text was unreliable; check it
#'   before citing).
#' @examples
#' cat <- xg_catalogue()
#' nrow(cat)
#' head(cat)
#' table(cat$status)
#' @export
xg_catalogue <- function() data.frame(
  name = names(FAMILY),
  parameters = vapply(FAMILY, function(f) paste(f$pars, collapse = ", "), ""),
  discrete = vapply(FAMILY, function(f) f$discrete, TRUE),
  status = vapply(FAMILY, function(f) f$status, ""), row.names = NULL, stringsAsFactors = FALSE)
