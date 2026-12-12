# A "law" is a list(d, p, s, q, lo, hi): a distribution with fixed parameters.
# Transforms and generators map law -> law, mirroring the Python package.

.inside <- function(x, lo, hi, fn, below, above) {
  out <- ifelse(x <= lo, below, above)
  m <- !is.na(x) & x > lo & x < hi
  if (any(m)) out[m] <- fn(x[m])
  out[is.na(x)] <- NA_real_
  out
}

# vectorised bisection on the cdf (or on the survival function for the upper tail)
.solve <- function(u, upper, cdf, sf, lo_s, hi_s) {
  n <- length(u)
  lo <- rep(if (is.finite(lo_s)) lo_s else -1, n)
  hi <- rep(if (is.finite(hi_s)) hi_s else 1, n)
  too_low <- function(x) {
    r <- if (upper) sf(x) > u else cdf(x) < u
    r[is.na(r)] <- FALSE
    r
  }
  if (!is.finite(hi_s)) for (i in 1:1100) {
    m <- too_low(hi)
    if (!any(m)) break
    hi[m] <- abs(hi[m]) * 2 + 1
  }
  if (!is.finite(lo_s)) for (i in 1:1100) {
    m <- !too_low(lo)
    if (!any(m)) break
    lo[m] <- -(abs(lo[m]) * 2 + 1)
  }
  for (i in 1:200) {
    mid <- 0.5 * (lo + hi)
    g <- lo >= 0 & hi > 4 * pmax(lo, 1e-300)
    mid[g] <- sqrt(pmax(lo[g], 1e-300) * hi[g])
    m <- too_low(mid)
    lo[m] <- mid[m]
    hi[!m] <- mid[!m]
    if (all(hi - lo <= 4e-16 * abs(hi) + 1e-300)) break
  }
  out <- 0.5 * (lo + hi)
  target <- if (upper) 1 - u else u
  out[which(target <= 0)] <- lo_s
  out[which(target >= 1)] <- hi_s
  out[is.na(u) | u < 0 | u > 1] <- NaN
  out
}

new_law <- function(d, p, s = NULL, q = NULL, isf = NULL, lo = 0, hi = Inf) {
  force(d); force(p); force(lo); force(hi)
  cdf <- function(x) .inside(x, lo, hi, p, 0, 1)
  sf <- if (is.null(s)) function(x) 1 - cdf(x) else function(x) .inside(x, lo, hi, s, 1, 0)
  quant <- if (is.null(q)) function(u) .solve(u, FALSE, cdf, sf, lo, hi) else q
  upper <- if (!is.null(isf)) isf else if (!is.null(q)) function(u) q(1 - u) else
    function(u) .solve(u, TRUE, cdf, sf, lo, hi)
  list(d = function(x) .inside(x, lo, hi, d, 0, 0), p = cdf, s = sf, q = quant, isf = upper, lo = lo, hi = hi)
}

gamma_mix <- function(theta, shapes, weights) {
  mix <- function(f) function(x) {
    out <- 0
    for (i in seq_along(shapes)) out <- out + weights[i] * f(x, shapes[i])
    out
  }
  new_law(mix(function(x, k) stats::dgamma(x, k, rate = theta)),
          mix(function(x, k) stats::pgamma(x, k, rate = theta)),
          mix(function(x, k) stats::pgamma(x, k, rate = theta, lower.tail = FALSE)))
}

# ---- transforms -------------------------------------------------------------
tr_power <- function(b, k) new_law(
  function(y) k * y^(k - 1) * b$d(y^k), function(y) b$p(y^k), function(y) b$s(y^k),
  q = function(u) b$q(u)^(1 / k), isf = function(u) b$isf(u)^(1 / k))

tr_inverse <- function(b, k = 1) new_law(
  function(y) { v <- k * y^(-k - 1) * b$d(y^-k); v[!is.finite(v)] <- 0; v },
  function(y) b$s(y^-k), function(y) b$p(y^-k),
  q = function(u) b$isf(u)^(-1 / k), isf = function(u) b$q(u)^(-1 / k))

tr_negexp <- function(b) new_law(
  function(y) b$d(-log(y)) / y, function(y) b$s(-log(y)), function(y) b$p(-log(y)),
  q = function(u) exp(-b$isf(u)), isf = function(u) exp(-b$q(u)), lo = 0, hi = 1)

tr_unit <- function(b) {
  inv <- function(x) ifelse(is.infinite(x), 1, x / (1 + x))
  new_law(function(y) b$d(y / (1 - y)) / (1 - y)^2, function(y) b$p(y / (1 - y)),
          function(y) b$s(y / (1 - y)), q = function(u) inv(b$q(u)), isf = function(u) inv(b$isf(u)),
          lo = 0, hi = 1)
}

# ---- generators --------------------------------------------------------------
distort <- function(b, H, h, Hinv, Hbar = NULL, Hbarinv = NULL) new_law(
  function(y) { d <- b$d(y); ifelse(d > 0, h(b$p(y), b$s(y)) * d, 0) },
  function(y) H(b$p(y), b$s(y)),
  if (is.null(Hbar)) NULL else function(y) Hbar(b$p(y), b$s(y)),
  q = function(u) b$q(Hinv(u)),
  isf = if (is.null(Hbarinv)) NULL else function(u) b$isf(Hbarinv(u)),
  lo = b$lo, hi = b$hi)

g_expo <- function(b, a) distort(b, function(F, S) F^a, function(F, S) a * F^(a - 1),
  function(u) u^(1 / a), function(F, S) -expm1(a * log1p(-S)), function(u) -expm1(log1p(-u) / a))

g_expgen <- function(b, a, bb) distort(b, function(F, S) (-expm1(a * log(S)))^bb,
  function(F, S) a * bb * S^(a - 1) * (-expm1(a * log(S)))^(bb - 1),
  function(u) -expm1(log1p(-u^(1 / bb)) / a))

g_mo <- function(b, a) distort(b, function(F, S) F / (F + a * S), function(F, S) a / (F + a * S)^2,
  function(u) a * u / (1 - u + a * u), function(F, S) a * S / (F + a * S),
  function(u) u / (a * (1 - u) + u))

g_halflogistic <- function(b, lam) distort(b, function(F, S) -expm1(lam * log(S)) / (1 + S^lam),
  function(F, S) 2 * lam * S^(lam - 1) / (1 + S^lam)^2,
  function(u) -expm1(log((1 - u) / (1 + u)) / lam), function(F, S) 2 * S^lam / (1 + S^lam),
  function(u) (u / (2 - u))^(1 / lam))

g_transmuted <- function(b, lam) distort(b, function(F, S) F * (1 + lam * S),
  function(F, S) 1 + lam - 2 * lam * F,
  function(u) 2 * u / (1 + lam + sqrt((1 + lam)^2 - 4 * lam * u)),
  function(F, S) S * (1 - lam * F),
  function(u) 2 * u / (1 - lam + sqrt((1 - lam)^2 + 4 * lam * u)))

g_alphapower <- function(b, a) {
  la <- log(a)
  if (abs(la) < 1e-8) return(b)
  distort(b, function(F, S) expm1(F * la) / expm1(la), function(F, S) la * exp(F * la) / expm1(la),
          function(u) log1p(u * expm1(la)) / la)
}

g_oll <- function(b, a) distort(b, function(F, S) F^a / (F^a + S^a),
  function(F, S) a * (F * S)^(a - 1) / (F^a + S^a)^2,
  function(u) u^(1 / a) / (u^(1 / a) + (1 - u)^(1 / a)), function(F, S) S^a / (F^a + S^a),
  function(u) u^(1 / a) / (u^(1 / a) + (1 - u)^(1 / a)))

g_truncated <- function(b, lower, upper) {
  Fl <- b$p(lower); Fu <- b$p(upper); Sl <- b$s(lower); Su <- b$s(upper)
  Z <- if (Fl < 0.5) Fu - Fl else Sl - Su
  new_law(function(y) b$d(y) / Z, function(y) (b$p(y) - Fl) / Z, function(y) (b$s(y) - Su) / Z,
          q = function(u) b$q(Fl + u * Z), isf = function(u) b$isf(Su + u * Z),
          lo = max(lower, b$lo), hi = min(upper, b$hi))
}

g_geometric <- function(b, prob, kind) g_mo(b, if (kind == "min") 1 - prob else 1 / (1 - prob))

g_zpoisson <- function(b, lam, kind) {
  Z <- expm1(lam)
  if (kind == "max")
    return(distort(b, function(F, S) expm1(lam * F) / Z, function(F, S) lam * exp(lam * F) / Z,
                   function(u) log1p(u * Z) / lam))
  distort(b, function(F, S) 1 - expm1(lam * S) / Z, function(F, S) lam * exp(lam * S) / Z,
          function(u) 1 - log1p((1 - u) * Z) / lam, function(F, S) expm1(lam * S) / Z,
          function(u) log1p(u * Z) / lam)
}

# outer(V(x)) for increasing V: the T-X construction
through <- function(outer, V, dV, Vinv, lo, hi) new_law(
  function(x) { v <- V(x); d <- outer$d(v); ifelse(d > 0, d * dV(x), 0) },
  function(x) outer$p(V(x)), function(x) outer$s(V(x)),
  q = function(u) Vinv(outer$q(u)), isf = function(u) Vinv(outer$isf(u)), lo = lo, hi = hi)

# baseline laws for the generators
base_law <- function(name, p) switch(name,
  exponential = new_law(function(x) stats::dexp(x, p[1]), function(x) stats::pexp(x, p[1]),
    function(x) stats::pexp(x, p[1], lower.tail = FALSE), q = function(u) stats::qexp(u, p[1]),
    isf = function(u) stats::qexp(u, p[1], lower.tail = FALSE)),
  weibull = new_law(function(x) stats::dweibull(x, p[1], p[2]), function(x) stats::pweibull(x, p[1], p[2]),
    function(x) stats::pweibull(x, p[1], p[2], lower.tail = FALSE),
    q = function(u) stats::qweibull(u, p[1], p[2]),
    isf = function(u) stats::qweibull(u, p[1], p[2], lower.tail = FALSE)),
  lindley = gamma_mix(p[1], c(1, 2), c(p[1], 1) / (1 + p[1])),
  burr12 = { k1 <- p[1]; k2 <- p[2]; s <- p[3]; new_law(
    function(x) k1 * k2 / s * (x / s)^(k1 - 1) * (1 + (x / s)^k1)^(-k2 - 1),
    function(x) -expm1(-k2 * log1p((x / s)^k1)), function(x) exp(-k2 * log1p((x / s)^k1)),
    q = function(u) s * expm1(-log1p(-u) / k2)^(1 / k1), isf = function(u) s * expm1(-log(u) / k2)^(1 / k1)) },
  normal = new_law(function(x) stats::dnorm(x, p[1], p[2]), function(x) stats::pnorm(x, p[1], p[2]),
    function(x) stats::pnorm(x, p[1], p[2], lower.tail = FALSE), q = function(u) stats::qnorm(u, p[1], p[2]),
    isf = function(u) stats::qnorm(u, p[1], p[2], lower.tail = FALSE), lo = -Inf),
  lomax = { k <- p[1]; s <- p[2]; new_law(function(x) k / s * (1 + x / s)^(-k - 1),
    function(x) -expm1(-k * log1p(x / s)), function(x) exp(-k * log1p(x / s)),
    q = function(u) s * expm1(-log1p(-u) / k), isf = function(u) s * expm1(-log(u) / k)) },
  frechet = { k <- p[1]; s <- p[2]; new_law(
    function(x) { v <- k / s * (x / s)^(-k - 1) * exp(-(x / s)^-k); v[!is.finite(v)] <- 0; v },
    function(x) exp(-(x / s)^-k), function(x) -expm1(-(x / s)^-k),
    q = function(u) s * (-log(u))^(-1 / k), isf = function(u) s * (-log1p(-u))^(-1 / k)) })

xg_g_law <- function(outer, b) {
  V <- function(x) -log(b$s(x))
  dV <- function(x) b$d(x) / b$s(x)
  Vinv <- function(v) ifelse(v < log(2), b$q(-expm1(-v)), b$isf(exp(-v)))
  through(outer, V, dV, Vinv, b$lo, b$hi)
}

odds_xg_g_law <- function(outer, b) {
  V <- function(x) b$p(x) / b$s(x)
  dV <- function(x) b$d(x) / b$s(x)^2
  Vinv <- function(v) ifelse(v < 1, b$q(v / (1 + v)), b$isf(1 / (1 + v)))
  through(outer, V, dV, Vinv, b$lo, b$hi)
}
