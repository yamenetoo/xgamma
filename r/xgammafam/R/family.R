# The family registry. Parameter names match Python except: p -> prob, n -> m.

ext_law <- function(theta, shape, mix) {
  w <- theta / (theta + mix)
  gamma_mix(theta, c(shape, shape + 2), c(w, 1 - w))
}
xg_law <- function(theta) ext_law(theta, 1, 1)
xg2_law <- function(theta, alpha) ext_law(theta, 1, alpha)

equilibrium_law <- function(theta) {
  b <- xg_law(theta)
  k <- c(1, 3); w <- c(theta, 1) / (1 + theta); mu <- sum(w * k) / theta
  cdf <- function(x) {
    partial <- 0
    for (i in 1:2) partial <- partial + w[i] * k[i] / theta * stats::pgamma(theta * x, k[i] + 1)
    (x * b$s(x) + partial) / mu
  }
  sf <- function(x) {
    u <- 0
    for (i in 1:2) u <- u + w[i] * k[i] / theta * stats::pgamma(theta * x, k[i] + 1, lower.tail = FALSE)
    pmax(u - x * b$s(x), 0) / mu
  }
  new_law(function(x) b$s(x) / mu, cdf, sf)
}

double_weighted_law <- function(theta, k) {
  b <- xg_law(theta)
  f <- function(x) x * b$d(x) * b$p(k * x)
  Z <- stats::integrate(f, 0, Inf, rel.tol = 1e-11)$value
  one <- function(x) vapply(x, function(t) stats::integrate(f, 0, t, rel.tol = 1e-11)$value / Z, 0)
  new_law(function(x) f(x) / Z, one)
}

ratio_law <- function(t1, t2) {
  s <- t2 / t1
  grid <- expand.grid(i = 1:2, j = 1:2)
  k <- c(1, 3); w1 <- c(t1, 1) / (1 + t1); w2 <- c(t2, 1) / (1 + t2)
  mix <- function(f) function(z) {
    out <- 0
    for (r in 1:4) { i <- grid$i[r]; j <- grid$j[r]; out <- out + w1[i] * w2[j] * f(z / s, k[i], k[j]) }
    out
  }
  new_law(mix(function(t, a, b) exp((a - 1) * log(t) - (a + b) * log1p(t) - lbeta(a, b)) / s),
          mix(function(t, a, b) stats::pbeta(t / (1 + t), a, b)),
          mix(function(t, a, b) stats::pbeta(1 / (1 + t), b, a)))
}

wrapped_law <- function(theta) {
  tp <- 2 * pi
  r <- exp(-tp * theta)
  s0 <- 1 / (1 - r); s1 <- r / (1 - r)^2; s2 <- r * (1 + r) / (1 - r)^3
  b <- xg_law(theta)
  d <- function(x) {
    quad <- x^2 * s0 + 2 * tp * x * s1 + tp^2 * s2
    theta^2 / (1 + theta) * exp(-theta * x) * (s0 + theta / 2 * quad)
  }
  p <- function(x) {
    total <- 0; k <- 0
    repeat {
      total <- total + b$s(rep(tp * k, length(x))) - b$s(x + tp * k)
      k <- k + 1
      if (b$s(tp * k) < 1e-17 || k > 1e5) break
    }
    total
  }
  new_law(d, p, lo = 0, hi = tp)
}

sum_law <- function(theta, m) {
  m <- round(m); w <- theta / (theta + 1); j <- 0:m
  gamma_mix(theta, m + 2 * j, stats::dbinom(j, m, 1 - w))
}

additive_law <- function(a, b) new_law(
  function(x) a$d(x) * b$s(x) + b$d(x) * a$s(x),
  function(x) a$p(x) + a$s(x) * b$p(x), function(x) a$s(x) * b$s(x))

lq_parts <- function(theta, lam) {
  d <- (lam + theta)^2
  list(k = c(1, 2, 3), w = c(((lam + theta) * lam + theta * (theta - 1)) / d, lam * (theta - 1) / d, 1 / (lam + theta)))
}
lq_law <- function(theta, lam, r = 0) {
  z <- lq_parts(theta, lam); k <- z$k; w <- z$w
  if (r != 0) { w <- w * exp(lgamma(k + r) - lgamma(k)); w <- w / sum(w); k <- k + r }
  gamma_mix(theta, k, w)
}
# where the Lindley-quasi xgamma density is non-negative
lq_valid <- function(theta, lam) {
  A <- (lam + theta) * theta^2 / 2; B <- theta * (theta - 1) * lam
  C <- (lam + theta) * lam + theta * (theta - 1)
  C >= 0 && (B >= 0 || B^2 <= 4 * A * C)
}

FAMILY <- list()
.add <- function(name, pars, build, discrete = FALSE, status = "definition")
  FAMILY[[name]] <<- list(pars = pars, build = build, discrete = discrete, status = status)

.add("xgamma", "theta", function(a) xg_law(a[1]), status = "checked")
.add("xgamma_ext", c("theta", "shape", "mix"), function(a) ext_law(a[1], a[2], a[3]), status = "checked")
.add("xgamma2", c("theta", "alpha"), function(a) xg2_law(a[1], a[2]), status = "checked")
.add("xgamma_weighted", c("theta", "r"), function(a) ext_law(a[1], a[2] + 1, (a[2] + 1) * (a[2] + 2) / 2), status = "checked")
.add("xgamma_lengthbiased", "theta", function(a) ext_law(a[1], 2, 3), status = "checked")
.add("xgamma_areabiased", "theta", function(a) ext_law(a[1], 3, 6), status = "checked")
.add("xgamma_power", c("theta", "power"), function(a) tr_power(xg_law(a[1]), a[2]))
.add("xgamma2_power", c("theta", "alpha", "power"), function(a) tr_power(xg2_law(a[1], a[2]), a[3]))
.add("xgamma_inverse", "theta", function(a) tr_inverse(xg_law(a[1])), status = "checked")
.add("xgamma_geninverse", c("theta", "power"), function(a) tr_inverse(xg_law(a[1]), a[2]))
.add("xgamma_log", "theta", function(a) tr_negexp(xg_law(a[1])), status = "checked")
.add("xgamma2_log", c("theta", "alpha"), function(a) tr_negexp(xg2_law(a[1], a[2])))
.add("xgamma_unit", "theta", function(a) tr_unit(xg_law(a[1])), status = "checked")
.add("xgamma_exponentiated", c("theta", "expo"), function(a) g_expo(xg_law(a[1]), a[2]), status = "checked")
.add("xgamma_expgeneralized", c("theta", "a", "b"), function(a) g_expgen(xg_law(a[1]), a[2], a[3]))
.add("xgamma_mo", c("theta", "tilt"), function(a) g_mo(xg_law(a[1]), a[2]))
.add("xgamma_halflogistic", c("theta", "lam"), function(a) g_halflogistic(xg_law(a[1]), a[2]), status = "assumed")
.add("xgamma_halflogistic_mo", c("theta", "lam", "tilt"),
     function(a) g_halflogistic(g_mo(xg_law(a[1]), a[3]), a[2]), status = "assumed")
.add("xgamma_transmuted", c("theta", "lam"), function(a) g_transmuted(xg_law(a[1]), a[2]))
.add("xgamma_inverse_transmuted", c("theta", "lam"), function(a) g_transmuted(tr_inverse(xg_law(a[1])), a[2]))
.add("xgamma_alphapower", c("theta", "a"), function(a) g_alphapower(xg_law(a[1]), a[2]))
.add("xgamma_oddloglogistic", c("theta", "a"), function(a) g_oll(xg_law(a[1]), a[2]))
.add("xgamma_truncated", c("theta", "lower", "upper"), function(a) g_truncated(xg_law(a[1]), a[2], a[3]))
.add("xgamma_equilibrium", "theta", function(a) equilibrium_law(a[1]))
.add("xgamma_doubleweighted", c("theta", "c"), function(a) double_weighted_law(a[1], a[2]), status = "assumed")
.add("xgamma_sum", c("theta", "m"), function(a) sum_law(a[1], a[2]))
.add("xgamma_ratio", c("theta", "theta2"), function(a) ratio_law(a[1], a[2]))
.add("xgamma_wrapped", "theta", function(a) wrapped_law(a[1]))
for (.kind in c("min", "max")) local({
  kind <- .kind
  .add(paste0("xgamma2_geometric_", kind), c("theta", "alpha", "prob"),
       function(a) g_geometric(xg2_law(a[1], a[2]), a[3], kind), status = "assumed")
  .add(paste0("xgamma2_zpoisson_", kind), c("theta", "alpha", "lam"),
       function(a) g_zpoisson(xg2_law(a[1], a[2]), a[3], kind), status = "assumed")
})
.add("xgamma_additive_burr12", c("theta", "c", "k", "s"),
     function(a) additive_law(xg_law(a[1]), base_law("burr12", a[2:4])))

.members <- list(exponential = "rate", weibull = c("k", "s"), lindley = "lam", burr12 = c("c", "k", "s"),
                 normal = c("mu", "sigma"), lomax = c("k", "s"), frechet = c("k", "s"))
for (.b in names(.members)) local({
  b <- .b
  .add(paste0("xg_", b), c("theta", .members[[b]]), function(a) xg_g_law(xg_law(a[1]), base_law(b, a[-1])))
  .add(paste0("oxg_", b), c("theta", .members[[b]]), function(a) odds_xg_g_law(xg_law(a[1]), base_law(b, a[-1])))
})
.add("xg_weibull_truncated", c("theta", "k", "s", "upper"),
     function(a) g_truncated(xg_g_law(xg_law(a[1]), base_law("weibull", a[2:3])), 0, a[4]))

.add("xgamma_lindleyquasi", c("theta", "lam"), function(a) lq_law(a[1], a[2]), status = "assumed")
.add("xgamma_lindleyquasi_weighted", c("theta", "lam", "r"), function(a) lq_law(a[1], a[2], a[3]), status = "assumed")

# ---- discrete -----------------------------------------------------------------
pmf_law <- function(d, p, s) {
  cnt <- function(x) x >= 0 & abs(x - round(x)) < 1e-9
  dd <- function(x) { out <- numeric(length(x)); m <- cnt(x); if (any(m)) out[m] <- d(round(x[m])); out }
  pp <- function(x) { out <- numeric(length(x)); m <- x >= 0; if (any(m)) out[m] <- p(floor(x[m])); out }
  ss <- function(x) { out <- rep(1, length(x)); m <- x >= 0; if (any(m)) out[m] <- s(floor(x[m])); out }
  q <- function(u) vapply(u, function(v) {
    if (is.na(v) || v < 0 || v > 1) return(NaN)
    if (v >= 1) return(Inf)
    hi <- 1
    while (pp(hi) < v - 1e-12) hi <- hi * 2
    lo <- -1
    while (hi - lo > 1) { mid <- floor((lo + hi) / 2); if (pp(mid) < v - 1e-12) lo <- mid else hi <- mid }
    hi
  }, 0)
  list(d = dd, p = pp, s = ss, q = q, isf = function(u) q(1 - u), lo = 0, hi = Inf)
}

nb_mix <- function(theta, shapes, weights) {
  pr <- theta / (1 + theta)
  mix <- function(f) function(k) {
    out <- 0
    for (i in seq_along(shapes)) out <- out + weights[i] * f(k, shapes[i])
    out
  }
  pmf_law(mix(function(k, s) stats::dnbinom(k, s, pr)), mix(function(k, s) stats::pnbinom(k, s, pr)),
          mix(function(k, s) stats::pnbinom(k, s, pr, lower.tail = FALSE)))
}
discretised <- function(b) pmf_law(function(k) b$s(k) - b$s(k + 1), function(k) 1 - b$s(k + 1),
                                   function(k) b$s(k + 1))
density_discrete <- function(theta) {
  r <- exp(-theta)
  s0 <- 1 / (1 - r); s1 <- r / (1 - r)^2; s2 <- r * (1 + r) / (1 - r)^3
  total <- s0 + theta / 2 * s2
  sf <- function(k) { n <- k + 1; exp(-theta * n) * (s0 + theta / 2 * (n^2 * s0 + 2 * n * s1 + s2)) / total }
  pmf_law(function(k) (1 + theta * k^2 / 2) * exp(-theta * k) / total, function(k) 1 - sf(k), sf)
}
poisson_xg2 <- function(theta, alpha) { w <- theta / (theta + alpha); nb_mix(theta, c(1, 3), c(w, 1 - w)) }

.add("xgamma_poisson", c("theta", "alpha"), function(a) poisson_xg2(a[1], a[2]), TRUE, "checked")
.add("xgamma_poisson_zi", c("theta", "alpha", "pzero"), function(a) {
  b <- poisson_xg2(a[1], a[2]); z <- a[3]
  pmf_law(function(k) (1 - z) * b$d(k) + z * (k == 0), function(k) z + (1 - z) * b$p(k),
          function(k) (1 - z) * b$s(k))
}, TRUE)
.add("xgamma_poisson_twosum", "theta", function(a) {
  w <- a[1] / (a[1] + 1); nb_mix(a[1], c(2, 4, 6), c(w^2, 2 * w * (1 - w), (1 - w)^2))
}, TRUE)
.add("xgamma_discrete1", "theta", function(a) discretised(xg_law(a[1])), TRUE)
.add("xgamma_discrete2", "theta", function(a) density_discrete(a[1]), TRUE)
.add("xgamma2_discrete", c("theta", "alpha"), function(a) discretised(xg2_law(a[1], a[2])), TRUE)
.add("xgamma2_power_discrete", c("theta", "alpha", "power"),
     function(a) discretised(tr_power(xg2_law(a[1], a[2]), a[3])), TRUE)
.add("xgamma_ext_discrete", c("theta", "shape", "mix"),
     function(a) discretised(ext_law(a[1], a[2], a[3])), TRUE, "assumed")
.add("xgamma_poisson_lindleyquasi", c("theta", "lam"), function(a) {
  z <- lq_parts(a[1], a[2]); nb_mix(a[1], z$k, z$w)
}, TRUE, "assumed")
rm(.kind, .b)
