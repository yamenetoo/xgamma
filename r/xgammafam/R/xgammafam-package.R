#' xgammafam: the xgamma distribution and its generalisations
#'
#' The package gives density, distribution, quantile, random generation, hazard and survival
#' functions for 59 distributions built on the xgamma law, together with fitting, model
#' comparison and goodness-of-fit tools.
#'
#' \describe{
#'   \item{Distributions}{\code{d<name>}, \code{p<name>}, \code{q<name>}, \code{r<name>},
#'     \code{h<name>} and \code{s<name>}; for example \code{\link{dxgamma}}. All names are
#'     listed by \code{\link{xg_catalogue}}.}
#'   \item{By name}{\code{\link{xg_d}} and friends.}
#'   \item{Own baseline}{\code{\link{xg_g}} and \code{\link{odds_xg_g}}.}
#'   \item{Data analysis}{\code{\link{xg_fit}}, \code{\link{xg_compare}},
#'     \code{\link{xg_gof}}, \code{\link{xg_moments}}.}
#' }
#'
#' Each distribution carries a verification status, shown by \code{\link{xg_catalogue}}
#' and on its help page. The tests of the package check that every distribution is
#' internally consistent; they do not prove that a construction matches the paper that
#' introduced it.
#'
#' @references Sen, S., Maiti, S. S. and Chandra, N. (2016). The xgamma distribution:
#'   statistical properties and application. \emph{Journal of Modern Applied Statistical
#'   Methods}, 15(1), 774-788. \doi{10.22237/jmasm/1462077420}
#' @importFrom stats coef vcov logLik nobs setNames
#' @keywords internal
"_PACKAGE"
