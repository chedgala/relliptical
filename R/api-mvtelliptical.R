#' Mean and Variance for Truncated Multivariate Elliptical Distributions
#'
#' This function approximates the mean vector and variance-covariance matrix for some specific truncated elliptical distributions.
#' The argument \code{dist} sets the distribution to be used and accepts the values \code{'Normal'},
#' \code{'t'}, \code{'Laplace'}, \code{'PE'}, \code{'PVII'}, \code{'Slash'}, and \code{'CN'}, for the truncated Normal, Student-t,
#' Laplace, Power Exponential, Pearson VII, Slash, and Contaminated Normal distributions, respectively. Moments are computed
#' through Monte Carlo simulation for the truncated variables and using properties of the conditional expectation for the
#' non-truncated variables.
#'
#' @param lower vector of lower truncation points of length \eqn{p}.
#' @param upper vector of upper truncation points of length \eqn{p}.
#' @param mu numeric vector of length \eqn{p} representing the location parameter.
#' @param Sigma numeric positive definite matrix with dimension \eqn{p}x\eqn{p} representing the
#' scale parameter.
#' @param dist represents the truncated distribution to be used. The values are \code{'Normal'},
#' \code{'t'}, \code{'Laplace'}, \code{'PE'}, \code{'PVII'}, \code{'Slash'}, and \code{'CN'} for the truncated Normal, Student-t,
#' Laplace, Power Exponential, Pearson VII, Slash, and Contaminated Normal distributions, respectively.
#' @param nu additional parameter or vector of parameters depending on the
#' density generating function. See Details.
#' @param n number of Monte Carlo samples to be generated.
#' @param burn.in number of samples to be discarded as a burn-in phase.
#' @param thinning factor for reducing the autocorrelation of random points.
#'
#' @details This function also considers the univariate case. The argument \code{nu} is a parameter
#' or vector of parameters depending on the density generating function (DGF). For the truncated
#' Student-t, Power Exponential, and Slash distributions, \code{nu} is a positive number.
#' For the truncated Pearson VII, \code{nu} is a vector with the first element greater than \eqn{p/2}
#' and the second element a positive number. For the truncated Contaminated Normal distribution, \code{nu}
#' is a vector of length 2 assuming values between 0 and 1.
#'
#' @note The Normal distribution is a particular case of the Power Exponential distribution when \code{nu = 1}.
#' The Laplace distribution is a particular case of the Power Exponential distribution when \code{nu = 0.5}.
#' The Student-t distribution with \eqn{\nu} degrees of freedom results from the Pearson VII
#' distribution when \code{nu = } ((\eqn{\nu}+p)/2, \eqn{\nu}).
#'
#' In the Student-t distribution, if \code{nu >= 300}, the Normal case is considered.
#' For Student-t distribution, the algorithm also supports degrees of freedom \code{nu <= 2}.
#' For Pearson VII distribution, the algorithm supports values of \code{m <= (p+2)/2} (first element of \code{nu}).
#'
#' @return It returns a list with three elements:
#' \item{EY}{the mean vector of length \eqn{p}.}
#' \item{EYY}{the second moment matrix of dimensions \eqn{p}x\eqn{p}.}
#' \item{VarY}{the variance-covariance matrix of dimensions \eqn{p}x\eqn{p}.}
#'
#' @author Katherine L. Valeriano, Christian E. Galarza and Larissa A. Matos
#'
#' @seealso \code{\link{rtelliptical}}
#'
#' @examples
#' # Truncated Student-t distribution
#' set.seed(5678)
#' mu = c(0.1, 0.2, 0.3)
#' Sigma = matrix(data = c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1),
#'                nrow = length(mu), ncol = length(mu), byrow = TRUE)
#'
#' # Example 1: one doubly truncated Student-t (nu = 0.80) and Laplace
#' a = c(-0.8, -Inf, -Inf)
#' b = c(0.5, 0.6, Inf)
#' MC11 = mvtelliptical(a, b, mu, Sigma, "t", 0.80)
#' MC12 = mvtelliptical(a, b, mu, Sigma, "Laplace")
#'
#' # Example 2: two doubly truncated Student-t (nu = 0.80)
#' a2 = c(-0.8, -0.7, -Inf)
#' b2 = c(0.5, 0.6, Inf)
#' MC21 = mvtelliptical(a2, b2, mu, Sigma, "t", 0.80)
#'
#' # Truncated Pearson VII distribution
#' set.seed(9876)
#' MC22 = mvtelliptical(a2, b2, mu, Sigma, "PVII", c(1.90, 0.80), n = 1e4)
#' c(MC21$EY); c(MC22$EY)
#' MC21$VarY;  MC22$VarY
#'
#' # Truncated Normal distribution
#' set.seed(1234)
#' MC31 = mvtelliptical(a2, b2, mu, Sigma, "Normal", n = 1e4)
#'
#' @references{
#'   \insertRef{fang2018symmetric}{relliptical}
#'
#'   \insertRef{galarza2020moments}{relliptical}
#'
#'   \insertRef{valeriano2023moments}{relliptical}
#' }
#'
#' @export
mvtelliptical <- function(lower, upper = rep(Inf, length(lower)), mu = rep(0, length(lower)),
                          Sigma = diag(length(lower)), dist = "Normal", nu = NULL,
                          n = 1e4, burn.in = 0, thinning = 3) {

  args <- .validate_ellip_args(mu, Sigma, lower, upper)
  mc <- .validate_mcmc(n, burn.in, thinning, min_n = 2L)
  .validate_dist_nu(dist, nu, args$p)

  switch(dist,
    Normal  = Nmoment(args$mu, args$Sigma, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning),
    t       = if (nu < 300) {
                Tmoment(args$mu, args$Sigma, nu, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning)
              } else {
                Nmoment(args$mu, args$Sigma, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning)
              },
    Laplace = PEmoment(args$mu, args$Sigma, 0.5, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning),
    PE      = if (nu != 1) {
                PEmoment(args$mu, args$Sigma, nu, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning)
              } else {
                Nmoment(args$mu, args$Sigma, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning)
              },
    PVII    = PVIImoment(args$mu, args$Sigma, nu[1L], nu[2L], args$lower, args$upper, mc$n, mc$burn.in, mc$thinning),
    Slash   = Slashmoment(args$mu, args$Sigma, nu, args$lower, args$upper, mc$n, mc$burn.in, mc$thinning),
    CN      = CNmoment(args$mu, args$Sigma, nu[1L], nu[2L], args$lower, args$upper, mc$n, mc$burn.in, mc$thinning)
  )
}
