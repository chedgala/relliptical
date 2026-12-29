#' Sampling Random Numbers from Truncated Multivariate Elliptical Distributions
#'
#' This function generates observations from a truncated multivariate elliptical distribution
#' with location parameter \code{mu}, scale matrix \code{Sigma}, and lower and upper
#' truncation points \code{lower} and \code{upper} via a Slice Sampling algorithm with
#' Gibbs sampler steps.
#'
#' @param n number of observations to generate. Must be an integer >= 1.
#' @param mu numeric vector of length \eqn{p} representing the location parameter.
#' @param Sigma numeric positive definite matrix with dimension \eqn{p}x\eqn{p} representing the
#' scale parameter.
#' @param lower vector of lower truncation points of length \eqn{p}.
#' @param upper vector of upper truncation points of length \eqn{p}.
#' @param dist represents the truncated distribution to be used. The values are \code{'Normal'},
#' \code{'t'}, \code{'Laplace'}, \code{'PE'}, \code{'PVII'}, \code{'Slash'}, and \code{'CN'} for the truncated Normal, Student-t,
#' Laplace, Power Exponential, Pearson VII, Slash, and Contaminated Normal distribution, respectively.
#' @param nu additional parameter or vector of parameters depending on the
#' density generating function. See Details.
#' @param expr a character with the density generating function. See Details.
#' @param gFun an R function with the density generating function. See Details.
#' @param ginvFun an R function with the inverse of the density generating function defined in
#' \code{gFun}. See Details.
#' @param burn.in number of samples to be discarded as a burn-in phase.
#' @param thinning factor for reducing the autocorrelation of random points.
#'
#' @details The \code{dist} argument represents the truncated distribution to be used. The values are
#' \code{'Normal'}, \code{'t'}, \code{'Laplace'}, \code{'PE'}, \code{'PVII'}, \code{'Slash'}, and \code{'CN'}, for the
#' truncated Normal, Student-t, Laplace, Power Exponential, Pearson VII, Slash, and Contaminated Normal distribution,
#' respectively.
#'
#' The argument \code{nu} is a parameter or vector of parameters depending on the density generating
#' function (DGF). For the truncated Student-t, Power Exponential, and Slash distributions, \code{nu} is a
#' positive number. For the truncated Pearson VII, \code{nu} is a vector with the first element greater than
#' \eqn{p/2} and the second element a positive number. For the truncated Contaminated Normal distribution,
#' \code{nu} is a vector of length 2 assuming values between 0 and 1.
#'
#' This function also allows generating random numbers from other truncated elliptical distributions not specified
#' in the \code{dist} argument by supplying the density generating function (DGF) through either
#' \code{expr} or \code{gFun}. The DGF must be a non-negative and strictly decreasing function on \eqn{(0, \infty)}.
#'
#' When a character expression is supplied via \code{expr}, the function must depend only on variable \eqn{t}
#' (single-letter \code{x}, \code{y}, \code{w}, and \code{z} are mapped to \code{t}), and any additional parameters
#' must be passed as fixed values. For example, \code{expr = "exp(-t)"}. If the optional \pkg{Ryacas} package is
#' installed, the algorithm first attempts to obtain a closed-form symbolic inverse; if \pkg{Ryacas} is not
#' installed or symbolic inversion fails, it automatically falls back to a fast bracketed Brent root-finder in C++.
#'
#' Alternatively, the user may supply a custom \pkg{R} function to \code{gFun}. By default, its inverse is computed
#' numerically in C++ via bracketed Brent root-finding; supplying \code{ginvFun} avoids numerical root-finding for
#' faster sampling. When \code{gFun} is provided, arguments \code{dist} and \code{expr} are ignored.
#'
#' @note The Normal distribution is a particular case of the Power Exponential distribution when \code{nu = 1}.
#' The Laplace distribution is a particular case of the Power Exponential distribution when \code{nu = 0.5}.
#' The Student-t distribution with \eqn{\nu} degrees of freedom results from the Pearson VII
#' distribution when \code{nu = } ((\eqn{\nu}+p)/2, \eqn{\nu}).
#'
#' @return It returns a matrix of dimensions \eqn{n}x\eqn{p} with the random points sampled.
#'
#' @author Katherine L. Valeriano, Christian E. Galarza and Larissa A. Matos
#'
#' @seealso \code{\link{mvtelliptical}}
#'
#' @examples
#' # Example 1: Sampling from the Truncated Normal distribution
#' set.seed(1234)
#' mu  = c(0, 1)
#' Sigma = matrix(c(1, 0.70, 0.70, 3), 2, 2)
#' lower = c(-2, -3)
#' upper = c(3, 3)
#' sample1 = rtelliptical(5000, mu, Sigma, lower, upper, dist = "Normal")
#' colMeans(sample1)
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   ggplot(data.frame(sample1), aes(x = X1)) +
#'     geom_histogram(aes(y = after_stat(density)), colour = "black", fill = "grey", bins = 15) +
#'     geom_density(color = "red") + labs(x = bquote(X[1]), y = "Density") + theme_bw()
#' }
#'
#' \donttest{
#' # Example 2: Sampling from the Truncated Logistic distribution
#' set.seed(5678)
#' mu  = c(0, 0)
#' Sigma = matrix(c(1, 0.70, 0.70, 1), 2, 2)
#' lower = c(-2, -2)
#' upper = c(3, 2)
#' sample2 = rtelliptical(2000, mu, Sigma, lower, upper, expr = "exp(-t)/(1+exp(-t))^2")
#' sample3 = rtelliptical(2000, mu, Sigma, lower, upper, expr = "exp(-t)/(1+exp(-t))^2",
#'                        thinning = 3)
#' colMeans(sample3)
#'
#' # Example 3: Sampling from the Truncated Kotz-type distribution
#' set.seed(5678)
#' mu  = c(0, 0)
#' Sigma = matrix(c(1, -0.5, -0.5, 1), 2, 2)
#' lower = c(-2, -2)
#' upper = c(3, 2)
#' sample4 = rtelliptical(2000, mu, Sigma, lower, upper,
#'                        gFun = function(t) { t^(-1/2) * exp(-2 * t^(1/4)) })
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("ggExtra", quietly = TRUE)) {
#'   f1 = ggplot2::ggplot(data.frame(sample4), ggplot2::aes(x = X1, y = X2)) +
#'        ggplot2::geom_point(size = 0.50) +
#'        ggplot2::labs(x = expression(X[1]), y = expression(X[2]), subtitle = "Kotz(2,1/4,1/2)") +
#'        ggplot2::theme_bw()
#'   ggExtra::ggMarginal(f1, type = "histogram", fill = "grey")
#' }
#' }
#'
#' @references{
#'   \insertRef{fang2018symmetric}{relliptical}
#'
#'   \insertRef{ho2012some}{relliptical}
#'
#'   \insertRef{neal2003slice}{relliptical}
#'
#'   \insertRef{robert2010introducing}{relliptical}
#'
#'   \insertRef{valeriano2023moments}{relliptical}
#' }
#'
#' @export
rtelliptical <- function(n = 1e4, mu = rep(0, length(lower)), Sigma = diag(length(lower)),
                         lower, upper = rep(Inf, length(lower)), dist = "Normal",
                         nu = NULL, expr = NULL, gFun = NULL, ginvFun = NULL,
                         burn.in = 0, thinning = 1) {

  mc <- .validate_mcmc(n, burn.in, thinning, min_n = 1L)
  args <- .validate_ellip_args(mu, Sigma, lower, upper)

  if (is.function(gFun)) {
    gf <- .validate_gfun(gFun, ginvFun, args$p)
    if (is.null(gf$ginvFun)) {
      return(randomG_numeric(mc$n, args$mu, args$Sigma, args$lower, args$upper,
                             gf$gFun, mc$burn.in, mc$thinning))
    }
    return(randomG(mc$n, args$mu, args$Sigma, args$lower, args$upper,
                   gf$gFun, gf$ginvFun, mc$burn.in, mc$thinning))
  }

  if (!is.null(expr)) {
    gf <- .resolve_expr_dgf(expr, args$p)
    if (is.null(gf$ginvFun)) {
      return(randomG_numeric(mc$n, args$mu, args$Sigma, args$lower, args$upper,
                             gf$gFun, mc$burn.in, mc$thinning))
    }
    return(randomG(mc$n, args$mu, args$Sigma, args$lower, args$upper,
                   gf$gFun, gf$ginvFun, mc$burn.in, mc$thinning))
  }

  .validate_dist_nu(dist, nu, args$p)

  switch(dist,
    Normal  = rtnormal(mc$n, args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    t       = rttrunc(mc$n, nu, args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    Laplace = rtPE(mc$n, 0.5, args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    PE      = rtPE(mc$n, nu, args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    PVII    = rtPVII(mc$n, nu[1L], nu[2L], args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    Slash   = rtslash(mc$n, nu, args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning),
    CN      = rtCN(mc$n, nu[1L], nu[2L], args$mu, args$Sigma, args$lower, args$upper, mc$burn.in, mc$thinning)
  )
}
