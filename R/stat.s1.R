#' Wasserstein distribution-free statistic on S^1
#'
#' Computes the Wasserstein statistic between two samples on S^1, parameterized as the periodic [0,1).
#'
#' @param x Numerical vector of a sample in [0,1). Values outside [0,1) are reduced modulo 1.
#' @param y Numerical vector of a sample in [0,1). Values outside [0,1) are reduced modulo 1.
#'
#' @return The statistic realization of samples x, y.
#'
#' @details The statistic is
#' \deqn{\frac{nm}{n+m}\int_0^1 \left(F_m(G_n^{-1}(t)) - t - \alpha\right)^2 dt,}
#' where \eqn{G_n^{-1}} is the empirical quantile function of x (generalized inverse of its empirical
#' distribution function), \eqn{F_m} the empirical distribution function of y and
#' \eqn{\alpha = \int_0^1 (F_m(G_n^{-1}(t)) - t) dt}. The integrand is piecewise polynomial, so the
#' integral is computed exactly. The statistic only depends on the ranks of the pooled sample, which
#' makes it distribution-free under the null hypothesis for continuous distributions.
#'
#' @references [1] Delon, J., Salomon, J., Sobolevskii, A.: Fast transport optimization for Monge costs on the circle. SIAM J. Appl. Math. 70(7), 2239–2258 (2010).
#' [2] Ramdas, A., Garcia, N. and Cuturi, M. (2017). On Wasserstein Two Sample Testing and Related Families of Nonparametric Tests. Entropy 19(2), 47.
#'
#' @examples
#' set.seed(10)
#' stat.s1(runif(50), runif(50))
#' if(requireNamespace("circular", quietly = TRUE)){
#'   stat.s1(runif(50), as.numeric(circular::rvonmises(50, pi, 1) / (2 * pi)))
#' }
#'
#' @export

stat.s1 <- function(x, y){

  x <- as.numeric(x) %% 1; y <- as.numeric(y) %% 1
  if(anyNA(x) || anyNA(y)){stop('x and y must not contain missing values')}
  n <- length(x); m <- length(y)
  if(n == 0 || m == 0){stop('x and y must be non-empty')}

  # F_m(G_n^{-1}(t)) is constant, equal to c_i, on ((i-1)/n, i/n]
  c_i <- findInterval(sort(x), sort(y)) / m
  alpha <- mean(c_i) - 1/2 # Optimal shift (integral of F_m(G_n^{-1}(t)) - t)

  # On ((i-1)/n, i/n] the integrand is (z_i - t)^2, with z_i = c_i - alpha. An antiderivative
  # in t is -(z_i - t)^3 / 3, so the integral over that interval is
  # [(z_i - (i-1)/n)^3 - (z_i - i/n)^3] / 3. Summing over i = 1, ..., n gives the integral over [0,1].
  z <- c_i - alpha
  lo <- (0:(n - 1)) / n; hi <- (1:n) / n
  integral <- sum((z - lo)^3 - (z - hi)^3) / 3

  return(n * m / (n + m) * integral)

}
