#' Two-sample goodness-of-fit on the circle
#'
#' Performs a two-sample goodness-of-fit test for measures supported on the circle, based on a
#' distribution-free Wasserstein statistic.
#'
#' @param x Numerical vector of a sample in [0,1).
#' @param y Numerical vector of a sample in [0,1).
#' @param sim_null The simulated null distribution of the statistic. If NULL, the distribution is simulated with the given parameters (very time consuming).
#' @param NR The number of replicas if simulation is required.
#' @param NC The number of cores if parallel simulation is required.
#' @param n The sample size of the simulated samples if simulation is required.
#'
#' @return
#' \itemize{
#'   \item stat - The test statistic.
#'   \item pvalue - The Monte Carlo test p-value, \eqn{(1 + \#\{T^* \geq T\})/(N_R + 1)}.
#' }
#'
#' @references [1] Delon, J., Salomon, J., Sobolevskii, A.: Fast transport optimization for Monge costs on the circle. SIAM J. Appl. Math. 70(7), 2239–2258 (2010).
#' [2] Ramdas, A., Garcia, N. and Cuturi, M. (2017). On Wasserstein Two Sample Testing and Related Families of Nonparametric Tests. Entropy 19(2), 47.
#'
#' @examples
#'
#' n <- 50 # Sample size
#'
#' # Simulate the statistic null distribution
#' sim_free_null <- sim.null.stat(500, NC = 2, n = n)
#'
#' x <- runif(n, 0, 1)
#' y <- runif(n, 0, 1)
#' twosample.test.s1(x, y, sim_free_null)
#'
#' if(requireNamespace("circular", quietly = TRUE)){
#'   x <- as.numeric(circular::rvonmises(n, pi, 1) / (2 * pi))
#'   y <- as.numeric(circular::rvonmises(n, pi, 0) / (2 * pi))
#'   twosample.test.s1(x, y, sim_free_null)
#' }
#'
#' @export

twosample.test.s1 <- function(x, y, sim_null = NULL, NR = 500, NC = 1, n = 30){

  if(is.null(sim_null)){

    message('No null distribution given as an argument. Simulating with default parameters...')
    sim_null <- sim.null.stat(NR, NC, n)
    message('Done.')
  }

  statistic <- stat.s1(x, y) # Statistic on [0,1)
  pv <- (1 + sum(sim_null >= statistic)) / (length(sim_null) + 1) # Monte Carlo p-value

  return(list(stat = statistic, pvalue = pv))
}
