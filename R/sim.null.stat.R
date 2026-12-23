#' Wasserstein statistic null distribution
#'
#' Simulates the null distribution of the statistic computed by \code{\link{stat.s1}}.
#'
#' @param NR Number of replicas to simulate.
#' @param NC Number of cores for parallel computation.
#' @param n Sample size of each of the two simulated samples.
#'
#' @return A sample of size NR simulating the null distribution of the statistic.
#'
#' @details The statistic is distribution-free, so both samples are simulated from the uniform
#' distribution on [0,1). Random numbers are reproducible with \code{set.seed()}, also when NC > 1.
#'
#' @references [1] Delon, J., Salomon, J., Sobolevskii, A.: Fast transport optimization for Monge costs on the circle. SIAM J. Appl. Math. 70(7), 2239–2258 (2010).
#' [2] Ramdas, A., Garcia, N. and Cuturi, M. (2017). On Wasserstein Two Sample Testing and Related Families of Nonparametric Tests. Entropy 19(2), 47.
#'
#' @examples
#' sim.null.stat(100)
#'
#' @export

sim.null.stat <- function(NR, NC = 1, n = 30){

  stat_rep <- function(i, n){
    stat.s1(x = stats::runif(n, 0, 1),
            y = stats::runif(n, 0, 1))
  }

  sim <- .parallel_lapply(X = seq_len(NR),
                          FUN = stat_rep,
                          NC = NC,
                          export = 'stat.s1',
                          n = n)

  return(unlist(sim))
}
