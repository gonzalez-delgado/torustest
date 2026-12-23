#' Geodesic two-sample goodness-of-fit on the torus
#'
#' Performs a two-sample goodness-of-fit test for measures supported on the torus, by testing
#' the equality of their projected distributions on ng closed geodesics and combining the results into a global p-value.
#'
#' @param sample_1 n x 2 matrix containing n observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' @param sample_2 m x 2 matrix containing m observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' @param n_geodesics The number of closed geodesics where samples must be projected.
#' @param NC_geodesic The number of cores for computing the circular tests in parallel.
#' @param geodesic_list If NULL, geodesics are chosen randomly with the function \code{\link{rgeodesic}}.
#' Else, a list of vectors (or a matrix with two columns) containing the director vectors of the chosen geodesics.
#' @param sim_null The simulated null distribution of the circle test statistic. If NULL, the null distribution is simulated once with the given parameters (very time consuming).
#' @param NR The number of replicas if simulation is required.
#' @param NC The number of cores if parallel simulation for sim_null is required.
#' @param n The sample size of the simulated samples if simulation is required.
#' @param p_geodesic The parameter p passed to \code{\link{rgeodesic}} when geodesics are chosen randomly.
#'
#' @return The p-value for the two-sample test on the torus.
#'
#' @details The p-values of the circle tests on each geodesic are combined with the Bonferroni
#' correction, \eqn{\min(1, N_g \min_i p_i)}, which is valid but conservative.
#'
#' @examples
#'
#' n <- 100 # Sample size
#'
#' # Simulate the null distribution of the circle test statistic
#' sim_free_null <- sim.null.stat(500, NC = 2, n = n)
#'
#' if(requireNamespace("BAMBI", quietly = TRUE)){
#'   # Bivariate von Mises distributions
#'   samp_1 <- BAMBI::rvmcos(n) / (2 * pi)
#'   samp_2 <- BAMBI::rvmcos(n) / (2 * pi)
#'
#'   # 4 geodesics are chosen randomly
#'   twosample.geodesic.torus.test(samp_1, samp_2, n_geodesics = 4,
#'   NC_geodesic = 2, sim_null = sim_free_null)
#'
#'   # 4 geodesics are chosen a priori
#'   glist <- list(c(1, 0), c(0, 1), c(1, 1), c(2, 3))
#'   twosample.geodesic.torus.test(samp_1, samp_2, geodesic_list = glist,
#'   NC_geodesic = 2, sim_null = sim_free_null)
#' }
#'
#' @export

twosample.geodesic.torus.test <- function(sample_1, sample_2, n_geodesics = 1, NC_geodesic = 1, geodesic_list = NULL,
                                          sim_null = NULL, NR = 500, NC = 1, n = 30, p_geodesic = 0.1){

  # Evaluate the arguments now: one_geodesic_test is sent to the workers with this environment
  sample_1 <- as.matrix(sample_1); sample_2 <- as.matrix(sample_2)
  force(sim_null)

  if(is.null(sim_null)){ # Simulate the null distribution once, for all geodesics
    message('No null distribution given as an argument. Simulating with default parameters...')
    sim_null <- sim.null.stat(NR, NC, n)
    message('Done.')
  }

  if(is.null(geodesic_list)){

    samp <- rgeodesic(ng = n_geodesics,
                      p = p_geodesic)}else{

      samp <- if(is.matrix(geodesic_list)) geodesic_list else matrix(unlist(geodesic_list), ncol = 2, byrow = TRUE)}

  one_geodesic_test <- function(i){

    p <- geodesic.projection(u = samp[i, ],
                            data_1 = sample_1,
                            data_2 = sample_2,
                            do_plots = FALSE)

    twosample.test.s1(x = p$circle_one,
                      y = p$circle_two,
                      sim_null = sim_null)$pvalue
  }

  pvalues <- unlist(.parallel_lapply(X = seq_len(nrow(samp)),
                                    FUN = one_geodesic_test,
                                    NC = NC_geodesic,
                                    export = c('geodesic.projection', 'twosample.test.s1', 'stat.s1', '.gcd', '.vec_all_equal', '.d_point_line', '.dot_u')))

  return(min(1, nrow(samp) * min(pvalues))) # Bonferroni combination

}
