#' Asymptotic two-sample goodness-of-fit on the torus
#'
#' Performs a two-sample goodness-of-fit test for measures supported on the torus, using a p-value upper bound. The
#' test is asymptotically of level alpha, and consistent.
#'
#' @param sample_1 n x 2 matrix containing n observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' @param sample_2 m x 2 matrix containing m observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#'
#' @return The p-value upper bound for the two-sample test on the torus.
#'
#' @examples
#'
#' n <- 2000 # Sample size
#'
#' if(requireNamespace("BAMBI", quietly = TRUE)){
#'   set.seed(10)
#'   # Bivariate von Mises distribution
#'   samp_1 <- BAMBI::rvmcos(n, kappa1 = 1, kappa2 = 1, mu1 = 0, mu2 = 0) / (2 * pi)
#'   samp_2 <- BAMBI::rvmcos(n, kappa1 = 1, kappa2 = 1, mu1 = 0, mu2 = 0) / (2 * pi)
#'   twosample.ubound.torus.test(samp_1, samp_2)
#'
#'   samp_1 <- BAMBI::rvmcos(n, kappa1 = 0, kappa2 = 0, mu1 = 0.5, mu2 = 0.5) / (2 * pi)
#'   samp_2 <- BAMBI::rvmcos(n, kappa1 = 1, kappa2 = 1, mu1 = 0.5, mu2 = 0.5) / (2 * pi)
#'   twosample.ubound.torus.test(samp_1, samp_2)
#' }
#'
#' @export

twosample.ubound.torus.test <- function(sample_1, sample_2){

  sample_1 <- as.matrix(sample_1); sample_2 <- as.matrix(sample_2)
  if(ncol(sample_1) != 2 || ncol(sample_2) != 2){stop('sample_1 and sample_2 must have two columns')}
  n <- nrow(sample_1); m <- nrow(sample_2)

  # Cost matrix: pairwise distances on the torus
  torus_diff <- function(a, b){ d <- abs(outer(a, b, '-')) %% 1; pmin(d, 1 - d) }
  costmatrix <- sqrt(torus_diff(sample_1[, 1], sample_2[, 1])^2 + torus_diff(sample_1[, 2], sample_2[, 2])^2)

  wdis <- transport::wasserstein(a = rep(1/n, n),
                                  b = rep(1/m, m),
                                  costm = costmatrix,
                                  p = 2,
                                  method = 'networkflow') # 2-Wasserstein distance

  u_bound <- function(t, n, m){
    exp(-8 * t^2 * m * n / (n + m))
  }
  return(u_bound(wdis^2, n, m)) # p-value upper bound

}
