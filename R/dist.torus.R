
#' Distance on the two-dimensional torus
#'
#' Distance between two points on the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#'
#' @param x A vector of two coordinates in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' Coordinates outside [0,1) are reduced modulo 1.
#' @param y A vector of two coordinates in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' Coordinates outside [0,1) are reduced modulo 1.
#'
#' @return The distance on the torus between x and y.
#'
#' @examples
#' set.seed(10)
#' # Uniform distribution on [0,1) x [0,1)
#' x <- stats::runif(2)
#' y <- stats::runif(2)
#' dist.torus(x, y)
#'
#' # Uniform point and a point from a bivariate von Mises distribution
#' if(requireNamespace("BAMBI", quietly = TRUE)){
#'   y <- BAMBI::rvmcos(1, kappa1 = 1, kappa2 = 1, mu1 = 0, mu2 = 0) / (2 * pi)
#'   dist.torus(x, y)
#' }
#'
#' @export

dist.torus <- function(x, y){

  d <- abs(x[1:2] - y[1:2]) %% 1
  d <- pmin(d, 1 - d)
  return(sqrt(sum(d^2)))

}
