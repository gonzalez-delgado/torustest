#' Closed geodesics sampling
#'
#' Samples a number of different closed geodesics on the torus. Each geodesic is represented by a vector of integers (B, A),
#' where B - 1 follows a geometric distribution of parameter p and, for a given B=b, A is uniform in (0,1,...,b).
#' The vector is then reduced by gcd(A, B) and mapped to one of four octants chosen uniformly at random.
#'
#' @param ng The size of the geodesics sample.
#' @param p The parameter p of the geometric distribution of B.
#' @param max_draws The maximum number of draws allowed to find ng different geodesics.
#'
#' @return An ng x 2 matrix containing the director vectors of the sampled closed geodesics.
#'
#' @details Vectors u and -u define the same geodesic, and are treated as duplicates. Duplicated
#' geodesics are discarded one at a time until ng different geodesics are found. For big sample sizes,
#' the value of p must be reduced in order to get a sample of different geodesics in a reasonable time.
#' This yields less simple geodesics, with more revolutions over the torus.
#'
#' @references [1] Petroni, N. C. (2019). Taking rational numbers at random. arXiv:1908.06944v1.
#'
#' @examples
#'
#' rgeodesic(5, p = 0.1)
#'
#' # For bigger sample sizes, p must be reduced.
#' rgeodesic(100, p = 0.01)
#'
#' @export

rgeodesic <- function(ng, p = 0.1, max_draws = 1000 * ng){

  if(length(ng) != 1 || ng < 1 || ng != round(ng)){stop('ng must be a positive integer')}
  if(length(p) != 1 || p <= 0 || p > 1){stop('p must be in (0,1]')}

  rgeodesic_one <- function(p){

    m <- 1 + stats::rgeom(1, p)
    n <- sample(0:m, size = 1)
    u <- c(n, m) / .gcd(n, m)

    oct <- sample(1:4, size = 1)
    if(oct == 1){u <- c(-u[2], u[1])}
    if(oct == 2){u[1] <- -u[1]}
    if(oct == 4){u <- c(u[2], u[1])}

    return(u)

  }

  canonical <- function(u){ # u and -u define the same geodesic
    if(u[2] < 0 || (u[2] == 0 && u[1] < 0)){u <- -u}
    paste(u, collapse = ',')
  }

  gsamp <- matrix(NA_real_, nrow = ng, ncol = 2)
  keys <- character(0)
  k <- 0; draws <- 0
  
  while(k < ng){ # Keep only different geodesics
    if(draws >= max_draws){stop('Could not find ', ng, ' different geodesics in ', max_draws, ' draws. Reduce p.')}
    u <- rgeodesic_one(p); draws <- draws + 1
    key <- canonical(u)
    if(!(key %in% keys)){
      k <- k + 1
      gsamp[k, ] <- u
      keys <- c(keys, key)
    }
  }

  return(gsamp)

}
