# Closed-form reference: arc-length coordinate in [0,1) of the projection of the rows of X
# on the closed geodesic with director vector u (gcd(u) = 1).
ref_projection <- function(u, X){
  ext_gcd <- function(a, b){ if(b == 0) return(c(a, 1, 0)); r <- ext_gcd(b, a %% b); c(r[1], r[3], r[2] - (a %/% b) * r[3]) }
  a <- u[1]; b <- u[2]; r <- ext_gcd(a, -b) # a*q - b*p = g
  q <- r[2] / r[1]; p <- r[3] / r[1]
  k <- round(-b * X[, 1] + a * X[, 2]) # Index of the closest lifted line
  as.numeric(((X %*% u - k * (p * a + q * b)) / sum(u^2)) %% 1)
}

set.seed(1)
X <- matrix(runif(200), ncol = 2)
Y <- matrix(rbeta(200, 2, 3), ncol = 2)

test_that("projected coordinates lie in [0,1) and give the reference statistic", {
  for(u in list(c(1, 1), c(2, 1), c(2, 3), c(3, -2), c(-1, 3), c(5, 2), c(4, -7), c(7, 3))){
    pr <- geodesic.projection(u, X, Y)
    s <- c(pr$circle_one, pr$circle_two)
    expect_true(all(s >= 0 & s < 1 + 1e-12), info = paste(u, collapse = ","))
    r <- ref_projection(u, rbind(X, Y))
    expect_equal(stat.s1(pr$circle_one, pr$circle_two), stat.s1(r[1:100], r[101:200]),
                 tolerance = 1e-8, info = paste(u, collapse = ","))
  }
})

test_that("director vectors are reduced by their gcd", {
  p1 <- geodesic.projection(c(1, 2), X, Y); p2 <- geodesic.projection(c(2, 4), X, Y)
  expect_equal(p1$circle_one, p2$circle_one)
  expect_equal(geodesic.projection(c(0, 3), X, Y)$circle_one, X[, 2])
})

test_that("axis directions return marginals and proj_data", {
  pr <- geodesic.projection(c(1, 0), X, Y)
  expect_equal(pr$circle_two, Y[, 1])
  expect_equal(nrow(pr$proj_data), 200)
})

test_that("inputs outside [0,1) are reduced modulo 1", {
  expect_equal(geodesic.projection(c(2, 3), X + 1, Y - 2)$circle_one, geodesic.projection(c(2, 3), X, Y)$circle_one)
  expect_equal(dist.torus(c(0.1, 0.1), c(1.9, 0.1)), 0.2)
})
