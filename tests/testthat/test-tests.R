test_that("stat.s1 is rank-based and rotation invariant", {
  set.seed(2)
  x <- runif(40); y <- runif(60)
  expect_equal(stat.s1(x, y), stat.s1(x^3, y^3))         # Monotone transform
  expect_equal(stat.s1(x, y), stat.s1(x + 0.3, y + 0.3)) # Rotation of the circle
})

test_that("stat.s1 matches numerical integration of the type-1 quantile formula", {
  set.seed(3)
  x <- runif(25); y <- runif(35)
  fy <- stats::ecdf(y)
  h <- function(t) fy(stats::quantile(x, t, type = 1)) - t
  alpha <- stats::integrate(h, 0, 1, subdivisions = 1e4)$value
  num <- stats::integrate(function(t) (h(t) - alpha)^2, 0, 1, subdivisions = 1e4)$value
  expect_equal(stat.s1(x, y), 25 * 35 / 60 * num, tolerance = 1e-3)
})

test_that("Monte Carlo p-value is never zero", {
  expect_equal(twosample.test.s1(rep(0.1, 20) + (1:20) / 1000, runif(20), sim_null = c(0.1, 0.2))$pvalue, 1 / 3)
})

test_that("sim.null.stat is reproducible, also in parallel", {
  set.seed(4); a <- sim.null.stat(20)
  set.seed(4); b <- sim.null.stat(20)
  expect_identical(a, b)
  skip_on_cran()
  set.seed(5); c1 <- sim.null.stat(20, NC = 2)
  set.seed(5); c2 <- sim.null.stat(20, NC = 2)
  expect_identical(c1, c2)
})

test_that("rgeodesic returns different geodesics, u and -u counted once", {
  set.seed(6)
  g <- rgeodesic(30, p = 0.2)
  canon <- t(apply(g, 1, function(u) if(u[2] < 0 || (u[2] == 0 && u[1] < 0)) -u else u))
  expect_false(any(duplicated(canon)))
  expect_true(all(apply(abs(g), 1, function(u) torustest:::.gcd(u[1], u[2])) == 1))
  expect_error(rgeodesic(500, p = 1, max_draws = 1000), "Reduce p")
})

test_that("upper-bound test returns a value in (0,1]", {
  set.seed(7)
  pv <- twosample.ubound.torus.test(matrix(runif(60), ncol = 2), matrix(runif(60), ncol = 2))
  expect_true(pv > 0 && pv <= 1)
})

test_that("geodesic test runs sequentially and in parallel", {
  set.seed(8)
  X <- matrix(runif(100), ncol = 2); Y <- matrix(runif(100), ncol = 2)
  sn <- sim.null.stat(100, n = 50)
  p1 <- twosample.geodesic.torus.test(X, Y, geodesic_list = list(c(1, 0), c(1, 1), c(2, 3)), sim_null = sn)
  expect_true(p1 > 0 && p1 <= 1)
  skip_on_cran()
  p2 <- twosample.geodesic.torus.test(X, Y, geodesic_list = list(c(1, 0), c(1, 1), c(2, 3)), sim_null = sn, NC_geodesic = 2)
  expect_equal(p1, p2)
})

test_that("parallel geodesic test works on objects defined in the global environment", {
  skip_on_cran()
  assign(".tt_X", matrix(runif(100), ncol = 2), envir = globalenv())
  assign(".tt_sn", sim.null.stat(50, n = 50), envir = globalenv())
  on.exit(rm(".tt_X", ".tt_sn", envir = globalenv()))
  pv <- eval(quote(twosample.geodesic.torus.test(.tt_X, .tt_X, geodesic_list = list(c(1, 1), c(2, 3)),
                                                   sim_null = .tt_sn, NC_geodesic = 2)), envir = globalenv())
  expect_true(pv > 0 && pv <= 1)
})
