# Issue #33 and the d/p/q/r functions

test_that("pordbeta matches simulation and the point masses", {
  set.seed(42)
  x <- rordbeta(1e5, mu = 0.3, phi = 4, cutpoints = c(-1.5, 1))
  q <- c(0, 0.25, 0.5, 0.9)
  expect_equal(pordbeta(q, 0.3, 4, c(-1.5, 1)), ecdf(x)(q), tolerance = 0.01)
  expect_equal(pordbeta(c(-1, 1, 2), 0.3, 4, c(-1.5, 1)), c(0, 1, 1))
  expect_equal(pordbeta(0, 0.3, 4, c(-1.5, 1)), dordbeta(0, 0.3, 4, c(-1.5, 1)))
  expect_equal(1 - pordbeta(0.9999999, 0.3, 4, c(-1.5, 1)),
               dordbeta(1, 0.3, 4, c(-1.5, 1)), tolerance = 1e-6)
})

test_that("qordbeta inverts pordbeta", {
  q <- c(0.1, 0.5, 0.9)
  expect_equal(qordbeta(pordbeta(q, 0.3, 4, c(-1.5, 1)), 0.3, 4, c(-1.5, 1)), q)
  p0 <- dordbeta(0, 0.3, 4, c(-1.5, 1))
  expect_equal(qordbeta(c(p0 / 2, 0.99999), 0.3, 4, c(-1.5, 1)), c(0, 1))
})

test_that("lower.tail and log.p work", {
  expect_equal(pordbeta(0.3, 0.3, 4, c(-1.5, 1), lower.tail = FALSE),
               1 - pordbeta(0.3, 0.3, 4, c(-1.5, 1)))
  expect_equal(pordbeta(0.3, 0.3, 4, c(-1.5, 1), log.p = TRUE),
               log(pordbeta(0.3, 0.3, 4, c(-1.5, 1))))
  expect_equal(qordbeta(log(0.6), 0.3, 4, c(-1.5, 1), log.p = TRUE),
               qordbeta(0.6, 0.3, 4, c(-1.5, 1)))
})

test_that("arguments are vectorized and validated", {
  expect_length(pordbeta(rep(0.5, 3), mu = c(0.2, 0.5, 0.8), phi = 2), 3)
  expect_length(pordbeta(c(0.2, 0.5), mu = c(0.2, 0.5), phi = 2), 2)
  expect_error(pordbeta(0.5, cutpoints = c(1, -1)), "cutpoints")
  expect_error(dordbeta(0.5, cutpoints = c(1, 1)), "cutpoints")
  expect_error(rordbeta(5, mu = 1.2), "mu")
  expect_error(pordbeta(c(0.1, 0.2, 0.3), mu = c(0.2, 0.5)), "length")
  expect_error(qordbeta(1.5), "between 0 and 1")
})

test_that("the randomized PIT is uniform under the true model", {
  set.seed(7)
  mu <- 0.3; phi <- 4; cp <- c(-1.5, 1)
  y <- rordbeta(4000, mu, phi, cp)
  lower <- ifelse(y == 0, 0, ifelse(y == 1, 1 - dordbeta(1, mu, phi, cp),
                                    pordbeta(y, mu, phi, cp)))
  jump <- ifelse(y == 0, dordbeta(0, mu, phi, cp),
                 ifelse(y == 1, dordbeta(1, mu, phi, cp), 0))
  pit <- lower + runif(length(y)) * jump
  expect_gt(suppressWarnings(ks.test(pit, "punif"))$p.value, 0.01)
})
