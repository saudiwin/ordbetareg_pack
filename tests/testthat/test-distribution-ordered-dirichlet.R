# dorderedDir(), porderedDir(), qorderedDir() and rorderedDir()

mu <- c(0.2, 0.3, 0.5)
cuts <- c(1, 0.5, 2)

test_that("with two categories the distribution is the ordered beta", {
  y <- c(0, 0.3, 0.8, 1)
  p <- c(0.02, 0.3, 0.6, 0.97)
  # one negative threshold, which the ordered beta allows as long as the
  # thresholds add up to more than zero
  for (c2 in c(1, -0.5)) {
    c12 <- c(2, c2)
    ob_cuts <- c(-c12[2], c12[1])
    expect_equal(dorderedDir(cbind(1 - y, y), c(0.6, 0.4), 5, c12),
                 dordbeta(y, 0.4, 5, ob_cuts))
    expect_equal(porderedDir(cbind(1 - y, y), c(0.6, 0.4), 5, c12)[, 2],
                 pordbeta(y, 0.4, 5, ob_cuts))
    expect_equal(qorderedDir(cbind(p, p), c(0.6, 0.4), 5, c12)[, 2],
                 qordbeta(p, 0.4, 5, ob_cuts), tolerance = 1e-8)
  }
})

test_that("dorderedDir is the density that log_lik uses for a fitted model", {
  set.seed(3)
  S <- 5
  y <- rbind(c(0.2, 0.3, 0.5), c(0, 0.4, 0.6), c(0, 0, 1), c(0.7, 0, 0.3))
  cut <- matrix(rnorm(3 * S, 1), S, 3)
  prep <- structure(list(
    ndraws = S, nobs = nrow(y), cats = c("a", "b", "c"), refcat = 1L,
    family = list(name = "ordered_dirichlet"),
    dpars = list(mub = matrix(rnorm(S * nrow(y)), S, nrow(y)),
                 muc = matrix(rnorm(S * nrow(y)), S, nrow(y)),
                 phi = rexp(S, 0.2) + 1,
                 cutA = cut[, 1], cutB = cut[, 2], cutC = cut[, 3]),
    data = list(Y = y)), class = "brmsprep")
  for (i in seq_len(nrow(y))) {
    eta <- cbind(0, prep$dpars$mub[, i], prep$dpars$muc[, i])
    expect_equal(dorderedDir(y[i, ], mu = exp(eta) / rowSums(exp(eta)),
                             phi = prep$dpars$phi, cutpoints = cut, log = TRUE),
                 .comp_log_lik(i, prep))
  }
})

test_that("the density integrates to one", {
  f <- function(y) dorderedDir(y, mu, 10, cuts)
  vertices <- sum(f(diag(3)))
  edge <- function(j, k) {
    integrate(function(t) {
      y <- matrix(0, length(t), 3)
      y[, j] <- t
      y[, k] <- 1 - t
      f(y)
    }, 0, 1)$value
  }
  edges <- edge(1, 2) + edge(1, 3) + edge(2, 3)
  interior <- integrate(function(a) {
    vapply(a, function(ai) {
      integrate(function(b) f(cbind(ai, b, 1 - ai - b)), 0, 1 - ai)$value
    }, numeric(1))
  }, 0, 1)$value
  expect_equal(vertices + edges + interior, 1, tolerance = 1e-5)
  # and the parts agree with the marginal distributions: P(y_3 = 0) is the
  # probability of the patterns without the third category
  expect_equal(porderedDir(c(0, 0, 0), mu, 10, cuts)[1, 3],
               sum(f(diag(3)[1:2, ])) + edge(1, 2), tolerance = 1e-6)
})

test_that("rorderedDir draws compositions with the distribution's zeros and quantiles", {
  set.seed(42)
  y <- rorderedDir(1e5, mu, 10, cuts)
  expect_equal(dim(y), c(1e5, 3))
  expect_equal(rowSums(y), rep(1, 1e5))
  expect_equal(colMeans(y == 0), porderedDir(c(0, 0, 0), mu, 10, cuts)[1, ],
               tolerance = 0.02)
  expect_equal(colMeans(y == 1), dorderedDir(diag(3), mu, 10, cuts),
               tolerance = 0.02)
  q <- c(0.1, 0.3, 0.6)
  expect_equal(vapply(1:3, function(k) mean(y[, k] <= q[k]), numeric(1)),
               porderedDir(q, mu, 10, cuts)[1, ], tolerance = 0.01)
  expect_equal(nrow(rorderedDir(0, mu, 10, cuts)), 0)
})

test_that("qorderedDir inverts porderedDir", {
  q <- rbind(c(0.1, 0.2, 0.5), c(0.4, 0.05, 0.9))
  expect_equal(qorderedDir(porderedDir(q, mu, 10, cuts), mu, 10, cuts), q,
               tolerance = 1e-8)
  p0 <- porderedDir(c(0, 0, 0), mu, 10, cuts)[1, ]
  expect_equal(qorderedDir(p0 / 2, mu, 10, cuts)[1, ], c(0, 0, 0))
  expect_equal(qorderedDir(c(1, 1, 1) - 1e-9, mu, 10, cuts)[1, ], c(1, 1, 1))
})

test_that("lower.tail and log.p work", {
  q <- c(0.1, 0.3, 0.6)
  expect_equal(porderedDir(q, mu, 10, cuts, lower.tail = FALSE),
               1 - porderedDir(q, mu, 10, cuts))
  expect_equal(porderedDir(q, mu, 10, cuts, log.p = TRUE),
               log(porderedDir(q, mu, 10, cuts)))
  expect_equal(qorderedDir(log(c(0.7, 0.7, 0.7)), mu, 10, cuts, log.p = TRUE),
               qorderedDir(c(0.7, 0.7, 0.7), mu, 10, cuts))
  expect_equal(dorderedDir(c(0, 0.4, 0.6), mu, 10, cuts, log = TRUE),
               log(dorderedDir(c(0, 0.4, 0.6), mu, 10, cuts)))
})

test_that("arguments are recycled, named and validated", {
  mus <- rbind(mu, rev(mu))
  y <- c(a = 0.2, b = 0.3, c = 0.5)
  expect_length(dorderedDir(y, mus, c(5, 10), cuts), 2)
  expect_equal(dorderedDir(y, mus, c(5, 10), cuts)[2],
               dorderedDir(y, rev(mu), 10, cuts))
  expect_equal(colnames(porderedDir(y, mu, 10, cuts)), c("a", "b", "c"))
  expect_equal(colnames(rorderedDir(2, c(x = 0.5, z = 0.5), 1, c(1, 1))),
               c("x", "z"))
  expect_true(is.na(dorderedDir(rbind(y, NA), mu, 10, cuts)[2]))
  expect_error(dorderedDir(y, c(0.2, 0.3, 0.6), 10, cuts), "sum to 1")
  expect_error(dorderedDir(y, mu, 10, c(1, 2)), "one threshold per category")
  expect_error(dorderedDir(c(0.2, 0.3, 0.6), mu, 10, cuts), "composition")
  expect_error(dorderedDir(y, mu, 0, cuts), "phi")
  expect_error(dorderedDir(c(0.5, 0.5), mu, 10, cuts), "columns")
  expect_error(dorderedDir(rbind(y, y, y), mus, 10, cuts), "one row per composition")
  expect_error(qorderedDir(c(0.5, 1.5, 0.5), mu, 10, cuts), "between 0 and 1")
  expect_error(rorderedDir(-1, mu, 10, cuts), "`n`")
  expect_error(rorderedDir(1, rep(1 / 27, 27), 10, rep(1, 27)),
               "at most 26 categories")
})
