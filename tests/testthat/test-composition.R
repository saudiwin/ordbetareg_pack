# The composition families: family = "ordered_dirichlet" and "zadr"

set.seed(2)
comp <- local({
  n <- 120
  x1 <- rnorm(n)
  Y <- t(vapply(seq_len(n), function(i) {
    active <- runif(3) < c(0.8, 0.5, 0.6)
    if (!any(active)) active[sample(3, 1)] <- TRUE
    y <- numeric(3)
    g <- rgamma(sum(active), 2)
    y[active] <- g / sum(g)
    y
  }, numeric(3)))
  data.frame(a = Y[, 1], b = Y[, 2], c = Y[, 3], x1 = x1,
             g = rep(letters[1:6], length.out = n))
})

comp_code <- function(...) {
  suppressMessages(ordbetareg(data = comp, return_stancode = TRUE, ...))
}

# the arguments brms passes to the likelihood, in order
lpdf_args <- function(sc, name) {
  line <- grep(paste0("target \\+= ", name, "_lpdf\\(Y"), strsplit(sc, "\n")[[1]],
               value = TRUE)
  args <- sub(".*\\| (.*)\\);$", "\\1", line)
  gsub("\\[n\\]", "", strsplit(args, ", ")[[1]])
}

test_that("brms passes the parameters in the order the Stan wrapper expects", {
  sc <- comp_code(formula = bf(cbind(a, b, c) ~ x1, phi ~ x1),
                  family = "ordered_dirichlet")
  expect_equal(lpdf_args(sc, "ordered_dirichlet"),
               .composition_arg_order("ordered_dirichlet", c("a", "b", "c")))
  sc <- comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr")
  expect_equal(lpdf_args(sc, "zadr"),
               .composition_arg_order("zadr", c("a", "b", "c")))
})

test_that("the first category is the reference in the ordered Dirichlet", {
  sc <- comp_code(formula = cbind(a, b, c) ~ x1 + (1 | g),
                  family = "ordered_dirichlet")
  expect_false(grepl("mua", sc, fixed = TRUE))
  expect_match(sc, "real Intercept_mub;", fixed = TRUE)
  expect_match(sc, "real Intercept_muc;", fixed = TRUE)
  expect_match(sc, "vector[Kc_muc] b_muc;", fixed = TRUE)
  expect_match(sc, "r_[0-9]+_muc_1")
  # every category, the reference included, has a threshold
  for (cut in c("cutA", "cutB", "cutC")) {
    expect_match(sc, sprintf("normal_lpdf(%s | 0, 3)", cut), fixed = TRUE)
  }
  # intercept-only models still build
  sc <- comp_code(formula = cbind(a, b, c) ~ 1, family = "ordered_dirichlet")
  expect_match(sc, "real Intercept_muc;", fixed = TRUE)
  # category names ending in a digit, which brms would misread in a
  # parameter name built from them
  d <- stats::setNames(comp, c("y1", "y2", "y3", "x1", "g"))
  sc <- suppressMessages(ordbetareg(cbind(y1, y2, y3) ~ x1, data = d,
                                    family = "ordered_dirichlet",
                                    return_stancode = TRUE))
  expect_match(sc, "ordered_dirichlet_lpdf(Y[n] | muy2[n], muy3[n], phi, cutA, cutB, cutC)",
               fixed = TRUE)
  expect_warning(.check_composition(diag(11), "ordered_dirichlet"), "10 categories")
})

test_that("categories are named by letter, up to 26 of them", {
  expect_equal(.od_cut_names(26)[c(1, 26)], c("cutA", "cutZ"))
  expect_false(anyDuplicated(.od_cut_names(26)) > 0)
  expect_false(anyDuplicated(.zadr_weight_names(10)) > 0)
  # past Z the names would repeat, so both families stop there
  for (fam in .composition_families) {
    expect_error(.check_composition(diag(27), fam), "at most 26 categories")
  }
  expect_error(.od_cut_names(27), "at most 26 categories")
  expect_error(.zadr_weight_names(27), "at most 26 categories")
})

test_that("ZADR pattern weights get the Dirichlet prior", {
  sc <- comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr")
  for (w in .zadr_weight_names(3)) {
    expect_match(sc, sprintf("gamma_lpdf(%s | 1, 1)", w), fixed = TRUE)
  }
  sc <- comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr",
                  dirichlet_prior = 0.5)
  expect_match(sc, "gamma_lpdf(patABC | 0.5, 1)", fixed = TRUE)
  expect_error(comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr",
                         dirichlet_prior = c(1, 2)), "pattern probabilities")
})

test_that("the ZADR warns about the default pattern prior with more than 3 categories", {
  comp4 <- transform(comp, c = c / 2, d = c / 2)
  code4 <- function(...) {
    suppressMessages(ordbetareg(cbind(a, b, c, d) ~ x1, data = comp4,
                                return_stancode = TRUE, ...))
  }
  expect_warning(code4(family = "zadr"), "15 patterns of zeros")
  expect_no_warning(code4(family = "zadr", dirichlet_prior = 1))
  expect_no_warning(code4(family = "ordered_dirichlet"))
  expect_no_warning(comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr"))
})

test_that("the package's coefficient and intercept priors reach every category", {
  sc <- comp_code(formula = cbind(a, b, c) ~ x1, family = "zadr",
                  coef_prior_SD = 2, intercept_prior_mean = 0,
                  intercept_prior_SD = 1)
  expect_match(sc, "normal_lpdf(b_mub | 0, 2)", fixed = TRUE)
  expect_match(sc, "normal_lpdf(Intercept_muc | 0, 1)", fixed = TRUE)
  expect_match(sc, "exponential_lpdf(phi | 0.1)", fixed = TRUE)
})

test_that("composition responses are checked", {
  bad <- comp
  bad$a <- bad$a + 0.1
  expect_error(suppressMessages(ordbetareg(cbind(a, b, c) ~ x1, data = bad,
                                           family = "zadr", return_stancode = TRUE)),
               "sum to 1")
  expect_error(comp_code(formula = a ~ x1, family = "zadr"), "one column per")
  expect_error(comp_code(formula = mvbf(cbind(a, b, c) ~ x1, x1 ~ 1),
                         family = "zadr"), "multivariate")
  expect_error(comp_code(formula = cbind(a, b, c) ~ x1, family = "beta"))
})

test_that("generated composition models parse", {
  skip_if_not_installed("rstan")
  for (fam in .composition_families) {
    sc <- comp_code(formula = bf(cbind(a, b, c) ~ x1 + (1 | g), phi ~ x1),
                    family = fam)
    expect_no_error(rstan::stanc(model_code = sc))
  }
})

# Post-processing, on hand-made draws -----------------------------------------

# Reference densities. For the ordered Dirichlet, the probability of a
# pattern of zeros is integrated numerically from the model's definition
# rather than taken from the package's closed form: with utilities
# z_k = theta_k + Gumbel errors, condition on which category m has the
# largest utility and on its value t. Every other category k then trails the
# best of the others by t - z_k, so it is present when z_k >= t - cut_k; the
# top category is present when the second largest utility is at most
# t + cut_m, always so when cut_m >= 0.
od_pattern_integral <- function(on, theta, cut) {
  F <- function(x, k) exp(-exp(-(x - theta[k])))
  f <- function(x, k) exp(-(x - theta[k]) - exp(-(x - theta[k])))
  K <- length(theta)
  # P(status of k and z_k below upper), for k other than the top, given t
  other <- function(t, k, upper) {
    if (on[k]) pmax(F(upper, k) - F(t - cut[k], k), 0) else F(pmin(upper, t - cut[k]), k)
  }
  given_top <- function(t, m) {
    rest <- setdiff(seq_len(K), m)
    below <- function(upper) {
      Reduce(`*`, lapply(rest, function(k) other(t, k, upper)), rep(1, length(t)))
    }
    if (on[m]) {
      below(t + min(cut[m], 0))
    } else if (cut[m] < 0) {
      below(t) - below(t + cut[m])  # the second largest is within -cut_m
    } else {
      0 * t
    }
  }
  sum(vapply(seq_len(K), function(m) {
    stats::integrate(function(t) f(t, m) * given_top(t, m), -Inf, Inf,
                     rel.tol = 1e-10)$value
  }, numeric(1)))
}
ref_ordered_dirichlet <- function(y, theta, phi, cut) {
  on <- y > 0
  p_empty <- od_pattern_integral(rep(FALSE, length(y)), theta, cut)
  lp <- log(od_pattern_integral(on, theta, cut)) - log1p(-p_empty)
  if (sum(on) == 1) return(lp)
  mu <- exp(theta) / sum(exp(theta))
  alpha <- phi * mu[on] / sum(mu[on])
  lp + lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1) * log(y[on]))
}
ref_zadr <- function(y, eta, phi, theta) {
  mu <- exp(eta) / sum(exp(eta))
  on <- y > 0
  alpha <- phi * mu[on] / sum(mu[on])
  log(theta[sum(2^(which(on) - 1))]) + lgamma(phi) - sum(lgamma(alpha)) +
    sum((alpha - 1) * log(y[on]))
}

fake_prep <- function(family, S = 4) {
  Y <- as.matrix(comp[1:10, c("a", "b", "c")])
  N <- nrow(Y)
  draw_mat <- function() matrix(rnorm(S * N, sd = 0.7), S, N)
  dpars <- list(mub = draw_mat(), muc = draw_mat(), phi = rexp(S, 0.1) + 1)
  if (family == "ordered_dirichlet") {
    # some thresholds negative, but no pair summing to less than zero, so
    # that every pattern in the data is possible
    dpars <- c(dpars, list(cutA = rnorm(S, 1.5), cutB = rnorm(S, 1.5),
                           cutC = rnorm(S, -0.3, 0.3)))
  } else {
    w <- .zadr_weight_names(3)
    dpars <- c(dpars, stats::setNames(lapply(w, function(x) rexp(S)), w))
  }
  structure(list(ndraws = S, nobs = N, cats = c("a", "b", "c"), refcat = 1L,
                 family = list(name = family), dpars = dpars, data = list(Y = Y)),
            class = "brmsprep")
}

test_that("log_lik matches the models' densities", {
  set.seed(3)
  prep <- fake_prep("ordered_dirichlet")
  for (i in 1:10) {
    ref <- vapply(1:4, function(s) {
      d <- prep$dpars
      ref_ordered_dirichlet(prep$data$Y[i, ],
                            c(0, d$mub[s, i], d$muc[s, i]), d$phi[s],
                            c(d$cutA[s], d$cutB[s], d$cutC[s]))
    }, numeric(1))
    expect_equal(.comp_log_lik(i, prep), ref, tolerance = 1e-6)
  }
  prep <- fake_prep("zadr")
  w <- vapply(.zadr_weight_names(3), function(x) prep$dpars[[x]], numeric(4))
  for (i in 1:10) {
    ref <- vapply(1:4, function(s) {
      d <- prep$dpars
      ref_zadr(prep$data$Y[i, ], c(0, d$mub[s, i], d$muc[s, i]), d$phi[s],
               w[s, ] / sum(w[s, ]))
    }, numeric(1))
    expect_equal(.comp_log_lik(i, prep), ref)
  }
})

test_that("the ordered Dirichlet with two categories is the ordered beta", {
  set.seed(5)
  S <- 6
  y <- c(0, 0.3, 0.8, 1)   # the share of the second category
  k1 <- c(-2, 0.5, -1, -3, 1, 0)          # both cutpoints positive in two draws
  k2 <- k1 + c(3, 1, 0.5, 2.5, 2, 0.2)
  prep <- structure(list(
    ndraws = S, nobs = length(y), cats = c("a", "b"), refcat = 1L,
    family = list(name = "ordered_dirichlet"),
    dpars = list(mub = matrix(rnorm(S * length(y)), S, length(y)),
                 phi = rexp(S, 0.2) + 1, cutA = k2, cutB = -k1),
    data = list(Y = cbind(1 - y, y))), class = "brmsprep")
  for (i in seq_along(y)) {
    ref <- vapply(seq_len(S), function(s) {
      dordbeta(y[i], mu = plogis(prep$dpars$mub[s, i]), phi = prep$dpars$phi[s],
               cutpoints = c(k1[s], k2[s]), log = TRUE)
    }, numeric(1))
    expect_equal(.comp_log_lik(i, prep), ref)
  }
})

test_that("predictions are compositions that agree with the expected values", {
  for (fam in .composition_families) {
    set.seed(4)
    prep <- fake_prep(fam, S = 1)
    # many draws of the same parameters
    prep$dpars <- lapply(prep$dpars, function(x) {
      if (is.matrix(x)) x[rep(1, 20000), ] else rep(x, 20000)
    })
    prep$ndraws <- 20000
    ep <- .comp_epred(prep)
    expect_equal(dim(ep), c(20000, 10, 3))
    expect_equal(apply(ep, c(1, 2), sum), matrix(1, 20000, 10))
    pp <- .comp_predict(3, prep)
    expect_equal(rowSums(pp), rep(1, 20000))
    expect_equal(colMeans(pp), ep[1, 3, ], tolerance = 0.03)
    # the share of each pattern of zeros matches its probability
    lp <- .comp_parts(prep, 3)$lp[1, ]
    ids <- apply(pp > 0, 1, .comp_pattern_id)
    expect_equal(as.vector(table(factor(ids, levels = 1:7))) / 20000, exp(lp),
                 tolerance = 0.05)
  }
})

test_that("ordered beta tools refuse composition models", {
  fake <- list(family = .composition_family("zadr", 3))
  expect_error(.resolve_dv(fake), "family = \"zadr\"")
  expect_error(.stop_if_composition(list(family = .composition_family("ordered_dirichlet", 3))),
               "ordered beta models")
  expect_silent(.stop_if_composition(list(family = .ordbeta_family())))
})
