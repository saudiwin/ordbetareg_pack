# Issues #21, #25, #32, #35 and the default priors

test_that("intercept-only models build (#21)", {
  sc <- stancode(formula = y ~ 1 + (1 | g))
  expect_false(grepl("normal_lpdf(b |", sc, fixed = TRUE))
})

test_that("half-specified intercept priors are filled in (#32)", {
  expect_match(stancode(formula = y ~ x, intercept_prior_SD = 10),
               "normal_lpdf(Intercept | 0, 10)", fixed = TRUE)
  expect_match(stancode(formula = y ~ x, intercept_prior_mean = 1),
               "normal_lpdf(Intercept | 1, 5)", fixed = TRUE)
  expect_match(stancode(formula = bf(y ~ x, phi ~ z), phi_intercept_prior_mean = 1),
               "normal_lpdf(Intercept_phi | 1, 5)", fixed = TRUE)
})

test_that("phi intercept prior works without center = (#25)", {
  expect_match(stancode(formula = bf(y ~ x, phi ~ z), phi_intercept_prior_SD = 2),
               "normal_lpdf(Intercept_phi | 0, 2)", fixed = TRUE)
})

test_that("intercept priors respect center = FALSE (#25)", {
  sc <- stancode(formula = bf(y ~ x, center = FALSE),
                 intercept_prior_mean = 0, intercept_prior_SD = 1.5)
  expect_match(sc, "normal_lpdf(b[1] | 0, 1.5)", fixed = TRUE)
})

test_that("intercept priors work with `0 + Intercept`", {
  sc <- stancode(formula = y ~ 0 + Intercept + x,
                 intercept_prior_mean = 1, intercept_prior_SD = 2)
  expect_match(sc, "normal_lpdf(b[1] | 1, 2)", fixed = TRUE)
})

test_that("coef prior applies when phi has only varying intercepts (#35)", {
  expect_match(stancode(formula = bf(y ~ x, phi ~ (1 | g)), coef_prior_SD = 1),
               "normal_lpdf(b | 0, 1)", fixed = TRUE)
})

test_that("centered intercepts default to student_t(3, 0, 2.5)", {
  expect_match(stancode(formula = y ~ x),
               "student_t_lpdf(Intercept | 3, 0, 2.5)", fixed = TRUE)
  expect_match(stancode(formula = bf(y ~ x, phi ~ z)),
               "student_t_lpdf(Intercept_phi | 3, 0, 2.5)", fixed = TRUE)
})

test_that("non-centered intercepts get the coefficient prior, as in 0.8", {
  sc <- stancode(formula = bf(y ~ x, center = FALSE), coef_prior_SD = 3)
  expect_match(sc, "normal_lpdf(b | 0, 3)", fixed = TRUE)
  expect_false(grepl("student_t_lpdf(b", sc, fixed = TRUE))
  # phi stays centered, so its intercept keeps the student_t default
  sc <- stancode(formula = bf(y ~ x, phi ~ z, center = FALSE))
  expect_match(sc, "student_t_lpdf(Intercept_phi | 3, 0, 2.5)", fixed = TRUE)
})

test_that("phi gets the exponential prior only when it is not modeled", {
  expect_match(stancode(formula = y ~ x), "exponential_lpdf(phi | 0.1)", fixed = TRUE)
  sc <- stancode(formula = bf(y ~ x, phi ~ z))
  expect_false(grepl("exponential_lpdf(phi", sc, fixed = TRUE))
  expect_match(sc, "normal_lpdf(b_phi | 0, 5)", fixed = TRUE)
})

test_that("phi_reg is ignored with a message", {
  expect_message(
    ordbetareg(bf(y ~ x, phi ~ z), data = d, phi_reg = "both", return_stancode = TRUE),
    "phi_reg")
  # a typo no longer silently drops priors
  sc <- suppressMessages(
    ordbetareg(y ~ x, data = d, phi_reg = "Both", return_stancode = TRUE))
  expect_match(sc, "normal_lpdf(b | 0, 5)", fixed = TRUE)
})

test_that("extra_prior replaces the default prior for the same parameter", {
  sc <- stancode(formula = y ~ x,
                 extra_prior = brms::set_prior("normal(0, 1)", class = "b"))
  expect_match(sc, "normal_lpdf(b | 0, 1)", fixed = TRUE)
  expect_false(grepl("normal_lpdf(b | 0, 5)", sc, fixed = TRUE))
})

test_that("an explicit intercept prior on a model without one errors", {
  expect_error(stancode(formula = y ~ 0 + x, intercept_prior_mean = 0),
               "do not correspond")
})

test_that("every generated model parses", {
  skip_if_not_installed("rstan")
  forms <- list(y ~ x, y ~ 1 + (1 | g), bf(y ~ x, phi ~ (1 | g)),
                bf(y ~ x, phi ~ z), bf(y ~ x, center = FALSE))
  for (f in forms) {
    expect_no_error(rstan::stanc(model_code = stancode(formula = f)))
  }
})
