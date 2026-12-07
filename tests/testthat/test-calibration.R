# Issue #34: calibration-based checks

test_that("calibration checks return ggplots", {
  skip_if_not_installed("bayesplot", "1.16.0")
  data("ord_fit_mean", package = "ordbetareg")
  expect_s3_class(ppc_ordbeta_calibration(ord_fit_mean, B = 50, seed = 1), "ggplot")
  expect_s3_class(
    suppressMessages(ppc_ordbeta_calibration(ord_fit_mean, loo = TRUE, B = 50, seed = 1)),
    "ggplot")
  expect_s3_class(ppc_ordbeta_pav_residuals(ord_fit_mean, "income", B = 50, seed = 1),
                  "ggplot")
  expect_s3_class(ppc_ordbeta_pit_ecdf(ord_fit_mean, seed = 1), "ggplot")
  expect_s3_class(suppressMessages(ppc_ordbeta_pit_ecdf(ord_fit_mean, loo = TRUE, seed = 1)),
                  "ggplot")
})

test_that("PAV calibration of a calibrated forecast stays in its band", {
  set.seed(3)
  p_s <- matrix(runif(2000, 0.05, 0.95), nrow = 1)
  p_s <- p_s[rep(1, 20), ]
  y <- rbinom(2000, 1, p_s[1, ])
  cd <- ordbetareg:::.pav_calibration(y, p_s, B = 200)
  expect_lt(mean(cd$outside), 0.05)
  expect_equal(cd$p, p_s[1, ])
})

test_that("calibration data match posterior_epred_ordbeta", {
  data("ord_fit_mean", package = "ordbetareg")
  cd <- ordbetareg:::.ordbeta_calibration_data(ord_fit_mean, NULL, FALSE, NULL,
                                               "joint", 0.95, 10, NULL, 1)
  top <- colMeans(posterior_epred_ordbeta(ord_fit_mean, component = "top"))
  expect_equal(cd$p[cd$event == "P(y = 1)"], top)
})

test_that("in-sample PIT values match posterior_predict(output = 'pit') on the interior", {
  data("ord_fit_mean", package = "ordbetareg")
  d <- ordbetareg:::.resolve_dv(ord_fit_mean)
  pit <- ordbetareg:::.ordbeta_pit_values(ord_fit_mean, d, FALSE, NULL, NULL)
  native <- colMeans(brms::posterior_predict(ord_fit_mean, output = "pit"))
  y <- ord_fit_mean$data[[1]]
  interior <- y > 0 & y < 1
  expect_equal(pit[interior], native[interior])
})

test_that("covariate is validated", {
  skip_if_not_installed("bayesplot", "1.16.0")
  data("ord_fit_mean", package = "ordbetareg")
  expect_error(ppc_ordbeta_pav_residuals(ord_fit_mean, "nope", B = 10), "column")
  expect_error(ppc_ordbeta_pav_residuals(ord_fit_mean, 1:3, B = 10), "one value")
})
