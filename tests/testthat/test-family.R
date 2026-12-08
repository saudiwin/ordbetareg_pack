# Issue #36 and the post-processing methods of the ordbeta family

test_that("posterior_predict works on the bundled fits (#36)", {
  data("ord_fit_mean", package = "ordbetareg")
  yrep <- brms::posterior_predict(ord_fit_mean, ndraws = 5)
  expect_equal(dim(yrep), c(5L, nrow(ord_fit_mean$data)))
  expect_true(all(yrep >= 0 & yrep <= 1))

  data("fit_multivariate", package = "ordbetareg")
  expect_no_error(brms::posterior_predict(fit_multivariate, resp = "outcome", ndraws = 5))
})

test_that("refresh_ordbeta repairs a fit with legacy methods (#36)", {
  data("ord_fit_mean", package = "ordbetareg")
  legacy <- make_legacy(ord_fit_mean)
  expect_true(ordbetareg:::.has_stale_methods(legacy))
  # brms 2.23 passed `prep` by name, which the old methods, whose second
  # argument is `draws`, could not take; brms 2.24 passes it by position
  if (utils::packageVersion("brms") < "2.24.0") {
    expect_error(brms::posterior_predict(legacy, ndraws = 2), "draws")
  }
  fixed <- refresh_ordbeta(legacy)
  expect_false(ordbetareg:::.has_stale_methods(fixed))
  expect_no_error(brms::posterior_predict(fixed, ndraws = 2))
})

test_that(".with_refresh refreshes stale fits before the call", {
  data("ord_fit_mean", package = "ordbetareg")
  legacy <- make_legacy(ord_fit_mean)
  expect_message(res <- ordbetareg:::.with_refresh(brms::posterior_predict, legacy, ndraws = 2),
                 "older version of ordbetareg")
  expect_equal(dim(res$value), c(2L, nrow(ord_fit_mean$data)))
  expect_false(ordbetareg:::.has_stale_methods(res$model))
})

test_that(".with_refresh passes on errors from the call", {
  data("ord_fit_mean", package = "ordbetareg")
  expect_error(
    ordbetareg:::.with_refresh(brms::posterior_predict, ord_fit_mean,
                               newdata = data.frame(not_a_column = 1)),
    class = "error")
})

test_that("pp_check_ordbeta returns the requested panels", {
  data("ord_fit_mean", package = "ordbetareg")
  expect_named(pp_check_ordbeta(ord_fit_mean), c("discrete", "continuous"))
  expect_named(pp_check_ordbeta(ord_fit_mean, type = "discrete"), "discrete")
  # type = "continuous" used to fail on a missing object (plot_data_bar)
  expect_named(pp_check_ordbeta(ord_fit_mean, type = "continuous"), "continuous")
})

test_that("pp_check_ordbeta refreshes a legacy fit automatically", {
  data("ord_fit_mean", package = "ordbetareg")
  expect_message(p <- pp_check_ordbeta(make_legacy(ord_fit_mean), type = "discrete"),
                 "older version of ordbetareg")
  expect_named(p, "discrete")
})

test_that("posterior_predict(output = 'pit') gives values in [0, 1]", {
  data("ord_fit_mean", package = "ordbetareg")
  pit <- brms::posterior_predict(ord_fit_mean, output = "pit", ndraws = 10)
  expect_equal(dim(pit), c(10L, nrow(ord_fit_mean$data)))
  expect_true(all(pit >= 0 & pit <= 1))
})

test_that("posterior_epred and posterior_epred_ordbeta agree", {
  data("ord_fit_mean", package = "ordbetareg")
  a <- brms::posterior_epred(ord_fit_mean, draw_ids = 1:5)
  b <- posterior_epred_ordbeta(ord_fit_mean, draw_ids = 1:5)
  expect_equal(a, b)
  parts <- lapply(c("bottom", "continuous", "top"), function(comp) {
    posterior_epred_ordbeta(ord_fit_mean, component = comp, draw_ids = 1:5)
  })
  expect_equal(parts[[1]] + parts[[2]] + parts[[3]], matrix(1, 5, ncol(a)))
})
