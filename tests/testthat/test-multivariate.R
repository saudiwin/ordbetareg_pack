# Issue #18: multivariate models

test_that("every response in an mvbind() model gets its priors", {
  sc <- stancode(formula = bf(mvbind(Y1, Y_2, Y3) ~ x) + brms::set_rescor(FALSE))
  for (r in c("Y1", "Y2", "Y3")) {
    expect_match(sc, paste0("induced_dirichlet_lpdf(cutzero_", r), fixed = TRUE)
    expect_match(sc, paste0("normal_lpdf(b_", r), fixed = TRUE)
  }
})

test_that("a plain mvbind() formula is treated as multivariate", {
  sc <- stancode(formula = mvbind(Y1, Y_2) ~ x)
  expect_match(sc, "induced_dirichlet_lpdf(cutzero_Y2", fixed = TRUE)
})

test_that("mixed families work without dplyr attached and keep sub-formulas", {
  f <- brms::mvbf(bf(Y1 ~ x, phi ~ z), bf(Yg ~ x, family = gaussian()),
                  rescor = FALSE)
  sc <- stancode(formula = f)
  expect_match(sc, "b_phi_Y1", fixed = TRUE)
  expect_match(sc, "sigma_Yg", fixed = TRUE)
  expect_false(grepl("cutzero_Yg", sc, fixed = TRUE))
})

test_that("responses are normalized and bounds kept per response", {
  cols <- ordbetareg:::.response_columns(bf(mvbind(Y1, Y_2) ~ x) + brms::set_rescor(FALSE))
  expect_equal(unname(cols), c("Y1", "Y_2"))
  expect_equal(names(cols), c("Y1", "Y2"))
  n <- suppressMessages(ordbetareg:::.normalize_responses(d, cols))
  expect_true(all(n$data$Y_2 >= 0 & n$data$Y_2 <= 1))
  expect_equal(n$bounds$Y2$upper, max(d$Y_2))
  expect_equal(n$bounds$Y1$upper, 1)
})

test_that("true_bounds can be given per response", {
  cols <- c(Y1 = "Y1", Y2 = "Y_2")
  n <- ordbetareg:::.normalize_responses(d, cols, true_bounds = list(Y_2 = c(0, 20)))
  expect_equal(n$bounds$Y2$upper, 20)
})

test_that("dv accepts the column name or the brms response name", {
  fake <- list(formula = bf(mvbind(Y1, Y_2) ~ x) + brms::set_rescor(FALSE))
  expect_equal(ordbetareg:::.resolve_dv(fake, "Y_2")$resp, "Y2")
  expect_equal(ordbetareg:::.resolve_dv(fake, "Y2")$col, "Y_2")
  expect_error(ordbetareg:::.resolve_dv(fake, "nope"), "must name")
  expect_error(ordbetareg:::.resolve_dv(fake), "several")
})

test_that("dv resolves on a fitted model and rejects non-ordbeta responses", {
  data("fit_multivariate", package = "ordbetareg")
  expect_equal(ordbetareg:::.resolve_dv(fit_multivariate, "outcome")$resp, "outcome")
  expect_error(ordbetareg:::.resolve_dv(fit_multivariate, "Z"), "must name")
  # only one ordered beta response, so dv can be left out
  expect_equal(ordbetareg:::.resolve_dv(fit_multivariate)$col, "outcome")
  expect_named(pp_check_ordbeta(fit_multivariate, dv = "outcome", type = "discrete"),
               "discrete")
})
