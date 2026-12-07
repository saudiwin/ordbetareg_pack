# ordbetareg() passes its own `data` argument to brm(), so the fit must be
# told the name of the user's data: insight and marginaleffects look the data
# up by that name, and summary() prints it. brm() is replaced by a stub that
# returns its data, so no model is compiled or fitted.

stub_brm <- function(formula, data, ...) {
  structure(list(formula = formula, data = data), class = "brmsfit")
}

test_that("fits record the name of the user's data, not `data`", {
  local_mocked_bindings(brm = stub_brm)

  my_data <- d
  fit <- suppressMessages(ordbetareg(y ~ x, data = my_data))
  expect_identical(attr(fit$data, "data_name"), "my_data")

  shares <- data.frame(a = c(0.5, 0, 1), b = c(0.5, 0.2, 0), c = c(0, 0.8, 0),
                       x = 1:3)
  for (fam in .composition_families) {
    fit <- suppressWarnings(suppressMessages(
      ordbetareg(cbind(a, b, c) ~ x, data = shares, family = fam)))
    expect_identical(attr(fit$data, "data_name"), "shares")
  }
})

test_that("an expression passed as data is recorded as brm() would record it", {
  local_mocked_bindings(brm = stub_brm)

  fit <- suppressMessages(ordbetareg(y ~ x, data = d[d$x > 0, ]))
  expect_identical(attr(fit$data, "data_name"), "d[d$x > 0, ]")
})
