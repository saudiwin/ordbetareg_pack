# Shared test data and helpers. Stan code is generated without compiling, so
# these tests run in seconds.

set.seed(1)
d <- data.frame(y = runif(200), Y1 = runif(200), Y_2 = runif(200) * 10,
                Y3 = runif(200), Yg = rnorm(200),
                x = rnorm(200), z = rnorm(200), g = rep(1:10, 20))

stancode <- function(...) {
  suppressMessages(ordbetareg(data = d, return_stancode = TRUE, ...))
}

# a copy of a fit whose family methods behave like ordbetareg <= 0.8 under
# brms >= 2.23: no method stored in the family, and a broken one in its env
make_legacy <- function(fit) {
  env <- new.env()
  env$posterior_predict_ord_beta_reg <- function(i, draws, ...) draws
  env$log_lik_ord_beta_reg <- function(i, draws) draws
  env$posterior_epred_ord_beta_reg <- function(draws) draws
  strip <- function(f) {
    f[c("log_lik", "posterior_predict", "posterior_epred")] <- list(NULL)
    f$env <- env
    f
  }
  fit$family <- strip(fit$family)
  fit$formula$family <- strip(fit$formula$family)
  fit
}
