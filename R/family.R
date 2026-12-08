# The ordered beta regression family for brms, and its post-processing methods.
#
# Notation, shared with R/distribution.R: for linear predictor eta (logit scale),
# dispersion phi and thresholds k1 < k2, with k1 = cutzero and
# k2 = cutzero + exp(cutone) in the fitted model,
#   P(y = 0)     = 1 - plogis(eta - k1)
#   P(y = 1)     = plogis(eta - k2)
#   P(0 < y < 1) = plogis(eta - k1) - plogis(eta - k2)
# and y given 0 < y < 1 is Beta(plogis(eta) * phi, (1 - plogis(eta)) * phi).

#' Probabilities and beta shapes of the ordered beta distribution
#' @param eta Linear predictor on the logit scale.
#' @param k1,k2 The two thresholds on the logit scale.
#' @noRd
.ordbeta_parts <- function(eta, phi, k1, k2) {
  m <- plogis(eta)
  list(p0 = 1 - plogis(eta - k1),
       p1 = plogis(eta - k2),
       m = m,
       shape1 = m * phi,
       shape2 = (1 - m) * phi)
}

#' The same quantities from a brms prediction object
#' @noRd
.ordbeta_dpars <- function(prep, i = NULL) {
  cutzero <- brms::get_dpar(prep, "cutzero", i = i)
  .ordbeta_parts(eta = brms::get_dpar(prep, "mu", i = i),
                 phi = brms::get_dpar(prep, "phi", i = i),
                 k1 = cutzero,
                 k2 = cutzero + exp(brms::get_dpar(prep, "cutone", i = i)))
}

#' posterior_predict method for the ordbeta family (one observation, all draws)
#'
#' `output = "random"` draws responses. `ntrys > 5` is used by
#' `pp_check_ordbeta()` to request draws from the continuous (beta) part only.
#' `output = "pit"` returns the randomized probability integral transform of
#' the observed response, with one uniform per observation shared across
#' draws, so that averaging over draws gives the PIT of the posterior
#' predictive distribution. `output = "probability"` returns the CDF.
#' @noRd
.ordbeta_predict <- function(i, prep, ..., output = "random", p = NULL) {
  dots <- list(...)
  x <- .ordbeta_dpars(prep, i)
  S <- prep$ndraws
  if (output == "random") {
    y_beta <- rbeta(S, x$shape1, x$shape2)
    if (isTRUE(dots$ntrys > 5)) return(y_beta)
    u <- runif(S)
    return(ifelse(u < x$p0, 0, ifelse(u > 1 - x$p1, 1, y_beta)))
  }
  if (output %in% c("pit", "probability")) {
    y <- if (is.null(dots$q)) prep$data$Y[i] else dots$q
    v <- if (output == "pit") runif(1) else 1
    if (y <= 0) return(v * x$p0)
    if (y >= 1) return(1 - x$p1 + v * x$p1)
    return(x$p0 + (1 - x$p0 - x$p1) * pbeta(y, x$shape1, x$shape2))
  }
  stop("output = '", output, "' is not implemented for ordered beta models.",
       call. = FALSE)
}

#' log_lik method for the ordbeta family
#' @noRd
.ordbeta_log_lik <- function(i, prep) {
  x <- .ordbeta_dpars(prep, i)
  y <- prep$data$Y[i]
  if (y == 0) return(log(x$p0))
  if (y == 1) return(log(x$p1))
  log(1 - x$p0 - x$p1) + dbeta(y, x$shape1, x$shape2, log = TRUE)
}

#' posterior_epred method for the ordbeta family, plus the components used by
#' posterior_epred_ordbeta()
#' @noRd
.ordbeta_epred <- function(prep, component = "all") {
  x <- .ordbeta_dpars(prep)
  switch(component,
         all = (1 - x$p0 - x$p1) * x$m + x$p1,
         bottom = x$p0,
         continuous = 1 - x$p0 - x$p1,
         top = x$p1,
         stop("component must be one of 'all', 'bottom', 'continuous' or 'top'.",
              call. = FALSE))
}

#' The brms custom family
#'
#' The methods stored here are saved inside every fitted model, so they are
#' one-line forwarders into the installed package: future fixes to
#' `.ordbeta_predict()` and friends reach models that were fit earlier. Their
#' signatures are frozen into fitted models, and the three internal names they
#' call must not be renamed. brms requires `(i, prep)` for `log_lik` and
#' `(i, prep, ...)` first for `posterior_predict`.
#' @noRd
.ordbeta_family <- function() {
  impl <- function(name) get(name, envir = asNamespace("ordbetareg"))
  brms::custom_family(
    "ord_beta_reg",
    dpars = c("mu", "phi", "cutzero", "cutone"),
    links = c("identity", "log", "identity", "identity"),
    lb = c(NA, 0, NA, NA),
    type = "real",
    log_lik = function(i, prep) impl(".ordbeta_log_lik")(i, prep),
    posterior_predict = function(i, prep, ..., output = "random", p = NULL)
      impl(".ordbeta_predict")(i, prep, ..., output = output, p = p),
    posterior_epred = function(prep) impl(".ordbeta_epred")(prep)
  )
}

#' Stan functions for the likelihood and the induced Dirichlet cutpoint prior
#' @noRd
.ordbeta_stanvars <- function() {

  stan_funs <- "

    real ord_beta_reg_lpdf(real y, real mu, real phi, real cutzero, real cutone) {

    vector[2] thresh;
    thresh[1] = cutzero;
    thresh[2] = cutzero + exp(cutone);

  if(y==0) {
      return log1m_inv_logit(mu - thresh[1]);
    } else if(y==1) {
      return log_inv_logit(mu  - thresh[2]);
    } else {
      return log_diff_exp(log_inv_logit(mu   - thresh[1]), log_inv_logit(mu - thresh[2])) +
                beta_lpdf(y|exp(log_inv_logit(mu) + log(phi)),exp(log1m_inv_logit(mu) + log(phi)));
    }
  }"

  # code from Michael Betancourt/Staffan Betner
  # discussion here: https://discourse.mc-stan.org/t/dirichlet-prior-on-ordinal-regression-cutpoints-in-brms/20640
  dirichlet_prior <- "
  real induced_dirichlet_lpdf(real nocut, vector alpha, real phi, int cutnum, real cut1, real cut2) {
    int K = num_elements(alpha);
    vector[K-1] c = [cut1, cut1 + exp(cut2)]';
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    if(cutnum==1) {

    // Induced ordinal probabilities
    p[1] = 1 - sigma[1];
    for (k in 2:(K - 1))
      p[k] = sigma[k - 1] - sigma[k];
    p[K] = sigma[K - 1];

    // Baseline column of Jacobian
    for (k in 1:K) J[k, 1] = 1;

    // Diagonal entries of Jacobian
    for (k in 2:K) {
      real rho = sigma[k - 1] * (1 - sigma[k - 1]);
      J[k, k] = - rho;
      J[k - 1, k] = rho;
    }

    // divide in half for the two cutpoints

    // don't forget the ordered transformation

      return   dirichlet_lpdf(p | alpha)
           + log_determinant(J) + cut2;

    } else {

      return(0);

    }


  }

  real induced_dirichlet_rng(vector alpha, real phi, int cutnum, real cut1, real cut2) {

    int K = num_elements(alpha);
    vector[K] p;
    vector[K-1] cutpoints;

    // need to reverse the steps
    // first get the dirichlet probabilities conditional on alpha

    p = dirichlet_rng(alpha);

    // then do the *reverse* transformation to get cutpoints

    for(k in 1:(K-1)) {

       if(k==1) {

          cutpoints[k] = phi - logit(1 - p[k]);

       } else {

          cutpoints[k] = phi - logit(inv_logit(phi - cutpoints[k-1]) - p[k]);

       }

    }

    return  cutpoints[cutnum];
  }
"
  brms::stanvar(scode = stan_funs, block = "functions") +
    brms::stanvar(scode = dirichlet_prior, block = "functions")
}

#' Update an ordbetareg Fit to the Installed Package's Methods
#'
#' Models fit with ordbetareg 0.8 or earlier store their own copy of the
#' code `brms` uses for post-processing. With brms 2.23 that code fails
#' (`argument "draws" is missing`); later versions of brms can run it again,
#' but it lacks the fixes and features of later versions of ordbetareg, such
#' as `posterior_predict(output = "pit")`. This function swaps in the methods
#' from the installed version of ordbetareg.
#'
#' `pp_check_ordbeta()`, the calibration checks and the other ordbetareg
#' plotting functions do this automatically. Call it yourself before using `brms` functions
#' such as [brms::posterior_predict()] or [brms::pp_check()] directly on a
#' model fit with an older version, and save the result to avoid repeating it.
#'
#' @param model A fitted [ordbetareg()] model.
#' @return The model with updated family methods. Nothing else is changed.
#' @examples
#' data("ord_fit_mean")
#' ord_fit_mean <- refresh_ordbeta(ord_fit_mean)
#' @export
refresh_ordbeta <- function(model) {
  fresh <- .ordbeta_family()
  methods <- c("log_lik", "posterior_predict", "posterior_epred")
  patch <- function(f) {
    if (inherits(f, "customfamily") && identical(f$name, "ord_beta_reg")) {
      f[methods] <- fresh[methods]
    }
    f
  }
  if (inherits(model$formula, "mvbrmsformula")) {
    model$formula$forms <- lapply(model$formula$forms, function(x) {
      x$family <- patch(x$family)
      x
    })
  } else {
    model$formula$family <- patch(model$formula$family)
  }
  # multivariate fits store a plain list of per-response families
  model$family <- if (inherits(model$family, "family")) {
    patch(model$family)
  } else {
    lapply(model$family, patch)
  }
  model
}

#' Whether a model's stored methods differ from the installed ones
#' @noRd
.has_stale_methods <- function(model) {
  fams <- if (inherits(model$formula, "mvbrmsformula")) {
    lapply(model$formula$forms, function(x) x$family)
  } else {
    list(model$formula$family)
  }
  fresh <- .ordbeta_family()
  methods <- c("log_lik", "posterior_predict", "posterior_epred")
  any(vapply(fams, function(f) {
    inherits(f, "customfamily") && identical(f$name, "ord_beta_reg") &&
      !all(vapply(methods, function(m) {
        identical(deparse(f[[m]]), deparse(fresh[[m]]))
      }, logical(1)))
  }, logical(1)))
}

#' Call a brms post-processing function with the installed methods
#'
#' If the model carries methods from an older version of ordbetareg, refresh
#' them before calling `fun(model, ...)`. Waiting for the call to fail is not
#' enough: brms 2.23 could not call the methods of ordbetareg 0.8 and earlier
#' (#36), but brms 2.24 can, so with it an old fit would quietly use the old
#' code.
#' @return A list with the `value` of the call and the `model` it used, so
#'   callers can reuse a refreshed model for later calls.
#' @noRd
.with_refresh <- function(fun, model, ...) {
  if (.has_stale_methods(model)) {
    message("This model was fit with an older version of ordbetareg; using the ",
            "methods of the installed version. Run `model <- refresh_ordbeta(model)` ",
            "once to skip this step.")
    model <- refresh_ordbeta(model)
  }
  list(value = fun(model, ...), model = model)
}
