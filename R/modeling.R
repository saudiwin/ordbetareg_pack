# Main modeling functions for the package

#' Fit Ordered Beta Regression Model
#'
#' This function allows you to estimate an ordered beta regression model
#' via a formula syntax.
#'
#' This function is a wrapper around the [brms::brm] function, which is a
#' powerful Bayesian regression modeling engine using Stan. To fully explore
#' the options available, including dynamic and hierarchical modeling, please
#' see the documentation for the `brm` function above. As the ordered beta
#' regression model is currently not available in `brms` natively, this modeling
#' function allows a `brms` model to be fit with the ordered beta regression
#' distribution.
#'
#' For more information about the model, see the paper here: https://osf.io/preprints/socarxiv/2sx6y/.
#'
#' This function allows you to set priors on the dispersion parameter,
#' the cutpoints, and the regression coefficients (see below for options).
#' However, to add specific priors on individual covariates, you would need
#' to use the [brms::set_prior] function by specifying an individual covariate
#' (see function documentation) and passing the result of the function call
#' to the `extra_prior` argument.
#'
#' This function will also automatically normalize the outcome so that it
#' lies in the \\[0,1\\] interval, as required by beta regression. For furthur
#' information, see the documentation for the [normalize] function.
#'
#' Priors can be set on a variety of coefficients in the model, see
#' the description of parameters `coef_prior_mean` and `intercept_prior_mean`,
#' in addition to setting a custom prior with the `extra_prior` option.
#' When setting priors on intercepts, it is important to note that
#' by default, all intercepts in brms are centered (the means are
#' subtracted from the data). As a result, a prior set on the default
#' intercept will have a different interpretation than a traditional
#' intercept (i.e. the value of the outcome when the covariates are
#' all zero). To change this setting, use the [brms::bf()] function
#' as a wrapper around the formula with the option `center=FALSE` to
#' set priors on a traditional non-centered intercept.
#'
#' Note that while `brms` also supports adding `0 + Intercept` to the
#' formula to address this issue, `ordbetareg` does not support this
#' syntax. Instead, use `center=FALSE` as an option to [brms::bf()].
#'
#' Priors are matched to the parameters the formula creates. Coefficients
#' on the mean get the `coef_prior_*` prior; a constant `phi` gets the
#' `phi_prior` exponential prior, while a modeled `phi` (e.g. `phi ~ x` in
#' [brms::bf()]) gets the `phi_coef_prior_*` prior on its coefficients; and
#' the intercepts get the `intercept_prior_*` and `phi_intercept_prior_*`
#' priors, or `student_t(3, 0, 2.5)` if those are not set. A model with only
#' an intercept for the mean (e.g. `y ~ 1 + (1|group)`) needs no special
#' options.
#'
#' For multivariate models built with [brms::mvbf()] or `mvbind()`, every
#' response without a family of its own is modeled with the ordered beta
#' distribution and gets its own set of the priors above. Responses given a
#' family, such as `bf(z ~ x, family = gaussian())`, are left to `brms` and
#' its default priors.
#'
#' @section Composition models:
#' With `family = "ordered_dirichlet"` or `"zadr"`, the response is a
#' composition: shares of a whole that sum to one, any of which may be
#' exactly zero (e.g. budget shares or time use). Give it as one column per
#' category, `cbind(y1, y2, y3) ~ x`, with every row summing to 1. Both models
#' first draw which shares are nonzero, then the nonzero shares from a
#' Dirichlet distribution whose means are a softmax of one linear predictor
#' per category, taken over the nonzero categories only, and whose precision
#' is `phi` (which can be modeled, e.g. `bf(cbind(y1, y2, y3) ~ x, phi ~ x)`).
#' In both, the first column is the reference category: its linear predictor
#' is zero, and every other category has its own coefficients (named
#' `mu<category>` in the output), relative to it. Reorder the columns in
#' `cbind()` to choose another reference. Both support at most 26 categories,
#' whose own parameters are named by the letters A to Z in column order.
#'
#' * `"ordered_dirichlet"`: each category has a latent utility
#'   \eqn{z_k = \theta_k + \epsilon_k} with independent standard Gumbel
#'   errors, where \eqn{\theta_k} is the linear predictor that sets the
#'   category's mean share, so that the softmax of the linear predictors is
#'   the chance of each category having the largest utility. Category
#'   \eqn{k} is zero when it trails the best of the other categories by more
#'   than its threshold \eqn{c_k}, conditional on at least one category being
#'   nonzero. A covariate that raises a category's share relative to the
#'   reference also makes it less likely to be zero, and every category's
#'   chance of a zero, the reference's included, depends on the covariates.
#'   The thresholds are named `cut` plus the category's letter by column
#'   position (`cutA` for the first column, `cutB`, ...), with prior
#'   `normal(0, 3)`; a negative threshold means the category is present only
#'   when it leads the others by more than \eqn{-c_k}. With two categories the
#'   model is the ordered beta with cutpoints \eqn{-c_2} and \eqn{c_1}. When
#'   `init` is left at its default, the thresholds start at 1 and the other
#'   parameters at random. Warns with more than 10 categories.
#' * `"zadr"` (Bayesian zero-adjusted Dirichlet, after Tsagris and Stewart
#'   2018): the pattern of zeros follows fixed probabilities, one for each
#'   of the \eqn{2^K - 1} patterns with at least one nonzero share, whatever
#'   the covariates. They are estimated as positive weights named `pat` plus
#'   the letters of the nonzero categories by column position; use
#'   [zadr_patterns()] for the probabilities. Warns with more than 8
#'   categories, since the number of weights doubles with each one.
#'
#'   Their prior is a symmetric Dirichlet with concentration
#'   \eqn{\alpha}, set by `dirichlet_prior` (default 1). It adds
#'   \eqn{\alpha} imaginary observations to each pattern, so the posterior
#'   mean of a pattern's probability is
#'   \eqn{(n_b + \alpha) / (N + (2^K - 1)\alpha)}, where \eqn{n_b} of the
#'   \eqn{N} observations have pattern \eqn{b}. The default is flat over the
#'   pattern probabilities, but it is not neutral: it expects most of the
#'   patterns to occur, and because each category is zero in nearly half of
#'   the patterns, it pulls every category's rate of zeros toward one half.
#'   Smaller values expect a few patterns to dominate. The number of
#'   patterns doubles with each category, and so does the prior's weight:
#'   the default adds 7 imaginary observations with 3 categories and 255
#'   with 8 categories. With more than 3 categories, `ordbetareg()` warns if
#'   `dirichlet_prior` is not set. A smaller value such as 0.1 often fits
#'   better; compare the fits with [brms::loo()]. Below 1, an observation
#'   whose pattern occurs only once is influential, which can give high
#'   Pareto \eqn{k} values.
#'
#' The coefficient, intercept and `phi` prior arguments apply to every
#' category but the reference. `true_bounds` is not used, nor is
#' `dirichlet_prior` for `"ordered_dirichlet"`. [brms::posterior_predict()] and [brms::posterior_epred()]
#' return draws x observations x categories arrays, and [brms::loo()] works
#' as for any other model. Composition models cannot be part of a
#' multivariate model.
#'
#' @references Tsagris, M. and Stewart, C. (2018). A Dirichlet regression
#'   model for compositional data with zeros. *Lobachevskii Journal of
#'   Mathematics*, 39(3), 398-412. \doi{10.1134/S1995080218030198}
#'
#' @param formula Either an R formula in the form response/DV ~ var1 + var2
#'   etc. *or* formula object as created/called by the `brms`
#'   [brms::bf] function.
#' @param data An R data frame or tibble containing the variables in the formula
#' @param true_bounds If the true bounds of the outcome/response
#'   don't exist in the data, pass a length 2 numeric vector
#'   of the minimum and maximum bounds to properly normalize
#'   the outcome/response. For multivariate models, either one
#'   vector used for every ordered beta response or a list of
#'   vectors named by response variable.
#' @param use_brm_multiple (T/F) Whether the model should use
#'   [brms::brm_multiple] for multiple
#'   imputation over multiple dataframes passed
#'   as a list to the `data` argument
#' @param phi_reg Deprecated and ignored. Priors are now matched to the
#'   parameters in the formula, so there is no need to say whether `phi`
#'   is modeled. This argument will be removed in a future release.
#' @param coef_prior_mean The mean of the Normal distribution prior on the
#'   regression coefficients (for predicting the mean of the response).
#'   Default is 0.
#' @param coef_prior_SD The SD of the Normal distribution prior on the
#'   regression coefficients (for predicting the mean of the response).
#'   Default is 5, which makes the prior weakly informative on the
#'   logit scale.
#' @param intercept_prior_mean The mean of the Normal distribution prior
#' for the intercept. If both this and `intercept_prior_SD` are NULL
#' (the default), the intercept gets a `student_t(3, 0, 2.5)` prior on the
#' logit scale, the same default `brms` gives a centered intercept. A
#' non-centered intercept (`center = FALSE` or `0 + Intercept`) is a
#' coefficient in `brms` and by default gets the coefficient prior instead.
#' If only `intercept_prior_SD` is set, the mean is
#' `coef_prior_mean`. To zero out the
#' intercept, set this parameter to 0 and `intercept_prior_SD` to a
#' very small number (0.01 or smaller). NOTE: the default intercept
#' in `brms` is centered: `brms` subtracts the predictor means internally, so
#' the prior applies to the intercept at the means of the predictors whether
#' or not you center them yourself. To use a
#' traditional intercept, either add `0 + Intercept` to the
#' formula or specify `center=FALSE` in the `bf` formula function for
#' `brms`. See [brms::brmsformula()] for more info.
#' @param intercept_prior_SD The SD of the Normal distribution prior
#' for the intercept. If both this and `intercept_prior_mean` are NULL
#' (the default), the intercept gets a `student_t(3, 0, 2.5)` prior. If
#' only `intercept_prior_mean` is set, the SD is `coef_prior_SD`.
#' @param phi_prior The mean parameter of the exponential prior on
#'  phi, which determines the dispersion of the beta distribution. The
#'  default is .1, which equals a mean of 10 and is thus weakly
#'  informative on the interval (0.4, 30). If the response has very low variance (i.e. tightly)
#'  clusters around a specific value, then decreasing this prior (and increasing the expected value)
#'  may be
#'  helpful. Checking the value of phi in the output of the model command
#'  will reveal if a value of 0.1 (mean of 10) is too small.
#' @param dirichlet_prior A vector of three integers
#'   corresponding to the prior parameters for the dirchlet distribution
#'   (alpha parameter) governing the location of the cutpoints between
#'   the components of the response (continuous vs. degenerate).
#'   The default is 1 which puts equal probability on
#'   degenerate versus continuous responses. For `family = "zadr"`, the standard value of 1
#'   can result in a poorly-fitting model if only some of the k categories are present.
#'   A lower value, such as 0.1, (i.e., more sparse category patterns) can result in a better
#'   fit. see "Composition models"
#'   below.
#' @param phi_coef_prior_mean The mean of the Normal distribution prior on the
#'   regression coefficients for predicting phi, the dispersion parameter.
#'   Only useful if a linear model is being fit to phi.
#'   Default is 0.
#' @param phi_coef_prior_SD The SD of the Normal distribution prior on the
#'   regression coefficients for predicting phi, the dispersion parameter.
#'   Only useful if a linear model is being fit to phi.
#'   Default is 5, which makes the prior weakly informative on the
#'   exponential scale.
#' @param phi_intercept_prior_mean The mean of the Normal distribution prior
#' for the phi (dispersion) regression intercept, on the log scale. Only used
#' if `phi` is modeled. If both this and `phi_intercept_prior_SD` are NULL
#' (the default), the intercept gets a `student_t(3, 0, 2.5)` prior. If only
#' `phi_intercept_prior_SD` is set, the mean is `phi_coef_prior_mean`. To
#' zero out the intercept, set this parameter to 0 and
#' `phi_intercept_prior_SD` to a very small number (0.01 or smaller).
#' @param phi_intercept_prior_SD The SD of the Normal distribution prior
#' for the phi (dispersion) regression intercept. If only
#' `phi_intercept_prior_mean` is set, the SD is `phi_coef_prior_SD`.
#' @param extra_prior An additional prior, such as a prior for a specific
#'  regression coefficient, added to the outcome regression by passing one of the `brms`
#'  functions [brms::set_prior] or [brms::prior_string] with appropriate
#'  values. A prior given here replaces the package's prior for the same
#'  parameter, if there is one.
#' @param manual_prior If you want to set your own custom priors with `brms`,
#' use this option to pass any valid `brms` priors such as those created with
#' [brms::set_prior] or [brms::prior_string]. Note that this option replaces
#' any other priors set. Useful especially when doing something unorthodox
#' like modeling cutpoints.
#' @param init This parameter is used to determine starting values for
#'   the Stan sampler to begin Markov Chain Monte Carlo sampling. It is
#'   set by default at 0 because the non-linear nature of beta regression
#'   means that it is possible to begin with extreme values depending on the
#'   scale of the covariates. Setting this to 0 helps the sampler find
#'   starting values. It does, on the other hand, limit the ability to detect
#'   convergence issues with Rhat statistics. If that is a concern, such as
#'   with an experimental feature of `brms`, set this to `"random"` to get
#'   more robust starting values (just be sure to scale the covariates so they are
#'   not too large in absolute size).
#' @param return_stancode If `TRUE`, will pass back the *only* the Stan code for the
#' model as a character vector rather than fitting the model.
#' @param family The distribution of the response: `"ordbeta"` (the default)
#'   for ordered beta regression, or `"ordered_dirichlet"` or `"zadr"` for a
#'   composition with zeros. See "Composition models" below.
#' @param ... All other arguments passed on to the `brm` function
#' @return A `brms` object fitted with the ordered beta regression distribution.
#' @examples
#' # load survey data that comes with the package
#'
#' library(dplyr)
#' data("pew")
#'
#' # prepare data
#'
#' model_data <- select(pew,therm,
#'              education="F_EDUCCAT2_FINAL",
#'              region="F_CREGION_FINAL",
#'              income="F_INCOME_FINAL")
#'
#' # It takes a while to fit the models. Run the code
#' # below if you want to load a saved fitted model from the
#' # package, otherwise use the model-fitting code
#'
#' data("ord_fit_mean")
#'
#'   \donttest{
#'   # fit the actual model
#'
#'   if(.Platform$OS.type!="windows") {
#'
#'     ord_fit_mean <- ordbetareg(formula=therm ~ education + income +
#'       (1|region),
#'       data=model_data,
#'       cores=2,chains=2)
#'
#'   }
#'
#'
#'   }
#'
#' # access values of the coefficients
#'
#' summary(ord_fit_mean)
#' @importFrom brms brm brm_multiple
#' @importFrom brms bf make_stancode custom_family stanvar set_prior posterior_predict
#' @export
ordbetareg <- function(formula=NULL,
                       data=NULL,
                       true_bounds=NULL,
                       phi_reg='none',
                       use_brm_multiple=FALSE,
                       coef_prior_mean=0,
                       coef_prior_SD=5,
                       intercept_prior_mean=NULL,
                       intercept_prior_SD=NULL,
                       phi_prior=.1,
                       dirichlet_prior=c(1,1,1),
                       phi_coef_prior_mean=0,
                       phi_coef_prior_SD=5,
                       phi_intercept_prior_mean=NULL,
                       phi_intercept_prior_SD=NULL,
                       extra_prior=NULL,
                       manual_prior=NULL,
                       init ="0",
                       return_stancode=FALSE,
                       family="ordbeta",
                       ...) {

  # what the user passed as `data`, captured before `data` is changed below
  data_expr <- substitute(data)

  if(family=="ordbeta") {

    message("Please note that the R brms package now implements the ordered beta family directly (as argument family='ordbeta'), 
            and as a consequence, this function is deprecated for ordered beta regression as the brms package offers more functionality.
            This function will continue to be maintained for backward compatibility, and the convenience plot functions (plot_hk, pp_check_ordbeta) will 
            continue to be made available via this package. Please note that there is also a convenience function, refresh_ordbeta(), that can
            be used to modify an old ordbetareg fit to work with current post-prediction functions like
            posterior_predict().")

  }

  family <- match.arg(family, c("ordbeta", .composition_families))

  if(is.null(formula)) {

    stop("You must pass a formula to the formula argument.")

  }

  if(is.null(data)) {

    stop("You must pass a data frame or tibble to the data argument.")

  }

  if(!missing(phi_reg)) {

    message("The `phi_reg` argument is no longer needed and is ignored: priors ",
            "are now matched to the parameters in the formula. It will be ",
            "removed in a future release.")

  }

  if(use_brm_multiple && is.data.frame(data)) {

    stop("To use brm_multiple with ordbetareg, please pass the multiple imputed datasets as a list to the data argument.\nMice objects are not currently supported.")

  }

  # one canonical brms formula; bf() also turns an mvbind() formula into a
  # multivariate formula with one sub-formula per response

  if(!inherits(formula, c("brmsformula", "mvbrmsformula"))) {

    formula <- brms::bf(formula)

  }

  if(family != "ordbeta") {

    fit <- .fit_composition(
      formula=formula, data=data, family=family,
      use_brm_multiple=use_brm_multiple, true_bounds=true_bounds,
      coef_prior=c(coef_prior_mean, coef_prior_SD),
      intercept_prior=.fill_prior_pair(intercept_prior_mean, intercept_prior_SD,
                                       coef_prior_mean, coef_prior_SD),
      phi_prior=phi_prior,
      phi_coef_prior=c(phi_coef_prior_mean, phi_coef_prior_SD),
      phi_intercept_prior=.fill_prior_pair(phi_intercept_prior_mean,
                                           phi_intercept_prior_SD,
                                           phi_coef_prior_mean,
                                           phi_coef_prior_SD),
      pattern_alpha=if(missing(dirichlet_prior)) 1 else dirichlet_prior,
      default_pattern_alpha=missing(dirichlet_prior),
      extra_prior=extra_prior, manual_prior=manual_prior, init=init,
      return_stancode=return_stancode, ...)

    return(if(use_brm_multiple) fit else .set_data_name(fit, data_expr))

  }

  # normalize every ordered beta response to [0, 1]

  resp_cols <- .response_columns(formula)

  if(use_brm_multiple) {

    norm <- lapply(data, .normalize_responses, cols=resp_cols,
                   true_bounds=true_bounds)
    data <- lapply(norm, function(n) n$data)
    bounds <- norm[[1]]$bounds

  } else {

    norm <- .normalize_responses(data, resp_cols, true_bounds=true_bounds)
    data <- norm$data
    bounds <- norm$bounds

  }

  # family and priors. For multivariate models, brms applies `family` only to
  # responses without a family of their own, so mixed families need no
  # special handling.

  family <- .ordbeta_family()

  if(!is.null(manual_prior)) {

    priors <- manual_prior

  } else {

    priors <- .build_ordbeta_priors(
      formula,
      data=if(use_brm_multiple) data[[1]] else data,
      family=family,
      coef_prior=c(coef_prior_mean, coef_prior_SD),
      intercept_prior=.fill_prior_pair(intercept_prior_mean, intercept_prior_SD,
                                       coef_prior_mean, coef_prior_SD),
      phi_prior=phi_prior,
      phi_coef_prior=c(phi_coef_prior_mean, phi_coef_prior_SD),
      phi_intercept_prior=.fill_prior_pair(phi_intercept_prior_mean,
                                           phi_intercept_prior_SD,
                                           phi_coef_prior_mean,
                                           phi_coef_prior_SD),
      dirichlet_prior_num=dirichlet_prior)

    if(!is.null(extra_prior)) {

      priors <- .override_priors(priors, extra_prior)

    }

  }

# Fit model ---------------------------------------------------------------

  if(return_stancode) {

    fit_func <- make_stancode

  } else if(use_brm_multiple) {

    fit_func <- brm_multiple

  } else {

    fit_func <- brm

  }

  out_obj <- fit_func(formula=formula, data=data,
                      family=family,
                      stanvars=.ordbeta_stanvars(),
                      prior=priors,
                      init=init,
                      ...)

  # just return code

  if(return_stancode) return(out_obj)

  mv <- inherits(formula, "mvbrmsformula")

  # brm_multiple(combine = FALSE) returns one fit per dataset, each normalized
  # with its own bounds
  if(use_brm_multiple && !brms::is.brmsfit(out_obj)) {
    return(Map(.add_ordbeta_bounds, out_obj, lapply(norm, function(n) n$bounds),
               MoreArgs=list(mv=mv)))
  }

  fit <- .add_ordbeta_bounds(out_obj, bounds, mv)

  if(use_brm_multiple) fit else .set_data_name(fit, data_expr)

}

#' Fit a composition model (family "ordered_dirichlet" or "zadr")
#'
#' Called by ordbetareg() with its arguments already resolved.
#' @noRd
.fit_composition <- function(formula, data, family, use_brm_multiple,
                             true_bounds, coef_prior, intercept_prior,
                             phi_prior, phi_coef_prior, phi_intercept_prior,
                             pattern_alpha, default_pattern_alpha=FALSE,
                             extra_prior, manual_prior, init,
                             return_stancode, ...) {

  if(!exists("is_simplex", envir=asNamespace("brms"), inherits=FALSE)) {
    stop("Composition models need a version of brms with simplex responses ",
         "(2.17.0 or later).", call.=FALSE)
  }

  if(inherits(formula, "mvbrmsformula")) {
    stop("Composition models cannot be part of a multivariate model.",
         call.=FALSE)
  }

  if(isTRUE(attr(formula$formula, "nl"))) {
    stop("Composition models do not support non-linear formulas.", call.=FALSE)
  }

  if(!is.null(true_bounds)) {
    warning("`true_bounds` is ignored for composition models: the shares ",
            "already lie between 0 and 1.", call.=FALSE)
  }

  datasets <- if(use_brm_multiple) data else list(data)
  cats <- lapply(datasets, function(d) {
    .check_composition(.composition_response(formula, d), family)
  })
  if(length(unique(cats)) > 1) {
    stop("Every imputed dataset must have the same composition categories.",
         call.=FALSE)
  }
  cats <- cats[[1]]
  K <- length(cats)

  if(family == "zadr") {
    B <- 2^K - 1
    if(!is.numeric(pattern_alpha) || any(pattern_alpha <= 0) ||
       !length(pattern_alpha) %in% c(1, B)) {
      stop("For family = \"zadr\", `dirichlet_prior` is the concentration of ",
           "the Dirichlet prior on the ", B, " pattern probabilities: one ",
           "positive number, or ", B, " of them.", call.=FALSE)
    }
    if(default_pattern_alpha && K > 3) {
      warning("With family = \"zadr\" and ", K, " categories, the default ",
              "`dirichlet_prior = 1` adds one imaginary observation to each ",
              "of the ", B, " patterns of zeros: ", B, " in all, against ",
              nrow(datasets[[1]]), " rows of data. This prior expects most ",
              "patterns to occur and pulls each category's rate of zeros ",
              "toward one half. If a few patterns dominate, try a smaller ",
              "value such as 0.1 and compare the fits with loo(). Set ",
              "`dirichlet_prior` to silence this warning.", call.=FALSE)
    }
  }

  fam <- .composition_family(family, K)

  if(family == "ordered_dirichlet" && identical(init, "0")) {
    # with every threshold at 0 only the leading category can be present, so
    # an observation with two nonzero shares would have probability 0; start
    # the thresholds at 1 instead (the other parameters start at random)
    chains <- list(...)$chains
    if(is.null(chains)) chains <- 4
    init <- replicate(max(chains, 1),
                      as.list(stats::setNames(rep(1, K), .od_cut_names(K))),
                      simplify=FALSE)
  }

  if(!is.null(manual_prior)) {

    priors <- manual_prior

  } else {

    priors <- .build_composition_priors(
      formula, data=datasets[[1]], family=fam, family_name=family,
      coef_prior=coef_prior, intercept_prior=intercept_prior,
      phi_prior=phi_prior, phi_coef_prior=phi_coef_prior,
      phi_intercept_prior=phi_intercept_prior, pattern_alpha=pattern_alpha)

    if(!is.null(extra_prior)) {

      priors <- .override_priors(priors, extra_prior)

    }

  }

  fit_func <- if(return_stancode) {
    make_stancode
  } else if(use_brm_multiple) {
    brm_multiple
  } else {
    brm
  }

  out_obj <- fit_func(formula=formula, data=data, family=fam,
                      stanvars=.composition_stanvars(family, K),
                      prior=priors, init=init, ...)

  if(return_stancode) return(out_obj)

  mark <- function(fit) {
    class(fit) <- c(class(fit), "ordbetareg")
    fit
  }

  if(use_brm_multiple && !brms::is.brmsfit(out_obj)) {
    return(lapply(out_obj, mark))
  }

  mark(out_obj)

}

#' Record the name of the user's data in a fit
#'
#' ordbetareg() passes its own argument to brm() as `data = data`, so brms
#' would record the name "data" for every fit: summary() would print
#' "Data: data", and packages that look the data up by name, such as insight
#' and marginaleffects, would find the wrong object (usually utils::data()) and
#' fall back to the model frame with a warning. This records what the user
#' passed instead, the way brm() does. Fits from brm_multiple() are left alone:
#' their data are a list of data frames, which those packages cannot use.
#' @param data_expr The unevaluated `data` argument of ordbetareg().
#' @noRd
.set_data_name <- function(fit, data_expr) {

  if(brms::is.brmsfit(fit)) {
    attr(fit$data, "data_name") <- substr(paste(deparse(data_expr), collapse=""),
                                          1, 50)
  }

  fit

}

#' Mark a fit as an ordbetareg model and store the bounds of its responses
#'
#' The bounds reverse the normalization to 0-1: scalars for one response,
#' lists named by brms response name for multivariate models.
#' @noRd
.add_ordbeta_bounds <- function(fit, bounds, mv) {

  class(fit) <- c(class(fit), "ordbetareg")

  if(mv) {
    fit$upper_bound <- lapply(bounds, function(b) b$upper)
    fit$lower_bound <- lapply(bounds, function(b) b$lower)
  } else {
    fit$upper_bound <- bounds[[1]]$upper
    fit$lower_bound <- bounds[[1]]$lower
  }

  fit

}

#' Add user priors, replacing any package default for the same parameter
#' @noRd
.override_priors <- function(priors, extra_prior) {
  key <- function(p) paste(p$class, p$coef, p$group, p$resp, p$dpar, p$nlpar,
                           sep = "\r")
  keep <- !(key(priors) %in% key(extra_prior))
  if(!any(keep)) return(extra_prior)
  priors[keep, ] + extra_prior
}

# extract special information of families
# @param x object from which to extract
# @param y name of the component to extract
family_info <- function(x, y, ...) {
  UseMethod("family_info")
}

family_info.default <- function(x, y, ...) {
  x <- as.character(x)
  ulapply(x, .family_info, y = y, ...)
}

.family_info <- function(x, y, ...) {
  x <- as_one_character(x)
  y <- as_one_character(y)
  if (y == "family") {
    return(x)
  }
  if (!nzchar(x)) {
    return(NULL)
  }
  info <- get(paste0(".family_", x))()
  if (y == "link") {
    out <- info$links[1]  # default link
  } else {
    info$links <- NULL
    out <- info[[y]]
  }
  out
}

family_info.NULL <- function(x, y, ...) {
  NULL
}

family_info.list <- function(x, y, ...) {
  ulapply(x, family_info, y = y, ...)
}

family_info.family <- function(x, y, ...) {
  family_info(x$family, y = y, ...)
}

family_info.brmsfamily <- function(x, y, ...) {
  y <- as_one_character(y)
  out <- x[[y]]
  if (is.null(out)) {
    # required for models fitted with brms 2.2 or earlier
    out <- family_info(x$family, y = y, ...)
  }
  out
}

family_info.mixfamily <- function(x, y, ...) {
  out <- lapply(x$mix, family_info, y = y, ...)
  combine_family_info(out, y = y)
}

family_info.brmsformula <- function(x, y, ...) {
  family_info(x$family, y = y, ...)
}

family_info.mvbrmsformula <- function(x, y, ...) {
  out <- lapply(x$forms, family_info, y = y, ...)
  combine_family_info(out, y = y)
}

family_info.brmsterms <- function(x, y, ...) {
  family_info(x$family, y = y, ...)
}

family_info.mvbrmsterms <- function(x, y, ...) {
  out <- lapply(x$terms, family_info, y = y, ...)
  combine_family_info(out, y = y)
}

family_info.btl <- function(x, y, ...) {
  family_info(x$family, y = y, ...)
}

family_info.btnl <- function(x, y, ...) {
  family_info(x$family, y = y, ...)
}

family_info.brmsfit <- function(x, y, ...) {
  family_info(x$formula, y = y, ...)
}


#' Helper function to add 0 + Intercept to function call
#' @importFrom stats as.formula dbeta plogis qlogis quantile rbeta rnorm runif update var
#' @noRd
.update2.formula <- function (old, new, ...)
{

  # treat it like a string, break it apart on the formula sign

  string_form <- as.character(old)

  new_form <- paste0(string_form[2],string_form[1], new,
                     " + ",
                     string_form[3])

  as.formula(new_form)

}

# @importFrom faux rnorm_multi
# @param rho The correlation (between -1 and 1) of the predictors `k`.

#' Power Calculation via Simulation of the Ordered Beta Regression Model
#'
#' This function allows you to calculate power curves (or anything else)
#' via simulating the ordered beta regression model.
#'
#' This function implements the simulation found in Kubinec (2022). This
#' simulation allows you to vary the sample size, number & type of predictors,
#' values of the predictors (or treatment values), and the power to target.
#' The function returns a data frame
#' with one row per simulation draw and covariate `k`.
#' @param N The sample size for the simulation. Include a vector of integers
#'   to examine power/results for multiple sample sizes.
#' @param k The number of covariates/predictors.
#' @param iter The number of simulations to run. For power calculation,
#'   should be at least 500 (yes, this will take some time).
#' @param cores The number of cores to use to parallelize the simulation.
#' @param phi Value of the dispersion parameter in the beta distribution.
#' @param cutpoints Value of the two cutpoints for the ordered model.
#'   By default are the values -1 and +1 (these are interpreted in the
#'   logit scale and so should not be too large). The farther apart,
#'   the fewer degenerate (0 or 1) responses there will be in the distribution.
#' @param beta_coef If not null, a vector of length `k` of the true
#'   predictor coefficients/treatment values to use for the simulation.
#'   Otherwise, coefficients are drawn from a random uniform distribution
#'   from -1 to 1 for each predictor.
#' @param beta_type Can be either `continuous` or `binary`. Use the latter
#'   for conventional treatments with two values.
#' @param treat_assign If `beta_type` is set to `binary`,
#'   you can use this parameter to set the proportion
#'   of `N` assigned to treatment. By default,
#'   the parameter is set to 0.5 for
#'   equal/balanced treatment control groups.
#' @param return_data Whether to return the simulated dqta as a list
#'   in the `data` column of the returned data frame.
#' @param seed The seed to use to make the results reproducible. Set
#'   automatically to a date-time stamp.
#' @param ... Any other arguments are passed on to the [brms::brm] function
#'   to control modeling options.
#' @return a tibble data frame with columns of simulated and estimated values and
#'   rows for each simulation iteration X coefficient combination. I.e.,
#'   if there are five predictors, and 1,000 iterations, the resulting data frame
#'   will have 1,000 rows. If there are multiple values for `N`,
#'   then each value
#'   of `N` will have its own set of iterations, making the final size of the
#'   data a multiple of the number of sample sizes to iterate over. The
#'   data frame will have the following columns:
#'   1.
#' @examples
#' # This function takes a while to run as it has
#' # to fit an ordered beta regression to each
#' # draw. The package comes with a saved
#' # simulation dataset you can inspect to see what the
#' # result looks like
#'
#' data("sim_data")
#'
#' library(dplyr)
#'
#' # will take a while to run this
#' \donttest{
#'
#'   if(.Platform$OS.type!="windows") {
#'
#'     sim_data <- sim_ordbeta(N=c(250,750),
#'     k=1,
#'     beta_coef = .5,
#'     iter=5,cores=2,
#'     beta_type="binary",
#'     treat_assign=0.3)
#'
#'     }
#'
#' }
#'
#' # to get the power values by N, simply summarize/group
#' # by N with functions from the R package dplyr
#'
#' sim_data %>%
#'   group_by(N) %>%
#'   summarize(mean_power=mean(power))
#'
#'
#' @importFrom dplyr bind_rows mutate tibble slice as_tibble arrange group_by pull summarize %>% bind_cols lag
#' @importFrom tidyr unchop
#' @importFrom brms posterior_epred
#' @importFrom stats median
#' @export
sim_ordbeta <- function(N=1000,k=5,
                        iter=1000,
                        cores=1,
                        #rho=.5,
                        phi=1,
                        cutpoints=c(-1,1),
                        beta_coef=NULL,
                        beta_type='continuous',
                        treat_assign=0.5,
                        return_data=FALSE,
                        seed=as.numeric(Sys.time()),
                        ...) {

  # silly R package things

  marg_eff <- marg_eff_est <- high_marg <- low_marg <- high <- low <- x_col <- sum_stat <-  NULL

  set.seed(seed)

  if(is.null(beta_coef)) {

    beta_coef <- runif(k, min=-1, max=1)

  }

  if(length(beta_coef) != k) {

    stop("If passing in fixed beta_coef, please pass a vector of length k.")

  }

  simul_data <- lapply(1:length(N), function(n) {

    tibble(N=rep(N[n],iter),
           k=k,
           #rho=rho,
           phi=phi,
           cutpoints1=cutpoints[1],
           cutpoints2=cutpoints[2],
           X_beta=list(beta_coef))


  }) %>% bind_rows


  message(paste0("Iterating for ", nrow(simul_data), " simulations."))

  # marginal effects calc

  eps <- 1e-7

  setstep <- function(x) {
    x + (max(abs(x), 1, na.rm = TRUE) * sqrt(eps)) - x
  }

  # fit a template model

  message("Compiling model for re-use.")

  X_temp <- matrix(rep(1, k), ncol=k)
  colnames(X_temp) <- paste0(rep("Var",k),1:k)
  X_temp <- as_tibble(X_temp)
  X_temp$outcome <- .5

  template_mod <- ordbetareg(formula = as.formula(paste0("outcome ~ ",
                                                         paste0(rep("Var",k),1:k,
                                                                collapse=" + "))),
                             data=X_temp,
                             chains=0,cores=1,iter=100,
                             seed=seed,
                             silent=0,refresh=0,...)


  all_simul_data <- parallel::mclapply(1:nrow(simul_data), function(i) {

    this_data <- slice(simul_data,i)

    # Draw from ordered beta regression ---------------------------------------

    N <- this_data$N

    X_beta <- this_data$X_beta[[1]]

    # need to create X

    if(k>1) {
      # remove while it is off CRAN
      #X <- rnorm_multi(n=N,vars=this_data$k,r=this_data$rho,as.matrix=T)
      X <- matrix(rnorm(n=N*k),ncol=k)
    } else {

      X <- matrix(rnorm(n=N),ncol=1)

    }


    # convert to binary sampling if binary requested

    if(beta_type=="binary") {

      treat_val <- quantile(c(X),prob=treat_assign)

      X <- apply(X, c(1,2), function(i) {

        as.numeric(i<treat_val)

      })

    }


    eta <- X%*%matrix(X_beta)

    # ancillary parameter of beta distribution
    phi <- this_data$phi

    # predictor for ordered model
    mu1 <- eta[,1]
    # predictor for beta regression
    mu2 <- eta[,1]

    cutpoints <- c(this_data$cutpoints1,this_data$cutpoints2)

    # probabilities for three possible categories (0, proportion, 1)
    low <- 1-plogis(mu2 - cutpoints[1])
    middle <- plogis(mu2-cutpoints[1]) - plogis(mu2-cutpoints[2])
    high <- plogis(mu2 - cutpoints[2])

    # we'll assume the same eta was used to generate outcomes

    out_beta <- rbeta(N,plogis(mu1) * phi, (1 - plogis(mu1)) * phi)

    message(paste0("Now on iteration ",i))

    # now determine which one we get for each observation
    outcomes <- sapply(1:N, function(i) {
      sample(1:3,size=1,prob=c(low[i],middle[i],high[i]))
    })

    # now combine binary (0/1) with proportion (beta)

    final_out <- sapply(1:length(outcomes),function(i) {
      if(outcomes[i]==1) {
        return(0)
      } else if(outcomes[i]==2) {
        return(out_beta[i])
      } else {
        return(1)
      }
    })

    # check for floating point errors

    final_out <- ifelse(final_out>(1 - 1e-10) & final_out<1,final_out - 1e-10,
                        final_out)

    final_out <- ifelse(final_out<(0 + 1e-10) & final_out>0,final_out + 1e-10,
                        final_out)

    # calculate "true" marginal effects

    # loop over k

    X_low <- X
    X_high <- X

    marg_eff <- sapply(1:this_data$k, function(tk)  {

      X_low[,tk] <- X[,tk] - setstep(X[,tk])
      X_high[,tk] <- X[,tk] + setstep(X[,tk])

      y0 <- .predict_ordbeta(cutpoints=cutpoints,
                             X=X_low,
                             X_beta=X_beta)

      y1 <- .predict_ordbeta(cutpoints=cutpoints,
                             X=X_high,
                             X_beta=X_beta)

      mean((y1-y0)/(X_high[,tk]-X_low[,tk]))


    })




    # Fit models --------------------------------------------------------------

    # now fit ordinal beta

    # fit all models

    X_brms <- X
    colnames(X_brms) <- paste0(rep("Var",ncol(X)),1:ncol(X))
    X_brms <- as_tibble(X_brms)
    X_brms <- mutate(X_brms, outcome=final_out)

    # we only need to update this once at a time

    fit_model <- update(template_mod,
                        chains=1,iter=1000,
                        newdata=X_brms,recompile=F,
                        refresh=0)

    if('try-error' %in% class(fit_model)) {

      message(paste0("Estimation failed for row ",i,"\n"))

      this_data$status <- "estimation_failure"

      return(this_data)

    }

    yrep_ord <- try(posterior_epred(fit_model,draws=100))

    if('try-error' %in% class(yrep_ord)) {

      message(paste0("Posterior prediction failed for row ",i,"\n"))

      this_data$status <- "posterior_prediction_failure"

      return(this_data)

    }

    this_data$status <- "success"


    # Calculate estimands -----------------------------------------------------

    # now return the full data frame

    X_beta_ord <- as.matrix(fit_model,variable=paste0("b_Var",1:this_data$k))

    # calculate rmse

    rmse_ord <- sqrt(mean(apply(yrep_ord,1,function(c) { (c - final_out)^2 })))

    # calculate marginal effects

    cutpoints_est <- as.matrix(fit_model, variable=c('cutzero','cutone'))

    margin_ord <- lapply(1:ncol(X), function(tk) {

      X_low[,tk] <- X[,tk] - setstep(X[,tk])
      X_high[,tk] <- X[,tk] + setstep(X[,tk])

      tibble(marg_eff=sapply(1:nrow(X_beta_ord), function(i) {
        y0 <- .predict_ordbeta(cutpoints=cutpoints_est[i,],
                               X=X_low,
                               X_beta=c(X_beta_ord[i,]))

        y1 <- .predict_ordbeta(cutpoints=cutpoints_est[i,],
                               X=X_high,
                               X_beta=c(X_beta_ord[i,]))

        marg_eff <- (y1-y0)/(X_high[,tk]-X_low[,tk])

        mean(marg_eff)
      }),
      x_col=tk)

    }) %>% bind_rows

    this_data$marg_eff <- list(marg_eff)

    # Combine estimates -------------------------------------------------------

    sum_marg <- function(d,func,...) {

      ret_vec <-  arrange(d,x_col) %>%
        group_by(x_col) %>%
        summarize(sum_stat=func(marg_eff,...)) %>%
        pull(sum_stat)

      list(ret_vec)

    }


    out_d <- bind_cols(this_data,
                       tibble(model="Ordinal Beta Regression",
                              med_est=list(apply(X_beta_ord,2,mean)),
                              high=list(apply(X_beta_ord,2,quantile,.95)),
                              low=list(apply(X_beta_ord,2,quantile,.05)),
                              var_calc=list(apply(X_beta_ord,2,var)),
                              rmse=rmse_ord,
                              marg_eff_est=sum_marg(margin_ord,mean),
                              high_marg=sum_marg(margin_ord,quantile,.95),
                              low_marg=sum_marg(margin_ord,quantile,.05),
                              var_marg=sum_marg(margin_ord,var)))


    if(return_data) {

      out_d$data <- list(X_brms)

    }

    return(out_d)

  },mc.cores=cores) %>%
    bind_rows %>%
    unchop(c("med_est","X_beta","marg_eff","high","low","var_calc",
             'marg_eff_est','high_marg','low_marg','var_marg'))


  all_simul_data %>%
    mutate(s_err=sign(marg_eff)!=sign(marg_eff_est),
           m_err=abs(marg_eff_est)/abs(marg_eff),
           coverage=ifelse(marg_eff>0,marg_eff<high_marg & marg_eff>low_marg,
                           marg_eff<high_marg & marg_eff>low_marg),
           power=as.numeric(ifelse(sign(marg_eff)==sign(high) & sign(marg_eff)==sign(low),
                                   1,
                                   0)),
           treat_assign=treat_assign,
           beta_type=beta_type,
           cutpoints=list(cutpoints),
           seed=seed)

}


#' Internal function for calculating predicting ordered beta for simulation
#' @noRd
.predict_ordbeta <- function(cutpoints=NULL,X=NULL,X_beta=NULL,
                             combined_out=T) {

  # we'll assume the same eta was used to generate outcomes
  eta <- X%*%matrix(X_beta)[,1]

  # probabilities for three possible categories (0, proportion, 1)
  low <- 1-plogis(eta - cutpoints[1])
  middle <- plogis(eta-cutpoints[1]) - plogis(eta-cutpoints[2])
  high <- plogis(eta - cutpoints[2])

  # check for whether combined outcome or single outcome

  if(combined_out) {
    low*0 + middle*plogis(eta) + high*1
  } else {
    list(pr_zero=low,
         pr_proportion=middle,
         proportion_value=plogis(eta),
         pr_one=high)
  }

}

#' For use with the hacked brms epred function
#' @noRd
contains_draws <- function(x) {
  if (!(is.brmsfit(x) && length(x$fit@sim))) {
    stop2("The model does not contain posterior draws.")
  }
  invisible(TRUE)
}

#' @export
posterior_epred_ordbeta <- function(object,...) {
  UseMethod("posterior_epred_ordbeta")
}

get_predict.brmsfit <- function(model,
                                newdata = insight::get_data(model),
                                type = "response",
                                ...) {

  checkmate::assert_choice(type, choices = c("response", "link", "prediction", "average"))

  if (type == "link") {
    insight::check_if_installed("rstantools")
    draws <- rstantools::posterior_linpred(
      model,
      newdata = newdata,
      ...)
  } else if (type == "response") {
    insight::check_if_installed("rstantools")
    draws <- ordbetareg::posterior_epred_ordbeta(
      model,
      newdata = newdata,
      ...)
  } else if (type == "prediction") {
    insight::check_if_installed("rstantools")
    draws <- rstantools::posterior_predict(
      model,
      newdata = newdata,
      ...)
  } else if (type == "average") {
    insight::check_if_installed("brms")
    draws <- brms::pp_average(
      model,
      newdata = newdata,
      summary = FALSE,
      ...)
  }

  if ("rowid_internal" %in% colnames(newdata)) {
    idx <- newdata[["rowid_internal"]]
  } else if ("rowid" %in% colnames(newdata)) {
    idx <- newdata[["rowid"]]
  } else {
    idx <- seq_len(nrow(newdata))
  }

  # resp_subset sometimes causes dimension mismatch
  if (length(dim(draws)) == 2 && nrow(newdata) != ncol(draws)) {
    msg <- sprintf("Dimension mismatch: There are %s parameters in the posterior draws but %s observations in `newdata` (or the original dataset).",
                   ncol(draws), nrow(newdata))
    insight::format_error(msg)
  }


  # 1d outcome
  if (length(dim(draws)) == 2) {
    med <- collapse::dapply(draws, MARGIN = 2, FUN = collapse::fmedian)
    out <- data.frame(
      rowid = idx,
      group = "main_marginaleffect",
      estimate = med)

    # multi-dimensional outcome
  } else if (length(dim(draws)) == 3) {
    out <- apply(draws, c(2, 3), stats::median)
    levnames <- dimnames(draws)[[3]]
    if (is.null(levnames)) {
      colnames(out) <- seq_len(ncol(out))
    } else {
      colnames(out) <- levnames
    }
    out <- data.frame(
      rowid = rep(idx, times = ncol(out)),
      group = rep(colnames(out), each = nrow(out)),
      estimate = c(out))
    out$group <- group_to_factor(out$group, model)
  } else {
    stop("marginaleffects cannot extract posterior draws from this model. Please report this problem to the Bug tracker with a reporducible example: https://github.com/vincentarelbundock/marginaleffects/issues", call. = FALSE)
  }

  # group for multi-valued outcome
  if (length(dim(draws)) == 3) {
    draws <- lapply(1:dim(draws)[3], function(i) draws[, , i])
    draws <- do.call("cbind", draws)
  }
  attr(out, "posterior_draws") <- t(draws)

  return(out)
}

#' Calculate Probability of Response Components
#'
#' This function is an alternative to the `brms` default `posterior_epred`
#' to allow for predictions of
#' the probability of the bottom, top, or middle (i.e. continuous) parts
#' of the response. Useful when wanting to understand what the effect of a covariate
#' is on bottom or top values of the scale.
#'
#' To predict the top, bottom, or "middle" (i.e. continuous) components of the
#' response, set the `component` argument to "top", "bottom" or "continuous". By
#' default, `component` is set to "all", which will replicate behavior of the
#' default `posterior_epred` function.
#'
#' All other arguments besides `component` are the same as the
#' standard generic `posterior_predict`.
#' For more information on the relevant arguments for `posterior_epred`,
#' see [brms::posterior_epred].
#'
#' @param object An ordbetareg/brms object
#' @param component The type of response component, i.e., the probability
#' of the bottom end of the scale, the top end, or the middle (i.e.)
#' continuous values.
#' @param newdata see [brms::posterior_epred]
#' @param re_formula see [brms::posterior_epred]
#' @param re.form see [brms::posterior_epred]
#' @param resp see [brms::posterior_epred]
#' @param dpar see [brms::posterior_epred]
#' @param nlpar see [brms::posterior_epred]
#' @param ndraws see [brms::posterior_epred]
#' @param draw_ids see [brms::posterior_epred]
#' @param sort see [brms::posterior_epred]
#' @param ... see [brms::posterior_epred]
#'
#' @return An S x N matrix where S is the number of posterior draws
#' and N is the number of observations.
#' @aliases posterior_epred_ordbeta
#' @method posterior_epred_ordbeta brmsfit
#' @importFrom abind abind
#' @examples
#'
#' data('ord_fit_mean')
#'
#' # use function to calculate probability of top end of scale
#'
#' pr_1s <- posterior_epred_ordbeta(ord_fit_mean,component="top")
#'
#' # use function to calculate probability of bottom end of scale
#'
#' pr_0s <- posterior_epred_ordbeta(ord_fit_mean,component="bottom")
#'
#' # use function to calculate probability of continuous /
#' # beta-distributed part of scale
#'
#' pr_beta <- posterior_epred_ordbeta(ord_fit_mean,component="continuous")
#'
#' @export
posterior_epred_ordbeta.brmsfit <- function(object, component="all",
                                            newdata = NULL, re_formula = NULL,
                                            re.form = NULL, resp = NULL, dpar = NULL,
                                            nlpar = NULL, ndraws = NULL, draw_ids = NULL,
                                            sort = FALSE, ...) {

  cl <- match.call()
  if ("re.form" %in% names(cl) && !missing(re.form)) {
    re_formula <- re.form
  }
  contains_draws(object)
  .stop_if_composition(object)
  object <- restructure(object)
  prep <- prepare_predictions(object, newdata = newdata, re_formula = re_formula,
                              resp = resp, ndraws = ndraws, draw_ids = draw_ids, check_response = FALSE,
                              ...)
  posterior_epred_ordbeta_prep(prep, dpar = dpar, nlpar = nlpar, sort = sort,
                  scale = "response", summary = FALSE,
                  component=component)



}

#' @noRd
as_one_logical <- function(x, allow_na = FALSE) {
  s <- substitute(x)
  x <- as.logical(x)
  if (length(x) != 1L || anyNA(x) && !allow_na) {
    s <- deparse0(s, max_char = 100L)
    stop2("Cannot coerce '", s, "' to a single logical value.")
  }
  x
}

# coerce 'x' to a single integer value
#' @noRd
as_one_integer <- function(x, allow_na = FALSE) {
  s <- substitute(x)
  x <- SW(as.integer(x))
  if (length(x) != 1L || anyNA(x) && !allow_na) {
    s <- deparse0(s, max_char = 100L)
    stop2("Cannot coerce '", s, "' to a single integer value.")
  }
  x
}

# coerce 'x' to a single numeric value
#' @noRd
as_one_numeric <- function(x, allow_na = FALSE) {
  s <- substitute(x)
  x <- SW(as.numeric(x))
  if (length(x) != 1L || anyNA(x) && !allow_na) {
    s <- deparse0(s, max_char = 100L)
    stop2("Cannot coerce '", s, "' to a single numeric value.")
  }
  x
}

# coerce 'x' to a single character string
#' @noRd
as_one_character <- function(x, allow_na = FALSE) {
  s <- substitute(x)
  x <- as.character(x)
  if (length(x) != 1L || anyNA(x) && !allow_na) {
    s <- deparse0(s, max_char = 100L)
    stop2("Cannot coerce '", s, "' to a single character value.")
  }
  x
}

# coerce 'x' to a single character variable name
#' @noRd
as_one_variable <- function(x, allow_na = TRUE) {
  x <- as_one_character(x)
  if (x == "NA" && allow_na) {
    return(x)
  }
  if (!nzchar(x) || !is_equal(x, all_vars(x))) {
    stop2("Cannot coerce '", x, "' to a single variable name.")
  }
  x
}

#' @noRd
stop2 <- function(...) {
  stop(..., call. = FALSE)
}

# reorder observations to be in the initial user-defined order
# currently only relevant for autocorrelation models
# @param eta 'ndraws' x 'nobs' matrix or array
# @param old_order optional vector to retrieve the initial data order
# @param sort keep the new order as defined by the time-series?
# @return the 'eta' matrix with possibly reordered columns
#' @noRd
reorder_obs <- function(eta, old_order = NULL, sort = FALSE) {
  stopifnot(length(dim(eta)) %in% c(2L, 3L))
  if (!length(old_order) || sort) {
    return(eta)
  }
  stopifnot(length(old_order) == NCOL(eta))
  p(eta, old_order, row = FALSE)
}

posterior_epred_ordbeta_prep <- function(object, dpar, nlpar, sort,
                                     scale = "response", incl_thres = NULL,
                                     summary = FALSE, robust = FALSE,
                                     component=NULL,
                                     probs = c(0.025, 0.975), ...) {

  summary <- as_one_logical(summary)
  dpars <- names(object$dpars)
  nlpars <- names(object$nlpars)
  if (length(dpar)) {
    # predict a distributional parameter
    dpar <- as_one_character(dpar)
    if (!dpar %in% dpars) {
      stop2("Invalid argument 'dpar'. Valid distributional ",
            "parameters are: ", collapse_comma(dpars))
    }
    if (length(nlpar)) {
      stop2("Cannot use 'dpar' and 'nlpar' at the same time.")
    }
    predicted <- is.bprepl(object$dpars[[dpar]]) ||
      is.bprepnl(object$dpars[[dpar]])
    if (predicted) {
      # parameter varies across observations
      if (scale == "linear") {
        object$dpars[[dpar]]$family$link <- "identity"
      }
      if (is_ordinal(object$family)) {
        object$dpars[[dpar]]$cs <- NULL
        object$family <- object$dpars[[dpar]]$family <-
          .dpar_family(link = object$dpars[[dpar]]$family$link)
      }
      if (dpar_class(dpar) == "theta" && scale == "response") {
        ap_id <- as.numeric(dpar_id(dpar))
        out <- get_theta(object)[, , ap_id, drop = FALSE]
        dim(out) <- dim(out)[c(1, 2)]
      } else {
        out <- brms::get_dpar(object, dpar = dpar, inv_link = TRUE)
      }
    } else {
      # parameter is constant across observations
      out <- object$dpars[[dpar]]
      out <- matrix(out, nrow = object$ndraws, ncol = object$nobs)
    }
  } else if (length(nlpar)) {
    # predict a non-linear parameter
    nlpar <- as_one_character(nlpar)
    if (!nlpar %in% nlpars) {
      stop2("Invalid argument 'nlpar'. Valid non-linear ",
            "parameters are: ", collapse_comma(nlpars))
    }
    out <- get_nlpar(object, nlpar = nlpar)
  } else {
    # no dpar or nlpar specified
    incl_thres <- as_one_logical(incl_thres %||% FALSE)
    incl_thres <- incl_thres && is_ordinal(object$family) && scale == "linear"
    if (incl_thres) {
      # extract linear predictor array with thresholds etc. included
      if (is.mixfamily(object$family)) {
        stop2("'incl_thres' is not supported for mixture models.")
      }
      object$family$link <- "identity"
    }
    if (scale == "response" || incl_thres) {
      # predict the mean of the response distribution
      for (nlp in nlpars) {
        object$nlpars[[nlp]] <- get_nlpar(object, nlpar = nlp)
      }
      for (dp in dpars) {
        object$dpars[[dp]] <- brms::get_dpar(object, dpar = dp)
      }
      if (is_trunc(object)) {
        out <- posterior_epred_trunc(object)
      } else {

        # use custom function for end points of scale
        out <- .ordbeta_epred(object, component = component)
      }
    } else {
      # return results on the linear scale
      # extract all 'mu' parameters
      if (conv_cats_dpars(object$family)) {
        out <- dpars[grepl("^mu", dpars)]
      } else {
        out <- dpars[dpar_class(dpars) %in% "mu"]
      }
      if (length(out) == 1L) {
        out <- brms::get_dpar(object, dpar = out, inv_link = FALSE)
      } else {
        # multiple mu parameters in categorical or mixture models
        out <- lapply(out, get_dpar, prep = object, inv_link = FALSE)
        out <- abind::abind(out, along = 3)
      }
    }
  }
  if (is.null(dim(out))) {
    out <- as.matrix(out)
  }
  colnames(out) <- NULL
  out <- reorder_obs(out, object$old_order, sort = sort)
  if (scale == "response" && is_polytomous(object$family) &&
      length(dim(out)) == 3L && dim(out)[3] == length(object$cats)) {
    # for ordinal models with varying thresholds, dim[3] may not match cats
    dimnames(out)[[3]] <- object$cats
  }
  if (summary) {
    # only for compatibility with the 'fitted' method
    out <- brms::posterior_summary(out, probs = probs, robust = robust)
    if (is_polytomous(object$family) && length(dim(out)) == 3L) {
      if (scale == "linear") {
        dimnames(out)[[3]] <- paste0("eta", seq_dim(out, 3))
      } else {
        dimnames(out)[[3]] <- paste0("P(Y = ", dimnames(out)[[3]], ")")
      }
    }
  }
  out
}

#' @noRd
is.brmsprep <- function(x) {
inherits(x, "brmsprep")
}

is_categorical <- function(family) {
  "categorical" %in% family_info(family, "specials")
}

is_ordinal <- function(family) {
  "ordinal" %in% family_info(family, "specials")
}

is_multinomial <- function(family) {
  "multinomial" %in% family_info(family, "specials")
}

is_logistic_normal <- function(family) {
  "logistic_normal" %in% family_info(family, "specials")
}

is_simplex <- function(family) {
  "simplex" %in% family_info(family, "specials")
}

is_polytomous <- function(family) {
  is_categorical(family) || is_ordinal(family) ||
    is_multinomial(family) || is_simplex(family)
}

#' @noRd
is_trunc <- function(prep) {
  stopifnot(is.brmsprep(prep))
  any(prep$data[["lb"]] > -Inf) || any(prep$data[["ub"]] < Inf)
}

# get the mixing proportions of mixture models
#' @noRd
get_theta <- function(prep, i = NULL) {
  stopifnot(is.brmsprep(prep))
  if ("theta" %in% names(prep$dpars)) {
    # theta was not predicted; no need to call get_dpar
    theta <- prep$dpars$theta
  } else {
    # theta was predicted; apply softmax
    mix_family <- prep$family
    families <- family_names(mix_family)
    theta <- vector("list", length(families))
    for (j in seq_along(families)) {
      prep$family <- mix_family$mix[[j]]
      theta[[j]] <- as.matrix(get_dpar(prep, paste0("theta", j), i = i))
    }
    theta <- abind(theta, along = 3)
    for (n in seq_len(dim(theta)[2])) {
      theta[, n, ] <- softmax(slice(theta, 2, n))
    }
    if (length(i) == 1L) {
      dim(theta) <- dim(theta)[c(1, 3)]
    }
  }
  theta
}



