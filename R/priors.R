# Prior construction for ordbetareg().
#
# Priors are built for every response that uses the ordered beta family and
# then matched against the parameters the model actually has (from
# brms::get_prior()), so the formula alone determines which priors apply.

#' Default prior for intercepts (mu and phi) when none is given
#' @noRd
.default_intercept_prior <- "student_t(3, 0, 2.5)"

#' Fill a (mean, SD) pair where only one half was given
#'
#' `c(NULL, 10)` collapses to `10`, which used to produce `normal(10, NA)`.
#' @noRd
.fill_prior_pair <- function(mean, sd, default_mean, default_sd) {
  if (is.null(mean) && is.null(sd)) return(NULL)
  c(if (is.null(mean)) default_mean else mean,
    if (is.null(sd)) default_sd else sd)
}

#' Whether a family is the ordered beta family (or unset, before fitting)
#' @noRd
.is_ordbeta_family <- function(fam) {
  is.null(fam) ||
    (inherits(fam, "customfamily") && identical(fam$name, "ord_beta_reg"))
}

#' Sub-formulas that use the ordered beta family, named by brms response name
#'
#' Before fitting, ordered beta responses have no family of their own; after
#' fitting, brms has filled in the custom family. Both are matched, so this
#' works on formulas and on fitted models.
#' @noRd
.ordbeta_forms <- function(formula) {
  if (inherits(formula, "mvbrmsformula")) {
    Filter(function(f) .is_ordbeta_family(f$family), formula$forms)
  } else {
    list(formula)
  }
}

#' Combine a list of brmsprior objects (NULL entries dropped)
#' @noRd
.combine_priors <- function(priors) {
  priors <- Filter(Negate(is.null), priors)
  if (!length(priors)) return(NULL)
  Reduce(`+`, priors)
}

#' Build the priors for an ordered beta model
#'
#' Priors fall into two groups. Required priors are always kept: the induced
#' Dirichlet prior on the cutpoints and any intercept prior the user asked for
#' (so brms errors if the user asks for a prior on an intercept that does not
#' exist). Default priors are kept only if the model has that parameter:
#' coefficients on the mean, the dispersion `phi` (or its coefficients when
#' `phi` is modeled) and the default intercept priors.
#' @noRd
.build_ordbeta_priors <- function(formula, data, family,
                                  coef_prior, intercept_prior,
                                  phi_prior, phi_coef_prior, phi_intercept_prior,
                                  dirichlet_prior_num) {

  normal <- function(p) sprintf("normal(%s, %s)", p[1], p[2])
  alpha <- paste0("[", paste(dirichlet_prior_num, collapse = ","), "]'")

  forms <- .ordbeta_forms(formula)
  resps <- if (inherits(formula, "mvbrmsformula")) names(forms) else ""

  # the parameters this model has, used to place intercept priors and to drop
  # defaults for parameters that do not exist
  available <- as.data.frame(suppressMessages(
    brms::get_prior(formula, data = data, family = family)))

  required <- list()
  defaults <- list()

  for (k in seq_along(forms)) {

    r <- resps[k]
    sfx <- if (nzchar(r)) paste0("_", r) else ""
    cz <- paste0("cutzero", sfx)
    co <- paste0("cutone", sfx)

    required <- c(required, list(
      brms::set_prior(sprintf("induced_dirichlet(%s, 0, 1, %s, %s)", alpha, cz, co),
                      class = "cutzero", resp = r),
      brms::set_prior(sprintf("induced_dirichlet(%s, 0, 2, %s, %s)", alpha, cz, co),
                      class = "cutone", resp = r)))

    defaults <- c(defaults, list(
      brms::set_prior(normal(coef_prior), class = "b", resp = r),
      brms::set_prior(sprintf("exponential(%s)", phi_prior), class = "phi", resp = r),
      brms::set_prior(normal(phi_coef_prior), class = "b", dpar = "phi", resp = r),
      # phi sub-formulas stay centered even when center = FALSE is set on mu
      brms::set_prior(.default_intercept_prior, class = "Intercept",
                      dpar = "phi", resp = r)))

    # brms centers the design matrix itself, so the centered intercept is the
    # logit mean at the predictor means whatever the scale of the data, and
    # student_t(3, 0, 2.5) suits it. With center = FALSE or `0 + Intercept`
    # the intercept is the value at x = 0, which depends on how the predictors
    # are scaled: brms makes it a coefficient (class b, coef Intercept), so by
    # default it gets the coefficient prior, as in ordbetareg 0.8.
    mu_pars <- available[available$dpar == "" & available$resp == r, ]
    uncentered <- !any(mu_pars$class == "Intercept") &&
      any(mu_pars$class == "b" & mu_pars$coef == "Intercept")
    if (is.null(intercept_prior)) {
      defaults <- c(defaults, list(
        brms::set_prior(.default_intercept_prior, class = "Intercept", resp = r)))
    } else if (uncentered) {
      required <- c(required, list(
        brms::set_prior(normal(intercept_prior), class = "b",
                        coef = "Intercept", resp = r)))
    } else {
      required <- c(required, list(
        brms::set_prior(normal(intercept_prior), class = "Intercept", resp = r)))
    }

    if (!is.null(phi_intercept_prior)) {
      required <- c(required, list(
        brms::set_prior(normal(phi_intercept_prior), class = "Intercept",
                        dpar = "phi", resp = r)))
    }
  }

  required <- .combine_priors(required)
  defaults <- .combine_priors(defaults)

  # keep only the defaults whose parameter exists in this model
  key <- function(p) paste(p$class, p$coef, p$dpar, p$resp, sep = "\r")
  defaults <- defaults[key(defaults) %in% key(available), ]

  # a user's phi intercept prior replaces the default one
  if (!is.null(phi_intercept_prior)) {
    defaults <- defaults[!(defaults$class == "Intercept" & defaults$dpar == "phi"), ]
  }

  if (nrow(defaults) == 0) required else required + defaults
}

#' Default prior for the ordered Dirichlet thresholds. A threshold of 3 to 5
#' is common: a category whose mean share is a few percent and that is present
#' about half the time has a threshold near 3.
#' @noRd
.default_cut_prior <- "normal(0, 3)"

#' Build the priors for a composition model
#'
#' The same arguments as for the ordered beta model, applied to the mean
#' predictor of every category but the reference (`mu<cat>`) and to `phi`,
#' plus the family's own
#' parameters: `.default_cut_prior` on each ordered Dirichlet threshold and
#' `gamma(alpha_b, 1)` on each ZADR pattern weight, which makes the pattern
#' probabilities Dirichlet(alpha).
#' @noRd
.build_composition_priors <- function(formula, data, family, family_name,
                                      coef_prior, intercept_prior,
                                      phi_prior, phi_coef_prior,
                                      phi_intercept_prior, pattern_alpha) {

  normal <- function(p) sprintf("normal(%s, %s)", p[1], p[2])
  available <- as.data.frame(suppressMessages(
    brms::get_prior(formula, data = data, family = family)))
  mus <- unique(available$dpar[grepl("^mu", available$dpar)])

  required <- list()
  defaults <- list(
    brms::set_prior(sprintf("exponential(%s)", phi_prior), class = "phi"),
    brms::set_prior(normal(phi_coef_prior), class = "b", dpar = "phi"),
    brms::set_prior(.default_intercept_prior, class = "Intercept", dpar = "phi"))

  for (mu in mus) {
    pars <- available[available$dpar == mu, ]
    defaults <- c(defaults, list(
      brms::set_prior(normal(coef_prior), class = "b", dpar = mu),
      brms::set_prior(.default_intercept_prior, class = "Intercept", dpar = mu)))
    if (!is.null(intercept_prior)) {
      if (any(pars$class == "Intercept")) {
        required <- c(required, list(brms::set_prior(
          normal(intercept_prior), class = "Intercept", dpar = mu)))
      } else if (any(pars$class == "b" & pars$coef == "Intercept")) {
        required <- c(required, list(brms::set_prior(
          normal(intercept_prior), class = "b", coef = "Intercept", dpar = mu)))
      }
    }
  }

  if (family_name == "ordered_dirichlet") {
    cuts <- .od_cut_names(length(mus) + 1)
    defaults <- c(defaults, lapply(cuts, function(cl)
      brms::set_prior(.default_cut_prior, class = cl)))
  } else {
    weights <- .zadr_weight_names(length(mus) + 1)
    defaults <- c(defaults, Map(function(cl, a)
      brms::set_prior(sprintf("gamma(%s, 1)", a), class = cl),
      weights, rep_len(pattern_alpha, length(weights))))
  }

  if (!is.null(intercept_prior) && !length(required)) {
    stop("`intercept_prior_mean`/`intercept_prior_SD` were set, but the model ",
         "has no intercepts for the category means.", call. = FALSE)
  }

  required <- .combine_priors(required)
  defaults <- .combine_priors(defaults)
  key <- function(p) paste(p$class, p$coef, p$dpar, p$resp, sep = "\r")
  defaults <- defaults[key(defaults) %in% key(available), ]
  if (!is.null(intercept_prior)) {
    defaults <- defaults[!(defaults$class == "Intercept" & grepl("^mu", defaults$dpar)), ]
  }
  if (!is.null(phi_intercept_prior)) {
    defaults <- defaults[!(defaults$class == "Intercept" & defaults$dpar == "phi"), ]
    required <- .combine_priors(list(required, brms::set_prior(
      normal(phi_intercept_prior), class = "Intercept", dpar = "phi")))
  }

  if (is.null(required)) return(defaults)
  if (nrow(defaults) == 0) required else required + defaults
}
