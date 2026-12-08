# ordbetareg V1.0.1

Primarily fixing some display bugs with the vignettes

# ordbetareg V1.0

## Breaking changes

- Centered intercepts (the `brms` default) now get an explicit
  `student_t(3, 0, 2.5)` prior on the logit scale when `intercept_prior_mean`
  and `intercept_prior_SD` are not set. Previously they got the `brms` default,
  whose location was the median of the response on the [0, 1] scale rather than
  the logit scale. Models with default priors will give slightly different
  results. A non-centered intercept (`center = FALSE` or `0 + Intercept`) is a
  coefficient in `brms` and keeps the coefficient prior, as before. The same default is now set
  explicitly for the intercept of a modeled `phi` (unchanged from the `brms`
  default).
- `phi_reg` is deprecated and ignored, with a message. Priors are now matched
  to the parameters the formula creates, so there is no need to say whether
  `phi` is modeled. A mistyped value used to drop priors silently.

## Bug fixes

- `posterior_predict()` and `pp_check_ordbeta()` failed with brms 2.23
  (`argument "draws" is missing`) (#36). Fitted models carry their own copy of
  the post-processing code, and brms 2.24 can run the copy in models fit with
  earlier versions again, but that copy lacks later fixes and features. The
  new `refresh_ordbeta()` updates it, and `pp_check_ordbeta()` and the
  calibration checks do so automatically. The bundled example models have
  been updated.
- Fitted models recorded the name of their data as `data`, the name of
  `ordbetareg()`'s own argument, instead of the name of the data passed to it.
  `summary()` printed `Data: data`, and `marginaleffects` (through `insight`)
  looked up an object called `data` (usually the function `utils::data()`)
  and fell back to the model frame with a warning. Models fit with earlier
  versions keep the old name; pass their data to
  `marginaleffects::set_modeldata()`.
- Intercept-only models such as `y ~ 1 + (1 | group)` failed with a prior
  error (#21).
- Setting only one of `intercept_prior_mean` / `intercept_prior_SD` (or the
  `phi_` versions) produced invalid Stan code (`normal(10, NA)`). The other
  half now comes from the coefficient prior (#32).
- `phi_intercept_prior_*` failed with `argument is of length zero` unless
  `center =` was passed to `bf()` (#25). `intercept_prior_*` now also works
  with `0 + Intercept` in the formula.
- `coef_prior_mean` / `coef_prior_SD` were silently ignored with
  `phi_reg = "intercepts"` (#35).
- Multivariate models (#18):
  - responses after the second got no priors on their coefficients or
    cutpoints;
  - models mixing ordered beta with another family failed unless `dplyr` was
    attached, and dropped any `phi ~` formula on the ordered beta response;
  - a plain `mvbind(y1, y2) ~ x` formula only normalized the first response;
  - `pp_check_ordbeta(dv = )` now accepts either the data column name or the
    `brms` response name, which differ when the column name contains `_` or
    `.`.
- `pp_check_ordbeta()` failed without the `transformr` package installed,
  failed with `type = "continuous"`, and ignored its `cores` argument.
- With `use_brm_multiple = TRUE` and `combine = FALSE`, the list of fits came
  back with the bounds added as extra list elements, so no fit had its bounds
  or the `ordbetareg` class. Each fit now gets both, using the bounds of its
  own dataset.
- Corrected the `posterior_epred_ordbeta()` examples and the `dordbeta()`
  argument documentation.

## New features

- Two models for compositions with zeros (shares that sum to one, any of
  which can be exactly zero), chosen with the new `family` argument of
  `ordbetareg()` and a response such as `cbind(y1, y2, y3) ~ x`:
  `family = "ordered_dirichlet"`, the ordered Dirichlet, in which each
  category has a latent utility with a Gumbel error, the linear predictor
  that sets a category's mean share also sets its chance of being zero, and
  a category is zero when its utility trails the best of the others by more
  than its threshold (`cutA`, `cutB`, ...; with two categories it is the
  ordered beta); and `family = "zadr"`, a Bayesian
  zero-adjusted Dirichlet
  (Tsagris and Stewart 2018), in which the pattern of zeros has fixed
  probabilities. `zadr_patterns()` returns those probabilities. In both, the
  first column is the reference category for the means, and there can be at
  most 26 categories (with a warning above 10 for the ordered Dirichlet and
  above 8 for the ZADR). Both support
  modeling `phi`, varying effects, `posterior_predict()`, `posterior_epred()`
  and `loo()`. The ZADR's prior on the pattern probabilities, set by
  `dirichlet_prior`, adds that many imaginary observations to each of the
  2^K - 1 patterns, so with more than 3 categories `ordbetareg()` warns when
  it is left at the default of 1. A new vignette, "Compositions with Zeros", fits both to two new
  datasets: `kelp_forest_cover` (the cover of algae and sessile invertebrates
  on kelp forest reefs, 2000-2025, from the Santa Barbara Coastal LTER) and
  `sim_zero_shift` (simulated compositions whose zeros change with a
  covariate). The vignette is precomputed, so building the package fits no
  models.
- `explore_ordered_dirichlet()` opens a Shiny app in which sliders set the
  ordered Dirichlet's linear predictors, thresholds and precision, and plots
  show the resulting distribution of each share, the probability of each
  pattern of zeros, the latent utilities and simulated compositions. It needs
  the `shiny` and `bslib` packages.
- `dorderedDir()`, `porderedDir()`, `qorderedDir()` and `rorderedDir()`: the
  density, the distribution and quantile functions of each share, and random
  generation for the ordered Dirichlet distribution. With two categories they
  agree with the ordered beta functions.
- `pordbeta()` and `qordbeta()`: the distribution and quantile functions of
  the ordered beta distribution (#33). The help pages of all four
  distribution functions now give the formulas.
- `ppc_ordbeta_calibration()`, `ppc_ordbeta_pav_residuals()` and
  `ppc_ordbeta_pit_ecdf()`: calibration-based posterior predictive checks
  following Säilynoja et al. (2025), each with an in-sample and a leave-one-out
  version (#34). Proposed and prototyped by Magnus Johansson (@pgmj). They need
  `bayesplot` (>= 1.16.0).
- `posterior_predict(fit, output = "pit")` and `output = "probability"` now
  work for ordered beta models.
- `true_bounds` can be a list named by response for multivariate models.
- A prior passed to `extra_prior` now replaces the package's prior for the
  same parameter instead of producing a duplicate-prior error.
- `loo` is now a direct dependency (it was already installed with `brms`).

# ordbetareg v0.8

- add `plot_heiss` function to examine how scale components change given levels of a factor
- add `prior_manual` option to allow for a complete over-ride of priors in the model 
(enables cutpoint modeling)
- add `posterior_epred_ordbeta` function to allow for predicting the different 
components of the scale (bottom, middle and top)
- update vignette with sections on power analysis and modeling cutpoints
- assorted bug fixes to multivariate/missing data modeling

# ordbetareg v0.7.3.1

- removed `transformr` from imports because of many dependencies
- fixed bug if the intercept was specified and centered due to `brms` code change
- fixed bug that prevented the `make_stancode` option from working. changed that option 
to `return_stancode`
- fixed `pp_check_ordbeta` for multivariate DVs

# ordbetareg v0.7.2

- `glmmTMB` no longer has standard errors from the `marginaleffects` package. Updated vignette to reflect this.

# ordbetareg v0.7.1

- Removed dependency on `faux` as `faux` was taken off CRAN. This also means the 
`sim_ordbeta` function cannot generate correlated covariates.
- Fixed a bug with the `transform` option to the `slopes` function in `marginaleffects`
in the vignette.
- `marginaleffects` now supports standard errors for ordered beta regression models
 in glmmTMB, so vignette was updated to reflect this.

# ordbetareg v0.7.0

- Allow intercepts to receive separate priors from main effects (permitting zero-ing out intercepts).
- Changed log-likelihood calculation to match `brms` documentation and permit point-wise 
`loo` calculation.
- Added animated density plots for continuous responses.
- Improved plot formatting and added theme and label options.
- Updated vignette to include information about `glmmTMB` as an alternative for estimation
and new plot functions.
- Added distribution `rordbeta` and `dordbeta` functions.
- Removed legacy `0 + Intercept` function code. Now accepts any kind of formula.

# ordbetareg v0.5.0

- Fixed bug disabling extra priors for phi regression/modeling.
- Added `pp_check_ordbetareg` function for accurate posterior predictive plots for discrete and continuous outcomes.
- Updated vignette and documentation.

# ordbetareg v0.3.0

- Fixed bugs relating to processing of bounded outcomes. 
- Allow for user-specific bounds to be set for normalization of outcome to 0/1 (issue #2).
- Enable multiple imputation and multivariate responses with `brms`.
- Fix documentation issues (issues #4 and #5).

# ordbetareg v0.2.1

- Added RNG code for the `induced_dirichlet` prior on cutpoints to allow for 
  the `sample_prior` option to work with `brm`, allowing for Bayes factors
  and other post-estimation tools with the `bridgesampling` package (issue #1).
- Fixed error in terms of correctly accounting for reverse transform of the
  ordered cutpoint vector.
- Made the `ldpf` function more stable by using logs instead of direct
  multiplication.
- Fixed typos in the vignette.

# ordbetareg v0.2

- Initial release.
