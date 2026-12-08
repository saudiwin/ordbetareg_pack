## Submission

This is a major update, from version 0.8 to 1.0. The main changes (details
in NEWS.md):

- Two new models for compositional data with zeros (shares that sum to one,
  any of which can be exactly zero), fit through 'brms': the ordered
  Dirichlet and a Bayesian zero-adjusted Dirichlet (ZADR). They come with
  distribution functions for the ordered Dirichlet (`dorderedDir()`,
  `porderedDir()`, `qorderedDir()` and `rorderedDir()`), two new datasets and
  a new vignette.
- `posterior_predict()` and `pp_check_ordbeta()` failed on ordered beta
  models with 'brms' 2.23; this is fixed. The tests pass with 'brms' 2.23.1
  and 2.24.0.
- New calibration-based posterior predictive checks, and `pordbeta()` and
  `qordbeta()`, the distribution and quantile functions of the ordered beta
  distribution.
- The default prior on centered intercepts has changed, so models with
  default priors give slightly different results. NEWS.md lists this as a
  breaking change.

Both vignettes are precomputed. The shipped `.qmd` files were knitted ahead of
time from sources in `vignettes/*.qmd.orig`, which `.Rbuildignore` excludes,
so building the vignettes runs no models and takes a few seconds.

## Test environments

- Local: macOS 26.7 (aarch64-apple-darwin23), R 4.6.1
- win-builder: Windows Server 2022 (x86_64-w64-mingw32), R 4.6.2

## R CMD check results

0 errors | 0 warnings | 1 note

```
Possibly misspelled words in DESCRIPTION:
  Tsagris (13:69)
  ZADR (11:130, 13:59, 14:63)
```

Both are spelled correctly: Tsagris is the surname of the first author of a cited
paper, and ZADR is the abbreviation of zero-adjusted Dirichlet regression,
which the Description defines.

## Reverse dependencies

Three CRAN packages depend on ordbetareg, and none needs changes:

- idealstan (Imports), which I also maintain, uses only `rordbeta()` and
  `dordbeta()`, whose arguments are unchanged. Its ordered beta simulation
  runs correctly with this version.
- bayestestR (Suggests) identifies ordbetareg models by the name of their
  custom 'brms' family, `ord_beta_reg`, which is unchanged.
- marginaleffects (Suggests) does not call ordbetareg in its code or tests.
