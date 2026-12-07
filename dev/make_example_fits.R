# Refits the example models bundled in data/: ord_fit_mean, ord_fit_phi and
# fit_multivariate. They are the models in vignettes/package_introduction.qmd
# (run there only when run_model <- TRUE), fit to the same data with the same
# names, so keep the two in step. The names matter: a fit records the name of
# its data, and marginaleffects finds the data in the vignette by that name.
# This script adds seeds, so the fits can be reproduced.
#
# Run from the package root after changing the package or the models:
#   Rscript dev/make_example_fits.R

# the development version of the package, installed into a temporary library
lib <- tempfile("lib")
dir.create(lib)
utils::install.packages(".", repos = NULL, type = "source", lib = lib,
                        INSTALL_opts = c("--no-docs", "--no-multiarch"),
                        quiet = TRUE)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

library(ordbetareg)
library(dplyr)
library(brms)

# as in the vignette
niters <- 200
nwarmup <- 100

# the vignette's munge_data chunk
data("pew", package = "ordbetareg")

model_data <- select(pew,therm,age="F_AGECAT_FINAL",
                        sex="F_SEX_FINAL",
                        income="F_INCOME_FINAL",
                        ideology="F_IDEO_FINAL",
                        race="F_RACETHN_RECRUITMENT",
                        education="F_EDUCCAT2_FINAL",
                     region="F_CREGION_FINAL",
                        approval="POL1DT_W28",
                       born_again="F_BORN_FINAL",
                       relig="F_RELIG_FINAL",
                        news="NEWS_PLATFORMA_W28") %>%
    mutate_at(c("race","ideology","income","approval","sex","education","born_again","relig"), function(c) {
      factor(c, exclude=levels(c)[length(levels(c))])
    }) %>%
    mutate(education=ordered(education),
           income=ordered(income))

# the vignette's run_ordbetareg chunk
ord_fit_mean <- ordbetareg(formula=therm ~ mo(education)*mo(income) +
                             (1|region),
                           data=model_data,
                           control=list(adapt_delta=0.95),
                           cores=1,chains=1,iter=niters,warmup=nwarmup,
                           refresh=0, backend="rstan", seed=1)

# the vignette's run_brms_phi chunk
ord_fit_phi <- ordbetareg(bf(therm ~ 1,
                             phi ~ age + sex),
                          data=model_data,
                          cores=2,chains=2,iter=niters,warmup=nwarmup,
                          refresh=0, backend="rstan", seed=2)

# the vignette's mult_variate chunk, which simulates the data from the same
# seed, so that the vignette has the data this fit used
set.seed(628871)

X <- runif(n = 100,0,1)

Z <- rnorm(100, mean=3*X)

outcome <- rordbeta(n=100, mu = plogis(.4 * X + 1.5 * Z))

mv_data <- tibble(outcome=outcome, X=X, Z=Z)

mod1 <- bf(Z ~ X,family = gaussian)
mod2 <- bf(outcome ~ X + Z)

fit_multivariate <- ordbetareg(formula=mod1 + mod2 + set_rescor(FALSE),
                               data=mv_data,
                               cores=1,chains=1, iter=niters,warmup=nwarmup,
                               refresh=0, backend="rstan", seed=3)

stopifnot(attr(ord_fit_mean$data, "data_name") == "model_data",
          attr(ord_fit_phi$data, "data_name") == "model_data",
          attr(fit_multivariate$data, "data_name") == "mv_data")

save(ord_fit_mean, file = "data/ord_fit_mean.rda", compress = "xz")
save(ord_fit_phi, file = "data/ord_fit_phi.rda", compress = "xz")
save(fit_multivariate, file = "data/fit_multivariate.rda", compress = "xz")
