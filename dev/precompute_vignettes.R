# Knits vignettes/compositions.qmd.orig into vignettes/compositions.qmd, with
# its output and figures (vignettes/compositions-fig-*.png). The models in the
# vignette take several minutes to fit, so the package ships the knitted
# result, which the quarto vignette engine renders without running any R code.
#
# Run from the package root after changing the package or the .orig file:
#   Rscript dev/precompute_vignettes.R
# Set VIGNETTE_CACHE to a folder outside the package to keep knitr's cache of
# the model fits between runs (delete it before the final run).

# the development version of the package, installed into a temporary library;
# parallel workers load the package by name, so they need the library too
lib <- tempfile("lib")
dir.create(lib)
utils::install.packages(".", repos = NULL, type = "source", lib = lib,
                        INSTALL_opts = c("--no-docs", "--no-multiarch"),
                        quiet = TRUE)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

if (requireNamespace("cmdstanr", quietly = TRUE)) {
  options(brms.backend = "cmdstanr")
}

cache <- Sys.getenv("VIGNETTE_CACHE", file.path(tempdir(), "vignette-cache"))
knitr::opts_chunk$set(cache.path = file.path(normalizePath(cache, mustWork = FALSE), ""))

owd <- setwd("vignettes")
unlink(Sys.glob("compositions-fig-*"))
knitr::knit("compositions.qmd.orig", "compositions.qmd", envir = new.env(),
            quiet = TRUE)
setwd(owd)
