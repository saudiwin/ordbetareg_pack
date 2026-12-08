# Knits each vignette's source, vignettes/<name>.qmd.orig, into
# vignettes/<name>.qmd, with its output and figures (vignettes/<name>-fig-*.png).
# The package ships the knitted results, which the quarto vignette engine
# renders without running any R code: the models in "compositions" take several
# minutes to fit, and "package_introduction" uses packages that are only
# suggested (glmmTMB, DeclareDesign, mediation, ...), so building the package
# would otherwise need all of them.
#
# Run from the package root after changing the package or a .orig file:
#   Rscript dev/precompute_vignettes.R                        # every vignette
#   Rscript dev/precompute_vignettes.R package_introduction   # only this one
# Set VIGNETTE_CACHE to a folder outside the package to keep knitr's cache of
# the model fits between runs (delete it before the final run).

vignettes <- commandArgs(trailingOnly = TRUE)
if (length(vignettes) == 0) {
  vignettes <- sub("\\.qmd\\.orig$", "", dir("vignettes", "\\.qmd\\.orig$"))
}
stopifnot(file.exists(file.path("vignettes", paste0(vignettes, ".qmd.orig"))))

# the development version of the package, installed into a temporary library;
# parallel workers load the package by name, so they need the library too
lib <- tempfile("lib")
dir.create(lib)
utils::install.packages(".", repos = NULL, type = "source", lib = lib,
                        INSTALL_opts = c("--no-docs", "--no-multiarch"),
                        quiet = TRUE)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

cache <- normalizePath(Sys.getenv("VIGNETTE_CACHE",
                                  file.path(tempdir(), "vignette-cache")),
                       mustWork = FALSE)

# Runs in a fresh R session for each vignette, and evaluates the code in the
# global environment, as quarto does: marginaleffects finds a model's data by
# the name the fit records, starting from the environment of its formula, which
# for the example fits bundled in data/ is the global environment.
knit_vignette <- function(name, cache) {
  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    options(brms.backend = "cmdstanr")
  }
  knitr::opts_chunk$set(cache.path = file.path(cache, name, ""))
  # the knitted files become HTML; without this, knitr gives every figure
  # without a caption the caption "plot of chunk <label>"
  knitr::opts_knit$set(rmarkdown.pandoc.to = "html")

  setwd("vignettes")
  unlink(Sys.glob(paste0(name, "-fig-*")))
  out <- paste0(name, ".qmd")
  knitr::knit(paste0(out, ".orig"), out, envir = globalenv(), quiet = TRUE)

  # Knitr wraps HTML output, such as the tables from gt, in html_preserve
  # comments, which rmarkdown understands and quarto does not: quarto would
  # read the HTML as markdown. Put it in a raw HTML block instead.
  md <- readLines(out)
  md <- gsub("<!--html_preserve-->", "\n```{=html}\n", md, fixed = TRUE)
  md <- gsub("<!--/html_preserve-->", "\n```\n", md, fixed = TRUE)
  writeLines(md, out)
}

for (name in vignettes) {
  message("Knitting ", name)
  callr::r(knit_vignette, list(name, cache), libpath = .libPaths(),
           wd = getwd(), show = TRUE)
}
