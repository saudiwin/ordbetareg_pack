# Compares the ZADR with estimated pattern probabilities to its fixed form, in
# which each pattern of zeros has its observed frequency n_b / N as a fixed
# probability (the zero-adjusted Dirichlet of Tsagris and Stewart 2018), on
# the two examples in vignettes/compositions.qmd.orig, mainly by LOO.
#
# No new fits are needed. The ZADR's likelihood is the probability of the
# observation's pattern of zeros times the Dirichlet density of its nonzero
# shares. The two parts have separate parameters with independent priors, so
# their posteriors are independent: the shares part is the same however the
# pattern probabilities are handled. Each fit's log_lik() is split into the
# two parts; the shares part comes from the fit (by PSIS-LOO) and the pattern
# part is computed exactly. Its leave-one-out predictive probability is
#   (n_b - 1 + alpha) / (N - 1 + B alpha)   estimated, Dirichlet(alpha) prior
#   n_b / N                                 fixed, frequencies of all the data
#   (n_b - 1) / (N - 1)                     fixed, frequencies without obs i
# where n_b counts the observations with the pattern, i included, and B is the
# number of possible patterns.
#
# Uses the fits in the vignette's knitr cache: run dev/precompute_vignettes.R
# with VIGNETTE_CACHE set, then, from the package root,
#   VIGNETTE_CACHE=<same folder> Rscript dev/compare_fixed_zadr.R

pkgload::load_all(".", quiet = TRUE)   # the fits use the development version
suppressPackageStartupMessages(library(brms))

cache <- Sys.getenv("VIGNETTE_CACHE")
chunk <- function(label) {
  f <- Sys.glob(file.path(cache, paste0(label, "_*.rdb")))
  stopifnot(length(f) == 1)
  env <- new.env()
  lazyLoad(sub("\\.rdb$", "", f), envir = env)
  env
}

# helpers -------------------------------------------------------------------

cats_of <- function(fit) fit$formula$family$cats
pattern_ids <- function(fit, data = fit$data) {
  apply(as.matrix(data[cats_of(fit)]) > 0, 1, function(z) sum(2^(which(z) - 1)))
}

# each draw's log-likelihood, split into the pattern part and the shares part
split_ll <- function(fit, newdata = NULL) {
  ll <- log_lik(fit, newdata = newdata)
  ids <- pattern_ids(fit, if (is.null(newdata)) fit$data else newdata)
  pattern <- log(zadr_patterns(fit, summary = FALSE)[, ids, drop = FALSE])
  list(pattern = pattern, shares = ll - pattern)
}

# PSIS-LOO. An observation with a single nonzero share has a shares part of
# exactly zero in every draw, which PSIS cannot fit (it warns and flags a high
# k) but whose leave-one-out value is exactly zero; those are not counted as
# high k.
constant_cols <- function(ll) apply(ll, 2, function(l) diff(range(l)) < 1e-10)
r_eff_of <- function(ll, fit) {
  chain <- rep(seq_len(nchains(fit)), each = ndraws(fit) / nchains(fit))
  constant <- constant_cols(ll)
  r_eff <- rep(1, ncol(ll))
  r_eff[!constant] <- loo::relative_eff(
    exp(sweep(ll[, !constant, drop = FALSE], 2, apply(ll[, !constant, drop = FALSE], 2, max))),
    chain_id = chain)
  r_eff
}
psis <- function(ll, fit) {
  out <- suppressWarnings(loo::loo(ll, r_eff = r_eff_of(ll, fit)))
  out$constant <- constant_cols(ll)
  out
}
pointwise <- function(l) l$pointwise[, "elpd_loo"]
high_k <- function(l) sum(l$diagnostics$pareto_k > 0.7 & !l$constant)

# the Good-Turing estimate of the chance that a new observation shows a
# pattern not in the data (the share of observations whose pattern occurs
# once), next to the probability the estimated ZADR gives the unseen patterns
unseen <- function(ids, B, alphas = c(1, 0.1)) {
  n_b <- tabulate(ids, B)
  N <- length(ids)
  share <- sapply(alphas, function(a) sum(n_b == 0) * a / (N + B * a))
  round(c(good_turing = sum(n_b == 1) / N,
          setNames(share, paste0("alpha_", alphas))), 3)
}

# log mean density over draws, per observation
lpd <- function(ll) apply(ll, 2, function(l) max(l) + log(mean(exp(l - max(l)))))

# the exact leave-one-out (or held-out) log probability of each pattern
pattern_loo <- function(ids, B, alpha) {
  n <- tabulate(ids, B)[ids]
  N <- length(ids)
  switch(as.character(alpha),
         naive = log(n / N),
         without = log((n - 1) / (N - 1)),
         log((n - 1 + alpha) / (N - 1 + B * alpha)))
}
pattern_heldout <- function(train_ids, test_ids, B, alpha) {
  n <- tabulate(train_ids, B)[test_ids]
  N <- length(train_ids)
  if (alpha == "fixed") log(n / N) else log((n + alpha) / (N + B * alpha))
}

table_vs <- function(rows, ref) {
  out <- t(sapply(rows, function(p) {
    d <- ref - p
    c(elpd = sum(p), se = sqrt(length(p)) * sd(p),
      behind_od = sum(d), se_diff = sqrt(length(d)) * sd(d),
      infinite = sum(!is.finite(p)))
  }))
  round(out, 1)
}

# kelp forest reefs ---------------------------------------------------------

cat("== Kelp forest reefs (8 groups, 255 patterns) ==\n\n")
od <- chunk("kelp-fit-od")$kelp_fit_od
z1 <- chunk("kelp-fit-zadr")$kelp_fit_zadr
z01 <- chunk("kelp-fit-zadr-small")$kelp_fit_zadr_small
B <- 2^length(cats_of(z1)) - 1
ids <- pattern_ids(z1)
stopifnot(identical(ids, pattern_ids(z01)), identical(ids, pattern_ids(od)))
n_b <- tabulate(ids, B)
cat("N =", length(ids), "; patterns seen:", sum(n_b > 0), "; seen once:", sum(n_b == 1), "\n")
cat("Chance of a new pattern (Good-Turing) and the unseen patterns' probability:\n")
print(unseen(ids, B))
cat("\n")

ll_od <- log_lik(od)
loo_od <- psis(ll_od, od)
s1 <- split_ll(z1)
s01 <- split_ll(z01)
loo_full1 <- psis(s1$pattern + s1$shares, z1)
loo_full01 <- psis(s01$pattern + s01$shares, z01)
loo_sh1 <- psis(s1$shares, z1)
loo_sh01 <- psis(s01$shares, z01)
loo_pat1 <- psis(s1$pattern, z1)
loo_pat01 <- psis(s01$pattern, z01)

cat("Check 1: the shares part is the same in both ZADR fits (PSIS-LOO, high k)\n")
print(round(c(alpha_1 = sum(pointwise(loo_sh1)), alpha_0.1 = sum(pointwise(loo_sh01)),
              high_k_1 = high_k(loo_sh1), high_k_0.1 = high_k(loo_sh01)), 1))
cat("\nCheck 2: pattern part, PSIS-LOO from the fit vs exact\n")
print(round(rbind(
  psis = c(alpha_1 = sum(pointwise(loo_pat1)), alpha_0.1 = sum(pointwise(loo_pat01))),
  exact = c(sum(pattern_loo(ids, B, 1)), sum(pattern_loo(ids, B, 0.1)))), 1))
cat("high k in the pattern part:", high_k(loo_pat1), "and", high_k(loo_pat01), "\n")

shares <- pointwise(loo_sh01)   # the fit with more draws
rows <- list(
  `Ordered Dirichlet (PSIS-LOO)` = pointwise(loo_od),
  `ZADR alpha = 1, PSIS-LOO of the whole fit` = pointwise(loo_full1),
  `ZADR alpha = 0.1, PSIS-LOO of the whole fit` = pointwise(loo_full01),
  `ZADR alpha = 1, exact pattern part` = pointwise(loo_sh1) + pattern_loo(ids, B, 1),
  `ZADR alpha = 0.1, exact pattern part` = shares + pattern_loo(ids, B, 0.1),
  `ZADR fixed at n_b / N (all data)` = shares + pattern_loo(ids, B, "naive"),
  `ZADR fixed, frequencies without obs i` = shares + pattern_loo(ids, B, "without"))
cat("\nLOO, and how far each model is behind the ordered Dirichlet\n")
print(table_vs(rows, pointwise(loo_od)))

once <- n_b[ids] == 1
cat("\nNaive fixed minus estimated, pattern part only, by how often the pattern occurs\n")
naive <- pattern_loo(ids, B, "naive")
print(round(rbind(
  `vs alpha = 0.1` = c(seen_once = sum((naive - pattern_loo(ids, B, 0.1))[once]),
                       more_often = sum((naive - pattern_loo(ids, B, 0.1))[!once])),
  `vs fixed without obs i` = c(seen_once = Inf,
                               more_often = sum((naive - pattern_loo(ids, B, "without"))[!once]))), 1))
cat("Ordered Dirichlet minus naive fixed ZADR, on transects whose pattern is seen once:",
    round(sum((pointwise(loo_od) - rows[["ZADR fixed at n_b / N (all data)"]])[once]), 1),
    "; on the others:",
    round(sum((pointwise(loo_od) - rows[["ZADR fixed at n_b / N (all data)"]])[!once]), 1), "\n")

# Where the ordered Dirichlet's lead over the ZADR with alpha = 0.1 comes from.
# Each observation's LOO density is log p(pattern | the other data) +
# log p(shares | pattern, the other data). For the ordered Dirichlet, both
# come from the PSIS weights of its whole log-likelihood; for the ZADR they
# are its exact pattern part and the PSIS-LOO of its shares part.
lse <- function(x) max(x) + log(sum(exp(x - max(x))))
prep <- prepare_predictions(od)
lp_od <- vapply(seq_along(ids), function(i) .comp_parts(prep, i)$lp[, ids[i]],
                numeric(nrow(ll_od)))
lw <- weights(suppressWarnings(loo::psis(-ll_od, r_eff = r_eff_of(ll_od, od))))
od_full <- vapply(seq_along(ids), function(i) lse(lw[, i] + ll_od[, i]), 0)
od_pattern <- vapply(seq_along(ids), function(i) lse(lw[, i] + lp_od[, i]), 0)
stopifnot(abs(sum(od_full) - sum(pointwise(loo_od))) < 0.1)
zadr_pattern <- pattern_loo(ids, B, 0.1)
parts <- list(pattern = od_pattern - zadr_pattern,
              shares = (od_full - od_pattern) - shares,
              total = od_full - (zadr_pattern + shares))
cat("\nOrdered Dirichlet minus ZADR (alpha = 0.1), by part of the LOO density\n")
print(round(sapply(parts, function(d) c(diff = sum(d), se = sqrt(length(d)) * sd(d))), 1))

# Other models of the zeros, scored by their exact LOO on the pattern part:
# one probability per pattern (as in the ZADR) estimated separately within
# groups, with the best alpha; and each category absent independently, with
# a uniform Beta prior on its chance of being present within each group.
# (The independent model also gives a little probability to the empty
# pattern, which cannot occur, so it is scored slightly too low.)
N <- length(ids)
Z <- as.matrix(od$data[cats_of(od)]) > 0
by_pattern <- function(g) {
  score <- function(a) {
    log((ave(one, g, ids, FUN = sum) - 1 + a) / (ave(one, g, FUN = sum) - 1 + B * a))
  }
  a <- optimize(function(a) sum(score(a)), c(1e-4, 5), maximum = TRUE)$maximum
  score(a)
}
independent <- function(g) {
  n <- ave(one, g, FUN = sum)
  rowSums(sapply(seq_len(ncol(Z)), function(k) {
    p <- (ave(Z[, k] * 1, g, FUN = sum) - Z[, k] + 1) / (n - 1 + 2)
    ifelse(Z[, k], log(p), log(1 - p))
  }))
}
one <- rep(1, N)
site <- od$data$site
period <- od$data$period
zero_models <- list(
  `one probability per pattern, pooled (the ZADR)` = by_pattern(one),
  `one probability per pattern, by period` = by_pattern(period),
  `one probability per pattern, by site` = by_pattern(site),
  `independent zeros, pooled` = independent(one),
  `independent zeros, by period` = independent(period),
  `independent zeros, by site` = independent(site),
  `independent zeros, by site and period` = independent(interaction(site, period)),
  `the ordered Dirichlet's pattern part` = od_pattern)
cat("\nPattern part of the LOO density under other models of the zeros, and how far\n",
    "each is ahead of the ZADR with alpha = 0.1\n", sep = "")
print(round(t(sapply(zero_models, function(p) {
  d <- p - zadr_pattern
  c(pattern_loo = sum(p), ahead = sum(d), se = sqrt(length(d)) * sd(d))
})), 1))

# A decoupled model: zeros independent with their own probabilities in each
# site and period, and the shares as in the ZADR. Its two parts have separate
# parameters, so its LOO density is the sum of the two.
decoupled <- zero_models[["independent zeros, by site and period"]] + shares
d <- decoupled - pointwise(loo_od)
cat("\nDecoupled model: LOO", round(sum(decoupled), 1), "; ahead of the ordered Dirichlet by",
    round(sum(d), 1), "(SE", round(sqrt(length(d)) * sd(d), 1), ")\n")

# simulated zero shift: LOO on the training data and the held-out test -----

cat("\n== Simulated zero shift (6 prey, 63 patterns) ==\n\n")
sh <- chunk("shift-fit")
od <- sh$shift_fit_od
z1 <- sh$shift_fit_zadr
load("data/sim_zero_shift.rda")
test <- subset(sim_zero_shift, x > 0.5)
B <- 2^length(cats_of(z1)) - 1
ids <- pattern_ids(z1)
test_ids <- pattern_ids(z1, test)
stopifnot(all(tabulate(ids, B)[test_ids] > 0))
cat("training N =", length(ids), "; patterns seen:", sum(tabulate(ids, B) > 0),
    "; seen once:", sum(tabulate(ids, B) == 1), "; test N =", length(test_ids), "\n")
print(unseen(ids, B))

loo_od <- psis(log_lik(od), od)
s1 <- split_ll(z1)
loo_sh <- psis(s1$shares, z1)
shares <- pointwise(loo_sh)
rows <- list(
  `Ordered Dirichlet (PSIS-LOO)` = pointwise(loo_od),
  `ZADR alpha = 1` = shares + pattern_loo(ids, B, 1),
  `ZADR alpha = 0.1` = shares + pattern_loo(ids, B, 0.1),
  `ZADR fixed at n_b / N (all data)` = shares + pattern_loo(ids, B, "naive"),
  `ZADR fixed, frequencies without obs i` = shares + pattern_loo(ids, B, "without"))
cat("\nLOO on the training data (x <= 0.5); high k in the shares part:", high_k(loo_sh), "\n")
print(table_vs(rows, pointwise(loo_od)))

t1 <- split_ll(z1, newdata = test)
test_shares <- lpd(t1$shares)
rows <- list(
  `Ordered Dirichlet` = lpd(log_lik(od, newdata = test)),
  `ZADR alpha = 1` = test_shares + pattern_heldout(ids, test_ids, B, 1),
  `ZADR alpha = 0.1` = test_shares + pattern_heldout(ids, test_ids, B, 0.1),
  `ZADR fixed at training frequencies` = test_shares + pattern_heldout(ids, test_ids, B, "fixed"))
cat("\nHeld-out log predictive density on the test data (x > 0.5)\n")
print(table_vs(rows, rows[[1]]))
