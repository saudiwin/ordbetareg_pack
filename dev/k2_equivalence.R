# With two categories, the composition families reduce to known models:
#   - the ordered Dirichlet is the ordered beta (Kubinec 2023), and
#   - the ZADR is the zero-and-one-inflated beta (ZOIB).
# This script checks both in Stan: a Stan program evaluates the package's
# log densities for K = 2 next to the package's ordered beta function and
# brms's own zero_one_inflated_beta_lpdf, at random parameter values and
# outcomes, including exact 0s and 1s, and the script compares the results.
#
# Run from the package root:
#   Rscript dev/k2_equivalence.R

pkgload::load_all(quiet = TRUE)

# The Stan program ------------------------------------------------------------

# brms's ZOIB function, from the code brms generates for a ZOIB model
zoib_code <- brms::stancode(y ~ 1, data = data.frame(y = c(0, 0.5, 1)),
                            family = brms::zero_one_inflated_beta())
zoib_fun <- sub("(?s).*functions \\{(.*)\\}\\s*data \\{.*", "\\1", zoib_code,
                perl = TRUE)
stopifnot(grepl("zero_one_inflated_beta_lpdf", zoib_fun))

# The functions take these arguments:
#   ordered_dirichlet_lpdf(y | mu2, phi, cut1, cut2)
#   zadr_lpdf(y | mu2, phi, w1, w2, w3)
#   ord_beta_reg_lpdf(y | mu, phi, cutzero, cutone)
#   zero_one_inflated_beta_lpdf(y | mu, phi, zoi, coi)
# For the composition families y is the vector of the two shares, and mu2 the
# linear predictor of the second category relative to the first, the
# reference. For the others y is the share of the second category.
comparison <- "
data {
  int<lower=1> N;
  vector<lower=0, upper=1>[N] y;   // share of the second category
  vector[N] mu2;
  vector<lower=0>[N] phi;
  vector[N] cut1;                  // thresholds with cut1 + cut2 > 0
  vector[N] cut2;
  matrix<lower=0>[N, 3] w;         // ZADR pattern weights
  vector[N] cut1_neg;              // thresholds with cut1 + cut2 < 0
  vector[N] cut2_neg;
}
generated quantities {
  vector[N] od;
  vector[N] ob;
  vector[N] zadr;
  vector[N] zoib;
  vector[N] p01_neg;
  for (n in 1:N) {
    vector[2] shares = [1 - y[n], y[n]]';

    // The utility of the second category minus that of the first is
    // logistic with location mu2. The second category is present when the
    // difference is at least -cut2, the first when it is at most cut1, so
    // y = 0 below -cut2, y = 1 above cut1, and 0 < y < 1 in between: the
    // ordered beta with cutpoints k1 = -cut2 and k2 = cut1, which it takes
    // as cutzero = k1 and cutone = log(k2 - k1). With both present the
    // shares are Dirichlet with concentrations phi * softmax([0, mu2]), the
    // beta with mean inv_logit(mu2) and precision phi, as in the ordered beta.
    od[n] = ordered_dirichlet_lpdf(shares | mu2[n], phi[n], cut1[n], cut2[n]);
    ob[n] = ord_beta_reg_lpdf(y[n] | mu2[n], phi[n], -cut2[n],
                              log(cut1[n] + cut2[n]));

    // The ZADR's patterns are w1: only the first category present (y = 0),
    // w2: only the second (y = 1), w3: both (0 < y < 1), with probabilities
    // w / sum(w), the same for every observation. In the ZOIB, zoi is the
    // probability of a 0 or a 1, and coi that of a 1 given a 0 or a 1.
    zadr[n] = zadr_lpdf(shares | mu2[n], phi[n], w[n, 1], w[n, 2], w[n, 3]);
    zoib[n] = zero_one_inflated_beta_lpdf(y[n] | inv_logit(mu2[n]), phi[n],
                                          (w[n, 1] + w[n, 2]) / sum(w[n]),
                                          w[n, 2] / (w[n, 1] + w[n, 2]));

    // With cut1 + cut2 < 0 the two categories are never present together,
    // so the ordered Dirichlet puts all its probability on 0 and 1
    p01_neg[n] = exp(ordered_dirichlet_lpdf([1, 0]' | mu2[n], phi[n],
                                            cut1_neg[n], cut2_neg[n]))
               + exp(ordered_dirichlet_lpdf([0, 1]' | mu2[n], phi[n],
                                            cut1_neg[n], cut2_neg[n]));
  }
}
"

# the code of the package's Stan functions, from its brms stanvars
stan_funs <- function(sv) {
  paste(vapply(sv, function(x) x$scode, character(1)), collapse = "\n")
}

stan_code <- paste(
  "functions {",
  stan_funs(.composition_stanvars("ordered_dirichlet", 2)),
  stan_funs(.composition_stanvars("zadr", 2)),
  stan_funs(.ordbeta_stanvars()),
  zoib_fun,
  "}",
  comparison, sep = "\n")
stopifnot(grepl("real ordered_dirichlet_lpdf", stan_code),
          grepl("real zadr_lpdf", stan_code),
          grepl("real ord_beta_reg_lpdf", stan_code))

# Test values ---------------------------------------------------------------

set.seed(2024)
n <- 2000
y <- ifelse(runif(n) < 0.3, sample(c(0, 1), n, replace = TRUE), runif(n))

# thresholds that add up to more than 0; one of them may be negative
draw_cuts <- function(n) {
  cuts <- matrix(rnorm(2 * n, 1, 1.5), n, 2)
  while (any(bad <- rowSums(cuts) <= 0)) {
    cuts[bad, ] <- rnorm(2 * sum(bad), 1, 1.5)
  }
  cuts
}
cuts <- draw_cuts(n)
neg <- -draw_cuts(n)   # thresholds that add up to less than 0

stan_data <- list(N = n, y = y, mu2 = rnorm(n, 0, 2), phi = exp(rnorm(n, 1, 1)),
                  cut1 = cuts[, 1], cut2 = cuts[, 2],
                  w = matrix(exp(rnorm(3 * n)), n, 3),
                  cut1_neg = neg[, 1], cut2_neg = neg[, 2])

# Run the comparison --------------------------------------------------------

fit <- rstan::sampling(rstan::stan_model(model_code = stan_code),
                       data = stan_data, algorithm = "Fixed_param",
                       chains = 1, iter = 1, warmup = 0, refresh = 0)
out <- lapply(rstan::extract(fit), function(x) as.vector(x))

compare <- function(a, b) {
  d <- abs(a - b)
  c(max_difference = max(d), at_0 = max(d[y == 0]), at_1 = max(d[y == 1]),
    between = max(d[y > 0 & y < 1]))
}

cat("\nLargest absolute difference in the log density, over", n, "cases:",
    "all of them, and those with y = 0, y = 1 and 0 < y < 1\n\n")
cat(sum(cuts < 0), "of the", n, "threshold pairs have a negative threshold.\n\n")
res <- rbind(`ordered Dirichlet vs ordered beta` = compare(out$od, out$ob),
             `ZADR vs ZOIB` = compare(out$zadr, out$zoib))
print(signif(res, 3))

cat("\nWith cut1 + cut2 < 0, P(y = 0) + P(y = 1) in the ordered Dirichlet",
    "differs from 1 by at most", signif(max(abs(out$p01_neg - 1)), 3), "\n")

stopifnot(all(is.finite(unlist(out))), res[, "max_difference"] < 1e-10,
          max(abs(out$p01_neg - 1)) < 1e-10)

cat("\nBoth reductions hold to numerical precision.\n")
