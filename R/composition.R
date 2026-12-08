# Compositional families: the ordered Dirichlet and the Bayesian
# zero-adjusted Dirichlet (ZADR).
#
# Both model a composition y_i = (y_i1, ..., y_iK) on the simplex in which
# shares can be exactly zero. Each first draws the set A_i of nonzero
# ("active") categories, then the nonzero shares from a Dirichlet over A_i with
# concentration phi_i * mu_iA, where mu_iA is the softmax of the linear
# predictors theta_ik over the active categories only. In both, the first
# category is the reference: all its coefficients are zero, so theta_i1 = 0.
# They differ in how A_i is drawn:
#
#   ordered Dirichlet: each category has a latent utility
#     z_ik = theta_ik + e_ik, with independent standard Gumbel errors, so that
#     the mean shares softmax(theta_i) are the chances of each category having
#     the largest utility. Category k is active when
#     z_ik - max_{j != k} z_ij >= -c_k: when it trails the best of the others
#     by less than c_k (or, if c_k < 0, leads them by more than -c_k);
#     conditional on at least one being active. With K = 2 this is the
#     ordered beta with cutpoints k1 = -c_2 and k2 = c_1. Two categories with
#     c_j + c_k <= 0 are never both active.
#   ZADR (Tsagris & Stewart 2018): A_i follows fixed probabilities over the
#     2^K - 1 non-empty patterns, with a Dirichlet(alpha) prior.
#
# In brms these are custom families with the "simplex" special, so the
# response is a matrix (`cbind(y1, y2, y3) ~ ...`) and brms creates one mean
# parameter per category but the reference (mu<cat>). Every other parameter
# must also be a distributional parameter, because brms passes only those to
# the R methods below. brms would drop the reference category from any
# per-category class, so these are listed one by one instead and named by
# column position (A = first column), like ZADR's patterns: the ordered
# Dirichlet's thresholds are `cutA`, `cutB`, ..., and the ZADR pattern
# probabilities are positive weights `pat<letters>`, one per pattern,
# normalized to sum to one. Independent gamma(alpha, 1) priors on the weights
# give exactly a Dirichlet(alpha) prior on the probabilities. Names built from
# the category names would not do: brms reads a trailing digit (`cutx1`) as a
# mixture component.
#
# Patterns are numbered b = 1, ..., 2^K - 1: category k is active in pattern b
# when bit k - 1 of b is set. The ZADR weights are in that order.

#' Composition families offered by ordbetareg()
#' @noRd
.composition_families <- c("ordered_dirichlet", "zadr")

#' Largest number of recommended categories for the ZADR (one weight per pattern)
#' @noRd
.zadr_max_categories <- 8

#' Largest number of recommended categories for the ordered Dirichlet: the probability of
#' an observation's pattern sums over subsets of its active categories
#' @noRd
.od_max_categories <- 10

#' Most categories for either family. The families' own parameters are named
#' by the categories' letters, cutA to cutZ and patA to patABC...Z, and the R
#' methods (log_lik, posterior_predict, posterior_epred and the distribution
#' functions) enumerate all 2^K - 1 patterns, which is already infeasible
#' well before 26 categories.
#' @noRd
.comp_max_categories <- 26L

#' Stop when there are too many categories for the families
#' @noRd
.check_comp_categories <- function(K) {
  if (K > .comp_max_categories) {
    stop("Composition models support at most ", .comp_max_categories,
         " categories (", K, " here): their parameters are named by letter, ",
         "and with that many categories the 2^K - 1 patterns of zeros are far ",
         "too many to compute with anyway. Combine rare categories first.",
         call. = FALSE)
  }
  invisible(K)
}

#' The letters that name the categories by position (A = first column)
#' @noRd
.comp_letters <- function(K) {
  .check_comp_categories(K)
  LETTERS[seq_len(K)]
}

#' Pattern matrix: row b is pattern b, TRUE where the category is nonzero
#' @noRd
.comp_patterns <- function(K) {
  B <- 2L^K - 1L
  matrix(vapply(seq_len(K), function(k) bitwAnd(seq_len(B), 2L^(k - 1L)) > 0,
                logical(B)), nrow = B, ncol = K)
}

#' Pattern number of a composition
#' @noRd
.comp_pattern_id <- function(y) sum(2^(which(y > 0) - 1))

#' Names of the ZADR pattern weights: "pat" plus the letters of the nonzero
#' categories by position (A = first column), e.g. patAC
#' @noRd
.zadr_weight_names <- function(K) {
  L <- .comp_letters(K)
  P <- .comp_patterns(K)
  paste0("pat", apply(P, 1, function(p) paste(L[which(p)], collapse = "")))
}

#' Names of the ordered Dirichlet thresholds: "cut" plus the category's letter
#' by position (A = first column)
#' @noRd
.od_cut_names <- function(K) paste0("cut", .comp_letters(K))

#' The family's own parameters, one per category or pattern
#' @noRd
.comp_own_names <- function(family, K) {
  switch(family,
         ordered_dirichlet = .od_cut_names(K),
         zadr = .zadr_weight_names(K))
}

#' Pattern labels for people, e.g. "{farm, services}"
#' @noRd
.comp_pattern_labels <- function(cats) {
  P <- .comp_patterns(length(cats))
  apply(P, 1, function(p) paste0("{", paste(cats[which(p)], collapse = ", "), "}"))
}

#' Stop with a clear message when an ordered beta tool gets a composition model
#' @noRd
.stop_if_composition <- function(model) {
  fam <- model$family
  if (inherits(fam, "customfamily") && fam$name %in% .composition_families) {
    stop("This function is for ordered beta models; this model uses family = \"",
         fam$name, "\". Use brms functions such as posterior_epred(), ",
         "posterior_predict() and loo() instead.", call. = FALSE)
  }
}

#' brms parameter names for one class over categories (as brms makes them)
#' @noRd
.comp_dpar_names <- function(prefix, cats) {
  gsub("\\.|_", "", make.names(paste0(prefix, cats), unique = TRUE))
}

#' The response matrix of a composition formula
#' @noRd
.composition_response <- function(formula, data) {
  lhs <- formula$formula[[2]]
  # drop addition terms such as `| weights(w)`
  if (is.call(lhs) && identical(lhs[[1]], as.name("|"))) lhs <- lhs[[2]]
  mf <- stats::model.frame(stats::as.formula(call("~", lhs, 1)), data = data,
                           na.action = stats::na.pass)
  Y <- stats::model.response(mf)
  if (!is.matrix(Y) || ncol(Y) < 2) {
    stop("Composition models need a response with one column per category, ",
         "such as `cbind(y1, y2, y3) ~ x`.", call. = FALSE)
  }
  Y
}

#' Check a composition response and return its categories
#' @noRd
.check_composition <- function(Y, family) {
  # brms drops rows with missing values, so check only the complete ones
  Y <- Y[stats::complete.cases(Y), , drop = FALSE]
  if (any(Y < 0)) {
    stop("Composition shares must not be negative.", call. = FALSE)
  }
  sums <- rowSums(Y)
  if (any(abs(sums - 1) > 1e-8)) {
    stop("Every row of the composition must sum to 1 (", sum(abs(sums - 1) > 1e-6),
         " rows do not). Divide each row by its sum first.", call. = FALSE)
  }
  K <- ncol(Y)
  .check_comp_categories(K)
  if (family == "zadr" && K > .zadr_max_categories) {
    warning("The ZADR has one probability per pattern of zeros (2^K - 1 = ",
         2^K - 1, " here); the model becomes computationally intensive with more than ", .zadr_max_categories,
         " categories.", call. = FALSE)
  }
  if (family == "ordered_dirichlet" && K > .od_max_categories) {
    warning("The ordered Dirichlet becomes computationally intensive with more than ", .od_max_categories,
         " categories.", call. = FALSE)
  }
  cats <- colnames(Y)
  if (is.null(cats)) cats <- as.character(seq_len(K))
  cats
}

#' The brms custom family for a composition model
#'
#' As for the ordered beta family, the stored methods forward to the
#' installed package so that later fixes reach fitted models.
#' @noRd
.composition_family <- function(family, K) {
  impl <- function(name) get(name, envir = asNamespace("ordbetareg"))
  methods <- list(
    log_lik = function(i, prep) impl(".comp_log_lik")(i, prep),
    posterior_predict = function(i, prep, ...) impl(".comp_predict")(i, prep, ...),
    posterior_epred = function(prep) impl(".comp_epred")(prep))
  if (family == "ordered_dirichlet") {
    fam <- brms::custom_family(
      "ordered_dirichlet",
      dpars = c("mu", "phi", .od_cut_names(K)),
      links = c("identity", "log", rep("identity", K)),
      lb = c(NA, 0, rep(NA, K)), type = "real",
      specials = c("simplex", "joint_link"),
      log_lik = methods$log_lik,
      posterior_predict = methods$posterior_predict,
      posterior_epred = methods$posterior_epred)
  } else {
    w <- .zadr_weight_names(K)
    fam <- brms::custom_family(
      "zadr",
      dpars = c("mu", "phi", w),
      links = c("identity", "log", rep("log", length(w))),
      lb = c(NA, 0, rep(0, length(w))), type = "real",
      specials = c("simplex", "joint_link"),
      log_lik = methods$log_lik,
      posterior_predict = methods$posterior_predict,
      posterior_epred = methods$posterior_epred)
  }
  # one mean predictor per category; brms makes the first category the
  # reference and leaves it out
  fam$multi_dpars <- "mu"
  fam
}

#' Order in which brms passes the parameters to the likelihood
#'
#' Mirrors brms: the means of the categories but the first replace `mu` and
#' come ahead of the family's other `dpars`.
#' @noRd
.composition_arg_order <- function(family, cats) {
  c(.comp_dpar_names("mu", cats[-1]), "phi", .comp_own_names(family, length(cats)))
}

#' Stan functions for a composition family with K categories
#'
#' brms passes one real per parameter, and none for the mean of the first
#' (reference) category, so a short wrapper for this K collects them into
#' vectors with a 0 in front.
#' @noRd
.composition_stanvars <- function(family, K) {
  m <- paste0("mu", seq_len(K))
  if (family == "ordered_dirichlet") {
    t <- paste0("cut", seq_len(K))
    core <- "
  // Q[s + 1], for each subset s of n exponential variables with rates delta
  // (bit j - 1 of s set when variable j is in it): the probability that every
  // variable in s is smaller than an independent exponential variable with
  // rate lambda. Each step adds positive terms, so there is no cancellation.
  vector od_race_table(vector delta, real lambda) {
    int n = num_elements(delta);
    int M = 1;
    for (j in 1:n) M *= 2;
    vector[M] Q;
    Q[1] = 1;
    for (s in 1:(M - 1)) {
      real num = 0;
      real rate = lambda;
      int rest = s;
      int pw = 1;
      for (j in 1:n) {
        if (rest % 2 == 1) {
          num += delta[j] * Q[s - pw + 1];
          rate += delta[j];
        }
        rest = rest %/% 2;
        pw *= 2;
      }
      Q[s + 1] = num / rate;
    }
    return Q;
  }

  // Ordered Dirichlet: z_k = theta_k + Gumbel error, and category k is
  // present when z_k - max_{j != k} z_j >= -cut_k, given that at least one
  // is. With E_k = exp(-z_k) ~ exponential(w_k), the category with the
  // largest z (the leader) has the smallest E, and each probability below,
  // given the leader m, is (w_m / lambda) times an entry of a race table.
  real ordered_dirichlet_shared_lpdf(vector y, vector theta, real phi, vector cut) {
    int K = num_elements(y);
    vector[K] mu = softmax(theta);
    vector[K] w = exp(theta - max(theta));
    array[K] int active;
    int n = 0;
    real lambda0 = 0;
    real p = 0;
    real p_empty = 0;
    for (k in 1:K) {
      if (y[k] > 0) {
        n += 1;
        active[n] = k;
        lambda0 += w[k];
      } else {
        lambda0 += w[k] * exp(fmax(cut[k], 0));
      }
    }
    int M = 1;
    for (a in 1:n) M *= 2;
    // a leader with cut >= 0 is always present; the others in A are within
    // cut of it, those outside A further behind
    vector[n] delta0;
    for (a in 1:n) delta0[a] = w[active[a]] * fmax(expm1(cut[active[a]]), 0);
    vector[M] Q0 = od_race_table(delta0, lambda0);
    int pw = 1;
    for (a in 1:n) {
      int m = active[a];
      if (cut[m] >= 0) {
        p += w[m] / lambda0 * Q0[M - pw];
      } else {
        // a leader with cut < 0 is present only if it leads by -cut
        real ed = exp(-cut[m]);
        real lam = w[m];
        vector[n - 1] dl;
        int j = 0;
        for (b in 1:n) {
          if (b != a) {
            j += 1;
            lam += ed * w[active[b]];
            dl[j] = w[active[b]] * fmax(exp(cut[active[b]]) - ed, 0);
          }
        }
        for (k in 1:K) {
          if (y[k] == 0) lam += w[k] * exp(fmax(cut[k], -cut[m]));
        }
        vector[M %/% 2] Qm = od_race_table(dl, lam);
        p += w[m] / lam * Qm[M %/% 2];
      }
      pw *= 2;
    }
    for (m in 1:K) {
      if (cut[m] < 0) {
        real ed = exp(-cut[m]);
        if (y[m] == 0) {
          // the leader is absent: A as with a present leader, minus the
          // cases in which it leads by more than -cut
          real lam = w[m];
          vector[n] dl;
          for (a in 1:n) {
            lam += ed * w[active[a]];
            dl[a] = w[active[a]] * fmax(exp(cut[active[a]]) - ed, 0);
          }
          for (k in 1:K) {
            if (y[k] == 0 && k != m) lam += w[k] * exp(fmax(cut[k], -cut[m]));
          }
          vector[M] Qc = od_race_table(dl, lam);
          p += fmax(w[m] / lambda0 * Q0[M] - w[m] / lam * Qc[M], 0);
        }
        {
          // no category is present
          real lb = w[m];
          real lc = w[m];
          for (k in 1:K) {
            if (k != m) {
              lb += w[k] * exp(fmax(cut[k], 0));
              lc += w[k] * exp(fmax(cut[k], -cut[m]));
            }
          }
          p_empty += fmax(w[m] / lb - w[m] / lc, 0);
        }
      }
    }
    real lp_A = log(p) - log1m(p_empty);
    if (n == 1) {
      return lp_A;
    } else {
      vector[n] y_A;
      vector[n] alpha_A;
      real mu_sum = 0;
      for (a in 1:n) mu_sum += mu[active[a]];
      for (a in 1:n) {
        y_A[a]     = y[active[a]];
        alpha_A[a] = phi * mu[active[a]] / mu_sum;
      }
      return lp_A + dirichlet_lpdf(y_A | alpha_A);
    }
  }
"
    # the first category is the reference, so brms passes K - 1 means
    wrapper <- sprintf("
  real ordered_dirichlet_lpdf(vector y, %s, real phi, %s) {
    return ordered_dirichlet_shared_lpdf(y | [0, %s]', phi, [%s]');
  }
",
      paste("real", m[-1], collapse = ", "), paste("real", t, collapse = ", "),
      paste(m[-1], collapse = ", "), paste(t, collapse = ", "))
  } else {
    B <- 2^K - 1
    w <- paste0("w", seq_len(B))
    core <- "
  // Zero-adjusted Dirichlet (ZADR) log density, Tsagris & Stewart (2018)
  real zadr_dirichlet_lpdf(vector y, vector mu, real phi, real log_theta) {
    int K = num_elements(y);
    real mu_active_sum = 0;
    real lgamma_sum   = 0;
    real y_terms      = 0;

    for (k in 1:K) {
      if (y[k] > 0)
        mu_active_sum += mu[k];
    }

    for (k in 1:K) {
      if (y[k] > 0) {
        real mu_k    = mu[k] / mu_active_sum;
        real alpha_k = phi * mu_k;
        lgamma_sum  += lgamma(alpha_k);
        y_terms     += (alpha_k - 1) * log(y[k]);
      }
    }

    return log_theta + lgamma(phi) - lgamma_sum + y_terms;
  }
"
    # the first category is the reference, so brms passes K - 1 means
    wrapper <- sprintf("
  real zadr_lpdf(vector y, %s, real phi, %s) {
    vector[%d] w = [%s]';
    int b = 0;
    int pw = 1;
    // pattern number: bit k - 1 is set when category k is nonzero
    for (k in 1:%d) {
      if (y[k] > 0) b += pw;
      pw *= 2;
    }
    return zadr_dirichlet_lpdf(y | softmax([0, %s]'), phi, log(w[b]) - log(sum(w)));
  }
",
      paste("real", m[-1], collapse = ", "), paste("real", w, collapse = ", "),
      B, paste(w, collapse = ", "), K, paste(m[-1], collapse = ", "))
  }
  brms::stanvar(scode = paste0(core, wrapper), block = "functions")
}

# Post-processing ---------------------------------------------------------

#' Draws of one observation's parameters
#'
#' @param patterns For the ordered Dirichlet, whose pattern probabilities are
#'   costly, the patterns to compute (the others are `NA`). The ZADR computes
#'   all of them.
#' @return A list with `eta` (draws x K linear predictors, zero for the
#'   reference category), `phi` (draws), `lp` (draws x patterns, the log
#'   probability of each pattern of nonzero categories) and, for the ordered
#'   Dirichlet, `cut` (draws x K thresholds).
#' @noRd
.comp_parts <- function(prep, i, patterns = NULL) {
  S <- prep$ndraws
  K <- length(prep$cats)
  draws <- function(dp) {
    x <- as.vector(brms::get_dpar(prep, dp, i = i))
    if (length(x) == 1L) rep(x, S) else x
  }
  cols <- function(dps) matrix(vapply(dps, draws, numeric(S)), nrow = S)
  eta <- matrix(0, S, K)
  eta[, -prep$refcat] <- cols(grep("^mu", names(prep$dpars), value = TRUE))
  P <- .comp_patterns(K)
  cut <- NULL
  if (identical(prep$family$name, "zadr")) {
    w <- cols(.zadr_weight_names(K))
    lp <- log(w) - log(rowSums(w))
  } else {
    cut <- cols(.od_cut_names(K))
    lp <- .od_pattern_lp(eta, cut, if (is.null(patterns)) seq_len(nrow(P)) else patterns)
  }
  list(eta = eta, phi = draws("phi"), lp = matrix(lp, nrow = S), cut = cut)
}

# Ordered Dirichlet pattern probabilities ---------------------------------
#
# The same computation as the Stan code, vectorized over draws (rows). With
# E_k = exp(-z_k) ~ exponential(w_k), w_k = exp(theta_k), the leader is the
# category with the smallest E; given the leader m, each probability is
# (w_m / lambda) times the chance that exponential variables with rates delta
# are all smaller than an independent one with rate lambda.

#' Race table: for every subset of n exponential variables with rates delta,
#' the chance that all of them are smaller than an independent exponential
#' variable with rate lambda. Draws x 2^n, column s + 1 for the subset s (bit
#' j - 1 set when variable j is in it)
#' @noRd
.od_race_table <- function(delta, lambda) {
  n <- ncol(delta)
  M <- 2L^n
  Q <- matrix(0, length(lambda), M)
  Q[, 1] <- 1
  for (s in seq_len(M - 1L)) {
    bits <- which(bitwAnd(s, 2L^(seq_len(n) - 1L)) > 0)
    num <- 0
    rate <- lambda
    for (j in bits) {
      num <- num + delta[, j] * Q[, s - 2L^(j - 1L) + 1L]
      rate <- rate + delta[, j]
    }
    Q[, s + 1L] <- num / rate
  }
  Q
}

#' Probability that exactly the categories in A are present, not conditioned
#' on any being present
#' @noRd
.od_pattern_prob <- function(w, cut, A) {
  K <- ncol(w)
  n <- length(A)
  inA <- seq_len(K) %in% A
  out_A <- which(!inA)
  lambda0 <- rowSums(w[, inA, drop = FALSE]) +
    rowSums(w[, out_A, drop = FALSE] * exp(pmax(cut[, out_A, drop = FALSE], 0)))
  delta0 <- w[, A, drop = FALSE] * pmax(expm1(cut[, A, drop = FALSE]), 0)
  Q0 <- .od_race_table(delta0, lambda0)
  full <- 2L^n - 1L
  out <- numeric(nrow(w))
  # the leader m is present
  for (a in seq_len(n)) {
    m <- A[a]
    q <- w[, m] / lambda0 * Q0[, full - 2L^(a - 1L) + 1L]
    neg <- cut[, m] < 0
    if (any(neg)) {
      # it must lead by -cut[m]
      d <- -cut[neg, m]
      oth <- A[-a]
      lam <- w[neg, m] + exp(d) * rowSums(w[neg, oth, drop = FALSE]) +
        rowSums(w[neg, out_A, drop = FALSE] *
                  exp(pmax(cut[neg, out_A, drop = FALSE], d)))
      dl <- w[neg, oth, drop = FALSE] *
        pmax(exp(cut[neg, oth, drop = FALSE]) - exp(d), 0)
      Qm <- .od_race_table(dl, lam)
      q[neg] <- w[neg, m] / lam * Qm[, ncol(Qm)]
    }
    out <- out + q
  }
  # the leader m is absent, which needs cut[m] < 0
  for (m in out_A) {
    neg <- cut[, m] < 0
    if (!any(neg)) next
    d <- -cut[neg, m]
    rest <- setdiff(out_A, m)
    base <- w[neg, m] / lambda0[neg] * Q0[neg, full + 1L]
    lam <- w[neg, m] + exp(d) * rowSums(w[neg, A, drop = FALSE]) +
      rowSums(w[neg, rest, drop = FALSE] * exp(pmax(cut[neg, rest, drop = FALSE], d)))
    dl <- w[neg, A, drop = FALSE] * pmax(exp(cut[neg, A, drop = FALSE]) - exp(d), 0)
    Qc <- .od_race_table(dl, lam)
    out[neg] <- out[neg] + pmax(base - w[neg, m] / lam * Qc[, ncol(Qc)], 0)
  }
  out
}

#' Probability that no category is present
#' @noRd
.od_empty_prob <- function(w, cut) {
  out <- numeric(nrow(w))
  for (m in seq_len(ncol(w))) {
    neg <- cut[, m] < 0
    if (!any(neg)) next
    d <- -cut[neg, m]
    oth <- w[neg, -m, drop = FALSE]
    co <- cut[neg, -m, drop = FALSE]
    lb <- w[neg, m] + rowSums(oth * exp(pmax(co, 0)))
    lc <- w[neg, m] + rowSums(oth * exp(pmax(co, d)))
    out[neg] <- out[neg] + pmax(w[neg, m] / lb - w[neg, m] / lc, 0)
  }
  out
}

#' Log probabilities of the given patterns (draws x all patterns, NA for the
#' patterns not asked for), conditional on at least one category being present
#' @noRd
.od_pattern_lp <- function(eta, cut, patterns) {
  K <- ncol(eta)
  P <- .comp_patterns(K)
  w <- exp(eta - apply(eta, 1, max))
  lp <- matrix(NA_real_, nrow(eta), nrow(P))
  log_nonempty <- log1p(-.od_empty_prob(w, cut))
  for (b in patterns) {
    lp[, b] <- log(.od_pattern_prob(w, cut, which(P[b, ]))) - log_nonempty
  }
  lp
}

#' Draw the pattern numbers of the ordered Dirichlet by drawing the utilities,
#' redrawing the draws in which no category is present
#' @noRd
.od_draw_patterns <- function(eta, cut, tries = 100) {
  S <- nrow(eta)
  K <- ncol(eta)
  b <- integer(S)
  todo <- seq_len(S)
  for (try in seq_len(tries)) {
    n <- length(todo)
    if (n == 0) break
    z <- eta[todo, , drop = FALSE] + matrix(-log(-log(stats::runif(n * K))), n, K)
    top <- max.col(z, ties.method = "first")
    lead <- z[cbind(seq_len(n), top)]
    z2 <- z
    z2[cbind(seq_len(n), top)] <- -Inf
    best_other <- matrix(lead, n, K)
    best_other[cbind(seq_len(n), top)] <- apply(z2, 1, max)
    on <- z - best_other >= -cut[todo, , drop = FALSE]
    ok <- rowSums(on) > 0
    b[todo[ok]] <- as.integer(on[ok, , drop = FALSE] %*% 2^(seq_len(K) - 1))
    todo <- todo[!ok]
  }
  if (length(todo)) {
    # almost every draw is empty for these parameters: draw from the
    # pattern probabilities instead
    lp <- .od_pattern_lp(eta[todo, , drop = FALSE], cut[todo, , drop = FALSE],
                         seq_len(2L^K - 1L))
    b[todo] <- apply(exp(lp), 1, function(p) sample.int(length(p), 1, prob = p))
  }
  b
}

#' Row-wise softmax
#' @noRd
.row_softmax <- function(eta) {
  e <- exp(eta - apply(eta, 1, max))
  e / rowSums(e)
}

#' Log density of the Dirichlet with concentrations phi * softmax(eta), at the
#' shares y; row by row
#' @noRd
.dirichlet_lpdf <- function(y, eta, phi) {
  alpha <- phi * .row_softmax(eta)
  lgamma(phi) - rowSums(lgamma(alpha)) + rowSums((alpha - 1) * log(y))
}

#' log_lik method for the composition families
#' @noRd
.comp_log_lik <- function(i, prep) {
  y <- prep$data$Y[i, ]
  b <- .comp_pattern_id(y)
  x <- .comp_parts(prep, i, patterns = b)
  A <- which(y > 0)
  out <- x$lp[, b]
  if (length(A) > 1) {
    yA <- matrix(y[A], nrow(x$eta), length(A), byrow = TRUE)
    out <- out + .dirichlet_lpdf(yA, x$eta[, A, drop = FALSE], x$phi)
  }
  out
}

#' posterior_predict method for the composition families
#'
#' Draws a pattern of nonzero categories, then the shares from the Dirichlet
#' over them (via gamma draws). A share that underflows to zero in the
#' Dirichlet draw stays zero.
#' @noRd
.comp_predict <- function(i, prep, ...) {
  od <- identical(prep$family$name, "ordered_dirichlet")
  x <- .comp_parts(prep, i, patterns = if (od) integer(0))
  S <- nrow(x$eta)
  K <- ncol(x$eta)
  P <- .comp_patterns(K)
  if (od) {
    b <- .od_draw_patterns(x$eta, x$cut)
  } else {
    prob <- exp(x$lp - apply(x$lp, 1, max))
    cum <- t(apply(prob / rowSums(prob), 1, cumsum))
    b <- pmin(1L + rowSums(cum < stats::runif(S)), nrow(P))
  }
  .comp_draw_shares(b, x$eta, x$phi)
}

#' Draw the shares given the pattern numbers b (one per row of eta): from the
#' Dirichlet with concentrations phi * softmax(eta) over the pattern's
#' categories, via gamma draws, and zero for the others
#' @noRd
.comp_draw_shares <- function(b, eta, phi) {
  K <- ncol(eta)
  P <- .comp_patterns(K)
  out <- matrix(0, nrow(eta), K)
  for (pb in unique(b)) {
    s <- which(b == pb)
    A <- which(P[pb, ])
    if (length(A) == 1L) {
      out[s, A] <- 1
      next
    }
    alpha <- phi[s] * .row_softmax(eta[s, A, drop = FALSE])
    g <- matrix(stats::rgamma(length(alpha), shape = alpha), nrow = length(s))
    # all shares underflowing to zero is possible only for tiny alpha
    empty <- rowSums(g) == 0
    if (any(empty)) {
      g[empty, ] <- t(apply(alpha[empty, , drop = FALSE], 1,
                            function(a) as.numeric(seq_along(a) == which.max(a))))
    }
    out[s, A] <- g / rowSums(g)
  }
  out
}

#' posterior_epred method: expected shares, sum over patterns of
#' P(pattern) * the Dirichlet mean over that pattern's categories
#' @noRd
.comp_epred <- function(prep) {
  S <- prep$ndraws
  N <- prep$nobs
  K <- length(prep$cats)
  P <- .comp_patterns(K)
  out <- array(0, dim = c(S, N, K))
  for (i in seq_len(N)) {
    x <- .comp_parts(prep, i)
    p <- exp(x$lp)
    e <- matrix(0, S, K)
    for (b in seq_len(nrow(P))) {
      A <- which(P[b, ])
      e[, A] <- e[, A] + p[, b] * .row_softmax(x$eta[, A, drop = FALSE])
    }
    out[, i, ] <- e
  }
  out
}

#' Zero-Pattern Probabilities of a ZADR Model
#'
#' In a zero-adjusted Dirichlet model (`ordbetareg(family = "zadr")`), each
#' observation's pattern of zero and nonzero shares is drawn from a fixed set
#' of probabilities, one for each of the \eqn{2^K - 1} patterns with at least
#' one nonzero share. The model estimates them as positive weights named
#' `pat` plus the letters of the nonzero categories by column position
#' (`patAC` is the pattern where only the first and third categories are
#' nonzero), which are normalized to sum to one. The weights themselves have
#' no meaning beyond their ratios. This function returns the normalized
#' probabilities.
#'
#' @param model A model fit with `ordbetareg(family = "zadr")`.
#' @param summary If `TRUE` (the default), a data frame with the posterior
#'   mean and quantiles of each pattern probability. If `FALSE`, a matrix of
#'   posterior draws with one column per pattern.
#' @param probs The quantiles to report when `summary = TRUE`.
#' @return A data frame (or matrix) whose patterns are labeled by the
#'   categories that are nonzero, e.g. `{a, c}`.
#' @export
zadr_patterns <- function(model, summary = TRUE, probs = c(0.025, 0.975)) {
  fam <- model$family
  if (!inherits(fam, "customfamily") || !identical(fam$name, "zadr")) {
    stop("`model` must be fit with ordbetareg(family = \"zadr\").", call. = FALSE)
  }
  cats <- model$formula$family$cats
  w <- as.matrix(model, variable = .zadr_weight_names(length(cats)))
  theta <- w / rowSums(w)
  colnames(theta) <- .comp_pattern_labels(cats)
  if (!summary) return(theta)
  q <- t(apply(theta, 2, stats::quantile, probs = probs))
  colnames(q) <- paste0("Q", 100 * probs)
  data.frame(pattern = colnames(theta), estimate = colMeans(theta), q,
             row.names = NULL, check.names = FALSE)
}
