// Ordered Dirichlet regression for compositions with exact zeros
//
// The same likelihood as ordbetareg(family = "ordered_dirichlet"), whose Stan
// code is built in R/composition.R (.composition_stanvars), written out as a
// standalone program: a linear predictor for each category's mean, a scalar
// precision phi, and one threshold per category.
//
// The model. Each observation i is a composition y_i = (y_i1, ..., y_iK): the
// shares of K categories, which sum to 1 and may be exactly 0.
//
//   1. Each category has a latent utility z_ik = theta_ik + e_ik, with
//      independent standard Gumbel errors e_ik. The first category is the
//      reference, theta_i1 = 0, and theta_ik for k > 1 is a linear predictor.
//      The mean shares mu_i = softmax(theta_i) are the chances of each
//      category having the largest utility.
//   2. Category k is present (y_ik > 0) when its utility trails the best of
//      the others by less than its threshold cut_k:
//          z_ik - max_{j != k} z_ij >= -cut_k,
//      conditional on at least one category being present. The best of the
//      others is Gumbel with location log sum_{j != k} exp(theta_ij), so the
//      gap z_ik - max_{j != k} z_ij is logistic with location logit(mu_ik):
//      presence is a binary logit with cutpoint -cut_k, and with positive
//      thresholds P(k present) = inv_logit(logit(mu_ik) + cut_k).
//      A negative threshold means category k must lead the others by more
//      than -cut_k to be present, which makes an empty pattern possible (it
//      is ruled out by the conditioning). Two categories with
//      cut_j + cut_k <= 0 are never present together.
//   3. Given the set A_i of present categories, the shares of A_i are
//      Dirichlet(phi * mu_iA / sum(mu_iA)): the softmax of theta over the
//      present categories only. If A_i has one category, its share is 1.
//
// With K = 2 this is the ordered beta regression with cutpoints
// k1 = -cut_2 and k2 = cut_1.
//
// Parameters and their names in an ordbetareg() fit:
//   Intercept, beta   centered intercepts and coefficients of categories
//                     2, ..., K (b_mu<cat>_Intercept and b_mu<cat>_<x> are
//                     b_Intercept and beta below; brms also centers X)
//   phi               precision (phi)
//   cut[k]            threshold of category k (cutA, cutB, ... by column)
//
// The priors are ordbetareg()'s defaults when the data below are
//   coef_prior_sd = 5, phi_prior_rate = 0.1, cut_prior_sd = 3,
// with ordbetareg()'s student_t(3, 0, 2.5) on the centered intercepts.
//
// The cost of each observation grows as 2^n, for its n present categories,
// so K is limited to 10, as in the package.
//
// From R, with cmdstanr:
//   mod <- cmdstanr::cmdstan_model("dev/stan/ordered_dirichlet.stan")
//   Y <- as.matrix(sim_zero_shift[paste0("prey_", 1:6)])
//   fit <- mod$sample(data = list(
//     N = nrow(Y), K = ncol(Y), P = 1, X = as.matrix(sim_zero_shift["x"]),
//     Y = Y, coef_prior_sd = 5, phi_prior_rate = 0.1, cut_prior_sd = 3,
//     predict = 1))

functions {
  // ===========================================================================
  // od_race_table(delta, lambda)
  //
  // Take n items with weights delta[1], ..., delta[n] and one more, the
  // reference, with weight lambda. Give each a utility with a standard Gumbel
  // error and location log(weight). For every subset s of the n items, the
  // table holds Q[s + 1]: the chance that the reference ranks below every
  // item in s. The same number is the integral
  //   Q[s + 1] = integral over t > 0 of lambda * exp(-lambda * t)
  //              * prod_{j in s} (1 - exp(-delta[j] * t)),
  // the form od_pattern_log_prob needs (see there for what t, delta and
  // lambda stand for).
  //
  // Gumbel utilities rank by successive logit choices: the top item is item j
  // with chance delta[j] / (lambda + sum of delta over s), and the rest then
  // rank as if j had never been there. For the reference to rank last, some
  // item j of s must rank first, and then the reference must rank last among
  // the rest. So
  //   Q[s + 1] = sum_{j in s} delta[j] * Q[(s without j) + 1]
  //              / (lambda + sum_{j in s} delta[j]).
  // Only positive numbers are added, so there is no cancellation error;
  // multiplying out the product in the integral instead would give 2^n terms
  // of alternating sign.
  //
  // Subsets are numbered by their bits: subset s contains item j when bit
  // j - 1 of s is set. s runs from 0 (no items) to 2^n - 1 (all items), and
  // subset s is stored at Q[s + 1] because Stan counts from 1.
  // ===========================================================================
  vector od_race_table(vector delta, real lambda) {
    // n: how many items the table covers
    int n = num_elements(delta);
    // M = 2^n, the number of subsets of n items. Stan has no integer power
    // operator, so the next line doubles M n times.
    int M = 1;
    for (j in 1:n) M *= 2;
    // one entry per subset
    vector[M] Q;
    // the empty subset (s = 0): with no items to beat, the reference is
    // last for sure
    Q[1] = 1;
    // fill the other subsets in increasing order of s. Removing an item from s
    // clears one of its bits, which gives a smaller number, so every subset
    // the recursion needs is already filled.
    for (s in 1:(M - 1)) {
      // num will be sum_{j in s} delta[j] * Q[(s without j) + 1]
      real num = 0;
      // rate will be lambda + sum_{j in s} delta[j], the total weight
      real rate = lambda;
      // rest holds the bits of s not yet looked at; its lowest bit is the
      // current item's
      int rest = s;
      // pw = 2^(j - 1), the value of item j's bit
      int pw = 1;
      // look at each of the n items in turn
      for (j in 1:n) {
        // item j is in s when the lowest remaining bit is 1
        if (rest % 2 == 1) {
          // item j ranks first with weight delta[j]; the reference must then
          // rank last among the rest of s, which is subset s - pw
          num += delta[j] * Q[s - pw + 1];
          // item j's weight counts in the total whether or not it ranks first
          rate += delta[j];
        }
        // drop the bit just looked at, so the next item's bit is lowest
        rest = rest %/% 2;
        // and the next item's bit is worth twice as much
        pw *= 2;
      }
      // dividing the weights by the total weight turns them into chances
      Q[s + 1] = num / rate;
    }
    return Q;
  }

  // ===========================================================================
  // od_pattern_bits(b, K)
  //
  // Turns a pattern number b, 1 <= b <= 2^K - 1, into flags: present[k] = 1
  // when bit k - 1 of b is set. Only the posterior predictive draws use it, to
  // list every possible pattern.
  // ===========================================================================
  array[] int od_pattern_bits(int b, int K) {
    // one flag per category
    array[K] int present;
    // rest holds the bits of b not yet read
    int rest = b;
    for (k in 1:K) {
      // the lowest remaining bit is category k's flag
      present[k] = rest % 2;
      // drop it, so category k + 1's bit is lowest
      rest = rest %/% 2;
    }
    return present;
  }

  // ===========================================================================
  // od_pattern_log_prob(present, theta, cut)
  //
  // Log probability that exactly the categories with present[k] = 1 are
  // present, given that at least one category is.
  //
  // How it works. Exactly one category has the largest utility; call it the
  // leader, m. The probability of the pattern is the sum over every possible
  // leader m of the chance that m leads and the pattern comes out.
  //
  // Given the leader, the presence rule is simple. For every category but
  // the leader, the best of the others is the leader. So a category k other
  // than the leader is present when z_m - cut_k <= z_k (and z_k < z_m,
  // because m leads). The leader is present when it leads the runner-up by at
  // least -cut_m, which always holds when cut_m >= 0.
  //
  // To integrate over the leader's utility z_m, substitute t = exp(-z_m).
  // With w_k = exp(theta_k), the Gumbel distribution function of utility k
  // becomes
  //   P(z_k < z_m - c) = exp(-w_k * exp(c) * t),
  // and the leader's own utility has density w_m * exp(-w_m * t) in t. So,
  // given t, for each category k other than the leader:
  //   - k trails the leader:                 exp(-w_k * t)
  //   - k trails it by more than c:          exp(-w_k * exp(c) * t)
  //   - k trails it by less than c (c > 0):  exp(-w_k * t) - exp(-w_k * exp(c) * t)
  //                                          = exp(-w_k * t)
  //                                            * (1 - exp(-w_k * (exp(c) - 1) * t))
  // The chance that m leads and the pattern comes out is the integral over t
  // of the leader's density times one factor for each other category. Every
  // such product has the form
  //   w_m * exp(-lambda * t) * prod_j (1 - exp(-delta_j * t)),
  // whose integral is (w_m / lambda) times an entry of
  // od_race_table(delta, lambda). lambda adds up the weights in all the
  // exp(-weight * t) factors, and delta has one weight for each present
  // category that must fall within its threshold of the leader.
  //
  // There are four cases: (1) the leader is present and cut_m >= 0;
  // (2) the leader is present and cut_m < 0; (3) the leader is absent, which
  // needs cut_m < 0; (4) no category is present, needed for the conditioning.
  // ===========================================================================
  real od_pattern_log_prob(array[] int present, vector theta, vector cut) {
    // K: number of categories
    int K = num_elements(theta);
    // w_k = exp(theta_k), scaled by exp(-max(theta)) so the largest is 1 and
    // none overflows. The scale cancels: every probability below is a ratio
    // w_m / lambda, and a race table depends only on delta / lambda, with
    // w_m, lambda and delta all proportional to w.
    vector[K] w = exp(theta - max(theta));
    // active[1], ..., active[n] will list the present categories in order
    array[K] int active;
    // n: number of present categories
    int n = 0;
    // lambda0: lambda for case 1 (and the first term of case 3)
    real lambda0 = 0;
    // p: probability of the pattern, summed over leaders
    real p = 0;
    // p_empty: probability that no category is present
    real p_empty = 0;
    // one pass over the categories lists the present ones and adds up lambda0
    for (k in 1:K) {
      if (present[k] == 1) {
        // record a present category
        n += 1;
        active[n] = k;
        // a present category trails the leader: factor exp(-w_k * t). If k is
        // itself the leader, w_k comes from its density, w_k * exp(-w_k * t),
        // instead. Either way lambda0 gains w_k, so one lambda0 serves
        // whichever present category leads.
        lambda0 += w[k];
      } else {
        // an absent category trails the leader by more than its threshold,
        // and trails it in any case: z_k < z_m - max(cut_k, 0), factor
        // exp(-w_k * exp(max(cut_k, 0)) * t)
        lambda0 += w[k] * exp(fmax(cut[k], 0));
      }
    }
    // M = 2^n, the size of a race table over the n present categories
    int M = 1;
    for (a in 1:n) M *= 2;
    // For case 1, each present category k other than the leader must trail it
    // by less than cut_k. The factor 1 - exp(-w_k * (exp(cut_k) - 1) * t)
    // gives delta_k = w_k * (exp(cut_k) - 1); expm1(x) computes exp(x) - 1
    // accurately when x is small. A category with cut_k <= 0 cannot trail the
    // leader and also be within its threshold, so its delta is 0, which makes
    // every subset that contains it 0 in the table.
    vector[n] delta0;
    for (a in 1:n) delta0[a] = w[active[a]] * fmax(expm1(cut[active[a]]), 0);
    // one table serves every present leader: leader active[a] needs the subset
    // of all the present categories except itself
    vector[M] Q0 = od_race_table(delta0, lambda0);
    // pw = 2^(a - 1), the bit of the a-th present category in a subset number
    int pw = 1;
    // sum over each present category as the leader
    for (a in 1:n) {
      // m: the leader's category number
      int m = active[a];
      if (cut[m] >= 0) {
        // Case 1: a leader with cut_m >= 0 is present however small its lead.
        // The other present categories are all of them, M - 1, minus the
        // leader's bit, pw: subset M - 1 - pw, stored at Q0[M - pw].
        p += w[m] / lambda0 * Q0[M - pw];
      } else {
        // Case 2: a leader with cut_m < 0 is present only if it leads every
        // other category by at least d = -cut_m. ed = exp(d).
        real ed = exp(-cut[m]);
        // lambda starts with the leader's density, w_m * exp(-w_m * t)
        real lam = w[m];
        // dl: one delta for each of the other present categories
        vector[n - 1] dl;
        // j counts the other present categories as they are found
        int j = 0;
        for (b in 1:n) {
          if (b != a) {
            j += 1;
            // another present category k = active[b] must trail the leader by
            // at least d and by at most cut_k, with chance
            //   exp(-w_k * exp(d) * t) - exp(-w_k * exp(cut_k) * t)
            //   = exp(-w_k * exp(d) * t)
            //     * (1 - exp(-w_k * (exp(cut_k) - exp(d)) * t)).
            // The first factor adds to lambda...
            lam += ed * w[active[b]];
            // ...and the second gives delta, 0 when cut_k <= d (no room)
            dl[j] = w[active[b]] * fmax(exp(cut[active[b]]) - ed, 0);
          }
        }
        for (k in 1:K) {
          // an absent category trails the leader by more than its threshold
          // and by at least d: factor exp(-w_k * exp(max(cut_k, d)) * t)
          if (present[k] == 0) lam += w[k] * exp(fmax(cut[k], -cut[m]));
        }
        // a table over the n - 1 other present categories has M / 2 entries;
        // the last, Qm[M / 2], is the subset of all of them
        vector[M %/% 2] Qm = od_race_table(dl, lam);
        p += w[m] / lam * Qm[M %/% 2];
      }
      // the next present category's bit
      pw *= 2;
    }
    // Cases 3 and 4 need a leader with a negative threshold: such a leader is
    // absent when it leads by less than d = -cut_m
    for (m in 1:K) {
      if (cut[m] < 0) {
        // ed = exp(d), for the lead the leader needs to be present
        real ed = exp(-cut[m]);
        if (present[m] == 0) {
          // Case 3: the leader m is absent and the present categories are the
          // pattern's. This is the chance that m leads and the others fall as
          // in the pattern (first term below), minus the chance of the same
          // with m leading by at least d (second term), when m would be
          // present.
          // The first term is case 1 with all n present categories trailing m
          // within their thresholds: the full subset, Q0[M]. lambda0 already
          // fits: it counted m, absent, as w_m * exp(max(cut_m, 0)) = w_m,
          // which is the leader's density.
          // The second term is built like case 2. lambda starts with the
          // leader's density.
          real lam = w[m];
          // dl: one delta for each present category
          vector[n] dl;
          for (a in 1:n) {
            // a present category trails m by at least d...
            lam += ed * w[active[a]];
            // ...and by at most its threshold
            dl[a] = w[active[a]] * fmax(exp(cut[active[a]]) - ed, 0);
          }
          for (k in 1:K) {
            // the other absent categories trail by more than max(cut_k, d)
            if (present[k] == 0 && k != m) lam += w[k] * exp(fmax(cut[k], -cut[m]));
          }
          // a table over all n present categories; Qc[M] is the full subset
          vector[M] Qc = od_race_table(dl, lam);
          // first term minus second; fmax(., 0) keeps a rounding error from
          // making the difference slightly negative
          p += fmax(w[m] / lambda0 * Q0[M] - w[m] / lam * Qc[M], 0);
        }
        // the braces give lb and lc their own scope
        {
          // Case 4: no category is present. Only a leader with cut_m < 0 can
          // be absent, so the chance sums over such leaders: m leads by less
          // than d and every other category trails it by more than its
          // threshold.
          // lb: lambda for m leading with every other category k trailing by
          // more than max(cut_k, 0)
          real lb = w[m];
          // lc: the same, with m also leading by at least d
          real lc = w[m];
          for (k in 1:K) {
            if (k != m) {
              lb += w[k] * exp(fmax(cut[k], 0));
              lc += w[k] * exp(fmax(cut[k], -cut[m]));
            }
          }
          // with no category that must fall within a threshold, the race
          // table is just 1, so each chance is w_m / lambda. The difference
          // is the chance that m leads by less than d with all the others
          // absent.
          p_empty += fmax(w[m] / lb - w[m] / lc, 0);
        }
      }
    }
    // condition on at least one category being present:
    // P(pattern | not empty) = P(pattern) / (1 - P(empty))
    return log(p) - log1m(p_empty);
  }

  // ===========================================================================
  // ordered_dirichlet_lpdf(y | theta, phi, cut)
  //
  // Log density of one composition y (shares summing to 1, zeros allowed),
  // with linear predictors theta (theta[1] = 0 for the reference), precision
  // phi and thresholds cut: the log probability of its pattern of zeros plus
  // the log Dirichlet density of its nonzero shares.
  // ===========================================================================
  real ordered_dirichlet_lpdf(vector y, vector theta, real phi, vector cut) {
    // K: number of categories
    int K = num_elements(y);
    // present[k] = 1 when category k has a nonzero share: the observed pattern
    array[K] int present;
    // a comparison gives 1 or 0 in Stan
    for (k in 1:K) present[k] = y[k] > 0;
    // n: how many categories are present
    int n = sum(present);
    // a composition needs at least one nonzero share (transformed data checks
    // the data, so this only guards other uses of the function)
    if (n == 0) reject("ordered_dirichlet_lpdf: no category is present.");
    // log probability of this pattern of zeros and nonzeros
    real lp = od_pattern_log_prob(present, theta, cut);
    // with one category present its share is exactly 1, so there is no
    // density for the shares and the pattern is the whole likelihood
    if (n == 1) return lp;
    // act[1], ..., act[n]: the present categories, to pick out their shares
    // and linear predictors
    array[n] int act;
    // j counts the present categories as they are found
    int j = 0;
    for (k in 1:K) {
      if (present[k] == 1) {
        j += 1;
        act[j] = k;
      }
    }
    // The nonzero shares are Dirichlet. softmax(theta[act]) is each present
    // category's mean share: the chance that it has the largest utility among
    // the present categories, so the means sum to 1 over them. phi times the
    // means gives the Dirichlet concentrations; they sum to phi, which sets
    // how tightly the shares cluster around the means. The zeros need no
    // density here: their probability is in lp.
    return lp + dirichlet_lpdf(y[act] | phi * softmax(theta[act]));
  }

  // ===========================================================================
  // ordered_dirichlet_rng(theta, phi, cut)
  //
  // One composition drawn from the model: draw utilities and apply the
  // presence rule until at least one category is present, then draw the
  // shares of the present categories.
  // ===========================================================================
  vector ordered_dirichlet_rng(vector theta, real phi, vector cut) {
    // K: number of categories
    int K = num_elements(theta);
    // present[k] = 1 when category k is drawn present; none to start
    array[K] int present = rep_array(0, K);
    // n: number of present categories in the current draw
    int n = 0;
    // tries: how many sets of utilities have been drawn
    int tries = 0;
    // the model conditions on at least one category being present, so redraw
    // the utilities until one is, up to 100 times
    while (n == 0 && tries < 100) {
      // z: one draw of the utilities, theta plus standard Gumbel errors
      vector[K] z;
      for (k in 1:K) z[k] = theta[k] + gumbel_rng(0, 1);
      // categories from largest utility to smallest: ord[1] is the leader,
      // ord[2] the runner-up
      array[K] int ord = sort_indices_desc(z);
      for (k in 1:K) {
        // the best of the other categories: the runner-up for the leader,
        // the leader for every other category
        real best_other = k == ord[1] ? z[ord[2]] : z[ord[1]];
        // the presence rule: present when trailing the best of the others by
        // less than cut_k
        present[k] = z[k] - best_other >= -cut[k];
      }
      // count the present categories; 0 means draw again
      n = sum(present);
      tries += 1;
    }
    if (n == 0) {
      // 100 empty draws in a row mean nearly every draw is empty for these
      // parameters, so redrawing could take very long. Draw the pattern from
      // its exact probabilities instead, which already condition on at least
      // one category being present.
      // B = 2^K - 1, the number of patterns with at least one category
      int B = 1;
      for (k in 1:K) B *= 2;
      B -= 1;
      // log probability of every pattern b = 1, ..., B
      vector[B] lp;
      for (b in 1:B) lp[b] = od_pattern_log_prob(od_pattern_bits(b, K), theta, cut);
      // softmax(lp) turns the log probabilities into probabilities that sum
      // to 1; draw a pattern number and turn it into flags
      present = od_pattern_bits(categorical_rng(softmax(lp)), K);
      n = sum(present);
    }
    // the composition starts at zero; the absent categories stay exactly 0
    vector[K] y = rep_vector(0, K);
    // act[1], ..., act[n]: the present categories
    array[n] int act;
    // j counts the present categories as they are found
    int j = 0;
    for (k in 1:K) {
      if (present[k] == 1) {
        j += 1;
        act[j] = k;
      }
    }
    if (n == 1) {
      // a single present category takes the whole composition
      y[act[1]] = 1;
    } else {
      // otherwise the present shares are Dirichlet, as in the likelihood
      y[act] = dirichlet_rng(phi * softmax(theta[act]));
    }
    return y;
  }
}

data {
  // number of observations
  int<lower=1> N;
  // number of categories, at most 10 because the cost of an observation
  // grows as 2^n for its n present categories. Column 1 is the reference.
  int<lower=2, upper=10> K;
  // number of predictors, not counting the intercept (0 for intercepts only)
  int<lower=0> P;
  // the predictors, one row per observation
  matrix[N, P] X;
  // the compositions, one vector of K shares per observation, each share
  // between 0 and 1 and each row summing to 1 (checked below)
  array[N] vector<lower=0, upper=1>[K] Y;
  // SD of the normal prior on the coefficients (ordbetareg() default 5)
  real<lower=0> coef_prior_sd;
  // rate of the exponential prior on phi (default 0.1, a prior mean of 10)
  real<lower=0> phi_prior_rate;
  // SD of the normal prior on the thresholds (default 3)
  real<lower=0> cut_prior_sd;
  // 1 to draw posterior predictive compositions, y_rep; 0 to skip them
  int<lower=0, upper=1> predict;
}

transformed data {
  // brms centers the predictors before fitting, so each intercept is the
  // linear predictor at the means of the predictors. That intercept is less
  // correlated with the slopes in the posterior, which helps the sampler.
  // Doing the same here gives the priors the same meaning as in ordbetareg().
  // means_X: the mean of each predictor
  vector[P] means_X;
  // Xc: the predictors minus their means
  matrix[N, P] Xc;
  for (p in 1:P) {
    // X[, p] is column p
    means_X[p] = mean(X[, p]);
    Xc[, p] = X[, p] - means_X[p];
  }
  // y: the compositions after renormalizing
  array[N] vector[K] y;
  for (i in 1:N) {
    // the row's total
    real s = sum(Y[i]);
    // stop if a row is not a composition, with the same tolerance as
    // ordbetareg(); an all-zero row fails here too
    if (abs(s - 1) > 1e-6) {
      reject("Row ", i, " of Y sums to ", s, ", not 1.");
    }
    // dividing by the total makes the row sum to 1 to machine precision:
    // dirichlet_lpdf rejects shares whose sum is off by more than 1e-8
    y[i] = Y[i] / s;
  }
}

parameters {
  // centered intercepts of categories 2, ..., K: each one's linear predictor
  // at the means of the predictors (the reference's is fixed at 0)
  vector[K - 1] Intercept;
  // coefficients: column k - 1 holds category k's, which shift its utility
  // relative to the reference
  matrix[P, K - 1] beta;
  // precision of the shares: the larger phi, the closer the shares are to
  // their means
  real<lower=0> phi;
  // one threshold per category, the reference included: how far its utility
  // can trail the best of the others with the category still present (if
  // negative, it must lead the others by -cut_k)
  vector[K] cut;
}

model {
  // linear predictors of categories 2, ..., K for every observation:
  // rep_matrix(Intercept', N) repeats the intercepts in every row, and
  // Xc * beta adds each observation's centered predictors times the
  // coefficients
  matrix[N, K - 1] eta = rep_matrix(Intercept', N) + Xc * beta;
  // priors, ordbetareg()'s defaults with the data values in the header
  // the intercepts: ordbetareg()'s default for a centered intercept
  Intercept ~ student_t(3, 0, 2.5);
  // every coefficient; to_vector() flattens the matrix
  to_vector(beta) ~ normal(0, coef_prior_sd);
  // the precision
  phi ~ exponential(phi_prior_rate);
  // the thresholds
  cut ~ normal(0, cut_prior_sd);
  // likelihood: one ordered Dirichlet density per observation
  for (i in 1:N) {
    // eta[i] is a row, and ' makes it a column vector; append_row() puts the
    // reference's theta_1 = 0 in front of the other categories' predictors
    y[i] ~ ordered_dirichlet(append_row(0, eta[i]'), phi, cut);
  }
}

generated quantities {
  // intercepts at X = 0 rather than at the means of X:
  //   theta = Intercept + (x - means_X) * beta
  //         = (Intercept - means_X * beta) + x * beta.
  // These match brms's b_mu<cat>_Intercept.
  vector[K - 1] b_Intercept = Intercept - (means_X' * beta)';
  // log-likelihood of each observation, for loo() and model comparison
  vector[N] log_lik;
  // posterior predictive compositions; size 0 when predict = 0, to save space
  array[predict ? N : 0] vector[K] y_rep;
  // variables declared inside these braces are not saved in the output
  {
    // the same linear predictors as in the model block
    matrix[N, K - 1] eta = rep_matrix(Intercept', N) + Xc * beta;
    for (i in 1:N) {
      // all K linear predictors, with the reference's 0 in front
      vector[K] theta = append_row(0, eta[i]');
      // called as a function rather than with ~, the density keeps all its
      // constants, as loo() needs
      log_lik[i] = ordered_dirichlet_lpdf(y[i] | theta, phi, cut);
      if (predict == 1) {
        // a new composition drawn from the model at these parameter values
        y_rep[i] = ordered_dirichlet_rng(theta, phi, cut);
      }
    }
  }
}
