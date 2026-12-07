// Shared-mean ordered Dirichlet (Model 2).
// Copied from ~/ordered_dirichlet/ordered_dirichlet_comparison.qmd (chunk
// `stan-code`) on 2026-12-02. dev/recovery_simulations.qmd uses its likelihood
// function as the reference for the package's family = "ordered_dirichlet"
// (R/composition.R): the two must give the same log-likelihood at the same
// theta. Keep in sync with that source. The package identifies the model
// differently from the program below: the first category is the reference
// (all its coefficients are 0) instead of only the last intercept being
// pinned.
functions {
  real ordered_dirichlet_shared_lpdf(
      vector y, vector theta, real phi, vector tau) {
    int K = num_elements(y);
    vector[K] mu  = softmax(theta);
    vector[K] eta = theta - tau;   // per-category thresholds
    int A_size = 0;
    array[K] int active;
    real lp_A      = 0;
    real log_empty = 0;
    for (k in 1:K) {
      real log_rho   = -log1p_exp(-eta[k]);
      real log1m_rho = -log1p_exp(eta[k]);
      log_empty += log1m_rho;
      if (y[k] > 0) {
        A_size += 1; active[A_size] = k; lp_A += log_rho;
      } else {
        lp_A += log1m_rho;
      }
    }
    lp_A -= log1m_exp(log_empty);
    if (A_size == 1) {
      return lp_A;
    } else {
      vector[A_size] y_A;
      vector[A_size] alpha_A;
      real mu_sum = 0;
      for (a in 1:A_size) mu_sum += mu[active[a]];
      for (a in 1:A_size) {
        y_A[a]     = y[active[a]];
        alpha_A[a] = phi * mu[active[a]] / mu_sum;
      }
      return lp_A + dirichlet_lpdf(y_A | alpha_A);
    }
  }
}
data {
  int<lower=1> N;
  int<lower=2> K;
  int<lower=1> P;
  matrix[N, P]       X;
  array[N] vector[K] y;
}
parameters {
  // One set of covariate coefficients per category, for ALL K categories.
  // Only the last INTERCEPT is pinned -- see "Identification" above for why
  // the slopes do not need a reference category in this model.
  row_vector[K - 1] beta0_raw;   // intercepts; category K pinned to 0 below
  matrix[P - 1, K]  beta_slope;  // slopes, free for every category
  vector[K] tau;                 // one threshold per category
  vector[P] delta;
}
transformed parameters {
  matrix[P, K] beta;
  beta[1, 1:(K - 1)] = beta0_raw;
  beta[1, K]         = 0;
  if (P > 1) beta[2:P, ] = beta_slope;
}
model {
  beta0_raw             ~ normal(0, 1);
  to_vector(beta_slope) ~ normal(0, 1);
  tau   ~ normal(0, 2);
  delta ~ normal(0, 1);
  for (i in 1:N) {
    vector[K] theta_i = beta' * to_vector(X[i]');
    real      phi_i   = exp(dot_product(to_vector(X[i]'), delta));
    y[i] ~ ordered_dirichlet_shared(theta_i, phi_i, tau);
  }
}
generated quantities {
  vector[N] log_lik;
  for (i in 1:N) {
    vector[K] theta_i = beta' * to_vector(X[i]');
    real      phi_i   = exp(dot_product(to_vector(X[i]'), delta));
    log_lik[i] = ordered_dirichlet_shared_lpdf(y[i] | theta_i, phi_i, tau);
  }
}
