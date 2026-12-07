# Calibration-based posterior predictive checks for ordered beta models,
# following Säilynoja et al. (2025). Proposed, with a prototype and
# simulation checks, by Magnus Johansson (@pgmj) in issue #34.

#' @noRd
.check_bayesplot <- function() {
  if (!requireNamespace("bayesplot", quietly = TRUE) ||
      utils::packageVersion("bayesplot") < "1.16.0") {
    stop("This function needs the bayesplot package, version 1.16.0 or later. ",
         "Install it with install.packages(\"bayesplot\").", call. = FALSE)
  }
}

#' Observed response on the 0-1 scale used in the likelihood
#' @noRd
.ordbeta_observed <- function(model, d) {
  y <- as.numeric(model$data[[d$col]])
  y[abs(y) < 1e-8] <- 0
  y[abs(y - 1) < 1e-8] <- 1
  y
}

#' Posterior draws to use: NULL means all of them
#' @noRd
.select_draws <- function(model, ndraws) {
  S <- brms::ndraws(model)
  if (is.null(ndraws) || ndraws >= S) return(NULL)
  sort(sample.int(S, ndraws))
}

#' Per-draw probabilities and beta shapes as S x N matrices
#' @noRd
.ordbeta_draw_matrices <- function(model, d, draw_ids) {
  prep <- brms::prepare_predictions(model, resp = d$resp, draw_ids = draw_ids)
  if (inherits(prep, "mvbrmsprep")) prep <- prep$resps[[d$resp]]
  x <- .ordbeta_dpars(prep)
  S <- prep$ndraws
  N <- prep$nobs
  lapply(x, function(v) if (is.matrix(v)) v else matrix(v, S, N))
}

#' Pareto-smoothed importance sampling for leave-one-out checks
#' @noRd
.ordbeta_psis <- function(model, d, draw_ids, psis_object = NULL) {
  if (!is.null(psis_object)) return(psis_object)
  ll <- .with_refresh(brms::log_lik, model, resp = d$resp,
                      draw_ids = draw_ids)$value
  r_eff <- 1
  n_chains <- brms::nchains(model)
  if (is.null(draw_ids) && nrow(ll) %% n_chains == 0) {
    chain_id <- rep(seq_len(n_chains), each = nrow(ll) / n_chains)
    r_eff <- loo::relative_eff(exp(ll), chain_id = chain_id)
  }
  ps <- suppressWarnings(loo::psis(-ll, r_eff = r_eff))
  n_bad <- sum(loo::pareto_k_values(ps) > 0.7)
  if (n_bad > 0) {
    message(n_bad, " observation(s) have Pareto k > 0.7, so their ",
            "leave-one-out predictions are unreliable. Consider more posterior ",
            "draws, moment matching (pass the result as `psis_object`) or K-fold ",
            "cross-validation.")
  }
  ps
}

#' Normalized importance weights (S x N), or NULL for in-sample checks
#' @noRd
.ordbeta_weights <- function(model, d, loo, draw_ids, psis_object, S) {
  if (!loo) return(NULL)
  ps <- .ordbeta_psis(model, d, draw_ids, psis_object)
  w <- exp(stats::weights(ps, log = TRUE, normalize = TRUE))
  if (nrow(w) != S) {
    stop("`psis_object` has ", nrow(w), " draws but ", S, " are being used. ",
         "Set `ndraws = NULL` to use all draws.", call. = FALSE)
  }
  w
}

#' PAV calibration of one binary event
#'
#' The forecast is the posterior (or PSIS-LOO) mean probability `p`. PAV is
#' run once on the events ranked by `p` (Dimitriadis et al. 2021). The
#' consistency band is the range of PAV curves fitted, in the same ranking,
#' to `B` sets of events simulated from the model: from one random posterior
#' draw each (`band = "joint"`, which carries parameter uncertainty) or from
#' `p` itself (`band = "independent"`).
#' @param p_s S x N matrix of per-draw event probabilities.
#' @param w S x N matrix of normalized importance weights, or NULL.
#' @noRd
.pav_calibration <- function(y, p_s, w = NULL, band = "joint", prob = 0.95,
                             B = 500) {
  S <- nrow(p_s)
  N <- ncol(p_s)
  p_bar <- if (is.null(w)) colMeans(p_s) else colSums(w * p_s)
  ord <- order(p_bar)
  cep <- numeric(N)
  cep[ord] <- stats::isoreg(y[ord])$yf
  reps <- vapply(seq_len(B), function(b) {
    p <- if (band == "independent") p_bar[ord] else p_s[sample.int(S, 1), ord]
    stats::isoreg(stats::rbinom(N, 1, p))$yf
  }, numeric(N))
  lim <- apply(reps, 1, stats::quantile, probs = c((1 - prob) / 2, 1 - (1 - prob) / 2))
  lower <- upper <- numeric(N)
  lower[ord] <- lim[1, ]
  upper[ord] <- lim[2, ]
  data.frame(obs = seq_len(N), p = p_bar, cep = cep, lower = lower,
             upper = upper, outside = cep < lower | cep > upper)
}

#' PAV calibration data for the two cumulative events, P(y > 0) and P(y = 1)
#' @noRd
.ordbeta_calibration_data <- function(model, dv, loo, psis_object, band, prob,
                                      B, ndraws, seed) {
  if (!is.null(seed)) set.seed(seed)
  d <- .resolve_dv(model, dv)
  # each observation has its own leave-one-out posterior, so there is no
  # joint draw to simulate from
  if (loo) band <- "independent"
  draw_ids <- .select_draws(model, ndraws)
  y <- .ordbeta_observed(model, d)
  x <- .ordbeta_draw_matrices(model, d, draw_ids)
  w <- .ordbeta_weights(model, d, loo, draw_ids, psis_object, nrow(x$p0))
  events <- list("P(y > 0)" = list(y = as.numeric(y > 0), p = 1 - x$p0),
                 "P(y = 1)" = list(y = as.numeric(y == 1), p = x$p1))
  out <- do.call(rbind, lapply(names(events), function(ev) {
    cbind(event = ev,
          .pav_calibration(events[[ev]]$y, events[[ev]]$p, w = w, band = band,
                           prob = prob, B = B))
  }))
  out$event <- factor(out$event, levels = names(events))
  attr(out, "band") <- band
  attr(out, "dv") <- d
  out
}

#' Calibration Plots for the Discrete Parts of an Ordered Beta Model
#'
#' Checks whether the model's predicted probabilities of the two cumulative
#' events of an ordered beta outcome, \eqn{P(y > 0)} and \eqn{P(y = 1)}, are
#' calibrated, using PAV-adjusted reliability diagrams (Dimitriadis et al.
#' 2021) as recommended for discrete outcomes by Säilynoja et al. (2025).
#'
#' The discrete panel of [pp_check_ordbeta()] compares observed and predicted
#' counts of 0s and 1s, which match almost by construction because the two
#' cutpoints are free parameters. A calibration plot asks a sharper question:
#' among observations predicted to have, say, a 20% chance of being 1, are
#' about 20% equal to 1?
#'
#' For each event, observations are ranked by their predicted probability
#' (the posterior mean, or the PSIS-LOO mean if `loo = TRUE`), and the
#' conditional event probability (CEP) is estimated with the pool-adjacent-
#' violators (PAV) algorithm. A calibrated model follows the dashed diagonal.
#' The shaded consistency band shows the range of PAV curves expected if the
#' model were true.
#'
#' In-sample curves tend to bend away from the diagonal at the extremes even
#' for a correct model, because the model has been fit to the same data. The
#' leave-one-out version (`loo = TRUE`) largely removes this. In simulations
#' by the proposer of this check, the bands were conservative: a point outside
#' them is stronger evidence of miscalibration than the nominal level
#' suggests.
#'
#' The probabilities come from the same parameterization as the model (see
#' [dordbeta()]): \eqn{P(y > 0) = \mathrm{logit}^{-1}(\eta - k_1)}{P(y > 0) = plogis(eta - k1)}
#' and \eqn{P(y = 1) = \mathrm{logit}^{-1}(\eta - k_2)}{P(y = 1) = plogis(eta - k2)}.
#'
#' Proposed, with a prototype and simulation checks, by Magnus Johansson
#' (issue #34 on the ordbetareg GitHub repository).
#'
#' @param model A fitted [ordbetareg()] model.
#' @param dv For a model with several responses, the response to check: the
#'   column name in the data or the `brms` response name.
#' @param loo If `TRUE`, use leave-one-out (PSIS-LOO) predictions instead of
#'   in-sample ones.
#' @param psis_object Optional PSIS object from [loo::psis()] (for example
#'   after moment matching) to use when `loo = TRUE`. Must be computed on the
#'   same draws, so set `ndraws = NULL` when passing one.
#' @param band How to simulate the consistency band: `"joint"` (default) uses
#'   one random posterior draw per simulated dataset, which carries parameter
#'   uncertainty; `"independent"` simulates from the mean predicted
#'   probabilities. LOO checks always use `"independent"`.
#' @param prob Coverage of the consistency band.
#' @param B Number of simulated datasets for the consistency band.
#' @param ndraws Number of posterior draws to use, chosen at random. Defaults
#'   to 1,000 to limit memory use; `NULL` uses all draws.
#' @param seed Optional random seed, for reproducible bands and draw choice.
#' @return A `ggplot2` object with one panel per event.
#' @references
#' Dimitriadis, T., Gneiting, T., & Jordan, A. I. (2021). Stable reliability
#' diagrams for probabilistic classifiers. *Proceedings of the National Academy
#' of Sciences*, 118(8), e2016191118. \doi{10.1073/pnas.2016191118}
#'
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' arXiv:2503.01509.
#' @seealso [ppc_ordbeta_pav_residuals()], [ppc_ordbeta_pit_ecdf()],
#'   [pp_check_ordbeta()]
#' @examples
#' data("ord_fit_mean")
#'
#' \donttest{
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   ppc_ordbeta_calibration(ord_fit_mean, seed = 1)
#' }
#' }
#' @export
ppc_ordbeta_calibration <- function(model, dv = NULL, loo = FALSE,
                                    psis_object = NULL,
                                    band = c("joint", "independent"),
                                    prob = 0.95, B = 500, ndraws = 1000,
                                    seed = NULL) {
  .check_bayesplot()
  band <- match.arg(band)
  cd <- .ordbeta_calibration_data(model, dv, loo, psis_object, band, prob, B,
                                  ndraws, seed)
  cd <- cd[order(cd$event, cd$p), ]
  ggplot(cd, aes(x = .data$p)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                fill = "#6497b1", alpha = 0.3) +
    geom_step(aes(y = .data$cep), colour = "#03396c", linewidth = 0.9) +
    geom_rug(sides = "b", alpha = 0.05, length = unit(0.03, "npc")) +
    facet_wrap(~event, scales = "free") +
    labs(x = paste0(if (loo) "LOO " else "", "predicted probability"),
         y = "Conditional event probability (PAV)",
         title = paste0(if (loo) "LOO " else "", "Calibration of the discrete outcomes"),
         subtitle = paste0("Outcome: ", attr(cd, "dv")$col),
         caption = paste0(prob * 100, "% consistency band (", attr(cd, "band"),
                          "). Dashed line: perfect calibration.")) +
    bayesplot::theme_default()
}

#' PAV-Adjusted Residuals of an Ordered Beta Model Against a Covariate
#'
#' Plots, for each of the two cumulative events \eqn{P(y > 0)} and
#' \eqn{P(y = 1)}, the PAV-adjusted residual (the conditional event
#' probability from [ppc_ordbeta_calibration()] minus the predicted
#' probability) against a covariate, following Section 4.4 of Säilynoja et
#' al. (2025). Points outside the consistency band of the calibration plot
#' are highlighted, which shows where along the covariate the model is
#' miscalibrated.
#'
#' Proposed, with a prototype and simulation checks, by Magnus Johansson
#' (issue #34 on the ordbetareg GitHub repository).
#'
#' @inheritParams ppc_ordbeta_calibration
#' @param covariate The name of a column in the model data, or a vector with
#'   one value per observation.
#' @param smooth If `TRUE`, add a loess smoother (numeric covariates) or group
#'   means (factors).
#' @return A `ggplot2` object with one panel per event.
#' @references
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' arXiv:2503.01509.
#' @seealso [ppc_ordbeta_calibration()], [ppc_ordbeta_pit_ecdf()]
#' @examples
#' data("ord_fit_mean")
#'
#' \donttest{
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   ppc_ordbeta_pav_residuals(ord_fit_mean, "education", seed = 1)
#' }
#' }
#' @export
ppc_ordbeta_pav_residuals <- function(model, covariate, dv = NULL, loo = FALSE,
                                      psis_object = NULL,
                                      band = c("joint", "independent"),
                                      prob = 0.95, B = 500, ndraws = 1000,
                                      smooth = TRUE, seed = NULL) {
  .check_bayesplot()
  band <- match.arg(band)
  cd <- .ordbeta_calibration_data(model, dv, loo, psis_object, band, prob, B,
                                  ndraws, seed)
  n_obs <- nrow(cd) / 2
  if (is.character(covariate) && length(covariate) == 1) {
    if (!(covariate %in% names(model$data))) {
      stop("`covariate` must be a column of the model data: ",
           paste(names(model$data), collapse = ", "), call. = FALSE)
    }
    x_lab <- covariate
    covariate <- model$data[[covariate]]
  } else {
    x_lab <- "covariate"
  }
  if (length(covariate) != n_obs) {
    stop("`covariate` must have one value per observation (", n_obs, ").",
         call. = FALSE)
  }
  cd$x <- covariate[cd$obs]
  cd$residual <- cd$cep - cd$p
  cd$where <- ifelse(cd$outside, "outside band", "inside band")
  discrete_x <- is.factor(cd$x) || is.character(cd$x) || is.logical(cd$x)

  g <- ggplot(cd, aes(x = .data$x, y = .data$residual)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50")
  g <- if (discrete_x) {
    g + geom_jitter(aes(colour = .data$where), width = 0.25, height = 0,
                    size = 0.8, alpha = 0.6)
  } else {
    g + geom_point(aes(colour = .data$where), size = 0.8, alpha = 0.6)
  }
  if (smooth && !discrete_x) {
    g <- g + geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                         colour = "black", linewidth = 0.6)
  }
  if (smooth && discrete_x) {
    g <- g + stat_summary(fun = mean, geom = "point", shape = 18, size = 3,
                          colour = "black")
  }
  g + scale_colour_manual(values = c("inside band" = "#6497b1",
                                     "outside band" = "#d1495b"),
                          name = NULL) +
    facet_wrap(~event) +
    labs(x = x_lab,
         y = paste0(if (loo) "LOO " else "", "PAV-adjusted residual (CEP - predicted)"),
         title = paste0(if (loo) "LOO " else "", "Calibration residuals by ", x_lab),
         subtitle = paste0("Outcome: ", attr(cd, "dv")$col),
         caption = paste0("Red: outside the ", prob * 100,
                          "% consistency band of the calibration plot.")) +
    bayesplot::theme_default() +
    theme(legend.position = "bottom",
          axis.text.x = if (discrete_x) element_text(angle = 30, hjust = 1) else element_text())
}

#' Randomized PIT values for an ordered beta outcome
#'
#' Uses the model's predictive CDF, F(y) = P(y = 0) + P(0 < y < 1) pbeta(y),
#' averaged over draws (or PSIS-weighted for LOO). At y = 0 and y = 1 the CDF
#' jumps, and the PIT is drawn uniformly within the jump, which makes it
#' uniform under a calibrated model despite the point masses.
#' @noRd
.ordbeta_pit_values <- function(model, d, loo, psis_object, ndraws) {
  draw_ids <- .select_draws(model, ndraws)
  y <- .ordbeta_observed(model, d)
  x <- .ordbeta_draw_matrices(model, d, draw_ids)
  S <- nrow(x$p0)
  N <- ncol(x$p0)
  w <- .ordbeta_weights(model, d, loo, draw_ids, psis_object, S)
  if (is.null(w)) w <- matrix(1 / S, S, N)
  Y <- matrix(y, S, N, byrow = TRUE)
  F_below <- ifelse(Y == 0, 0,
             ifelse(Y == 1, 1 - x$p1,
                    x$p0 + (1 - x$p0 - x$p1) * stats::pbeta(Y, x$shape1, x$shape2)))
  jump <- ifelse(Y == 0, x$p0, ifelse(Y == 1, x$p1, 0))
  colSums(w * F_below) + stats::runif(N) * colSums(w * jump)
}

#' PIT-ECDF Check for the Whole Ordered Beta Outcome
#'
#' Plots the empirical CDF of the randomized probability integral transform
#' (PIT) values of the observed outcome with simultaneous confidence bands,
#' using [bayesplot::ppc_pit_ecdf()]. Unlike the other checks, it covers the
#' zeros, the ones and the continuous values in a single plot.
#'
#' With the notation of [dordbeta()], the PIT of an observation \eqn{y} is
#' its predictive CDF,
#' \deqn{F(y) = P(y = 0) + P(0 < y < 1) \, I_y(\mu\phi, (1 - \mu)\phi)}{F(y) = P(y = 0) + P(0 < y < 1) pbeta(y, mu phi, (1 - mu) phi)}
#' averaged over posterior draws (see [pordbeta()]). Because the CDF jumps at
#' 0 and 1, the PIT for those observations is drawn uniformly within the
#' jump: between 0 and \eqn{P(y = 0)} for \eqn{y = 0}, and between
#' \eqn{1 - P(y = 1)} and 1 for \eqn{y = 1}. The PIT values are then uniform
#' if the model is calibrated. With `loo = TRUE` the CDF is averaged with
#' PSIS-LOO weights, giving the LOO-PIT.
#'
#' The default `method = "correlated"` uses the dependence-aware uniformity
#' test of Tesso and Vehtari (2026), which accounts for the PIT values not
#' being independent.
#'
#' Proposed, with a prototype and simulation checks, by Magnus Johansson
#' (issue #34 on the ordbetareg GitHub repository).
#'
#' @inheritParams ppc_ordbeta_calibration
#' @param method,test Passed to [bayesplot::ppc_pit_ecdf()]. `test` is only
#'   used when `method = "correlated"`.
#' @param plot_diff If `TRUE`, plot the difference between the ECDF and the
#'   uniform CDF.
#' @param prob Coverage of the simultaneous confidence band.
#' @param seed Optional random seed, for reproducible jitter and draw choice.
#' @return A `ggplot2` object.
#' @references
#' Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
#' Recommendations for visual predictive checks in Bayesian workflow.
#' arXiv:2503.01509.
#'
#' Tesso, H., & Vehtari, A. (2026). LOO-PIT predictive model checking.
#' arXiv:2603.02928.
#' @seealso [ppc_ordbeta_calibration()], [pordbeta()]
#' @examples
#' data("ord_fit_mean")
#'
#' \donttest{
#' if (requireNamespace("bayesplot", quietly = TRUE)) {
#'   ppc_ordbeta_pit_ecdf(ord_fit_mean, seed = 1)
#' }
#' }
#' @export
ppc_ordbeta_pit_ecdf <- function(model, dv = NULL, loo = FALSE,
                                 psis_object = NULL, ndraws = 1000,
                                 method = c("correlated", "independent"),
                                 test = "POT", plot_diff = TRUE, prob = 0.99,
                                 seed = NULL) {
  .check_bayesplot()
  method <- match.arg(method)
  if (!is.null(seed)) set.seed(seed)
  d <- .resolve_dv(model, dv)
  pit <- .ordbeta_pit_values(model, d, loo, psis_object, ndraws)
  args <- list(pit = pit, prob = prob, plot_diff = plot_diff, method = method)
  if (method == "correlated") args$test <- test
  do.call(bayesplot::ppc_pit_ecdf, args) +
    labs(title = if (loo) "LOO-PIT ECDF" else "PIT ECDF",
         subtitle = paste0("Outcome: ", d$col))
}
