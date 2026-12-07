# functions that define the ordered beta statistical distribution

#' Probabilities of the three parts of the ordered beta distribution
#'
#' Shared by dordbeta(), pordbeta(), qordbeta() and rordbeta(). Uses the
#' notation of the Parameterization section of ?dordbeta.
#' @param mu Mean on the (0, 1) scale.
#' @param cutpoints The two thresholds k1 < k2 on the logit scale.
#' @noRd
.ordbeta_probs <- function(mu, cutpoints) {
  eta <- qlogis(mu)
  list(p0 = 1 - plogis(eta - cutpoints[1]),
       p_mid = plogis(eta - cutpoints[1]) - plogis(eta - cutpoints[2]),
       p1 = plogis(eta - cutpoints[2]))
}

#' Validate the parameters of the ordered beta distribution
#' @param n The length `mu` and `phi` may have besides 1.
#' @noRd
.check_ordbeta_args <- function(mu, phi, cutpoints, n) {
  if (!is.numeric(mu) || !all(mu > 0 & mu < 1)) {
    stop("Please pass a numeric value for mu that is between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(phi) || !all(phi > 0)) {
    stop("Please pass a numeric value for phi that is greater than 0.", call. = FALSE)
  }
  if (!(length(mu) %in% c(1, n))) {
    stop("Please pass a vector for mu that is either length 1 or length N.", call. = FALSE)
  }
  if (!(length(phi) %in% c(1, n))) {
    stop("Please pass a vector for phi that is either length 1 or length N.", call. = FALSE)
  }
  if (!is.numeric(cutpoints) || length(cutpoints) != 2 || !(cutpoints[2] > cutpoints[1])) {
    stop("Please pass two cutpoints with the second strictly greater than the first.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Probability Density Function for the Ordered Beta Distribution
#'
#'
#' This function will return the density of given variates of the
#' ordered beta distribution conditional on values for
#' the mean (`mu`), dispersion (`phi`) and cutpoints
#' governing the ratio of degenerate (discrete) to continuous
#' responses.
#'
#' The ordered beta distribution is a mixture of point masses at 0 and 1
#' and a beta density on the open interval between them, so `dordbeta()`
#' returns a probability for `x` equal to 0 or 1 and a density otherwise
#' (see the Parameterization section for the notation):
#' \deqn{f(0) = P(y = 0)}{f(0) = P(y = 0)}
#' \deqn{f(1) = P(y = 1)}{f(1) = P(y = 1)}
#' \deqn{f(x) = P(0 < y < 1) \, \mathrm{Beta}(x \mid \mu\phi, (1 - \mu)\phi), \quad 0 < x < 1}{f(x) = P(0 < y < 1) dbeta(x, mu phi, (1 - mu) phi), for 0 < x < 1}
#' and \eqn{f(x) = 0}{f(x) = 0} outside \eqn{0 \le x \le 1}{0 <= x <= 1}.
#'
#' @section Parameterization:
#' Let \eqn{\eta = \mathrm{logit}(\mu)}{eta = qlogis(mu)} and let
#' \eqn{k_1 < k_2}{k1 < k2} be the two `cutpoints`, both on the logit scale.
#' Then
#' \deqn{P(y = 0) = 1 - \mathrm{logit}^{-1}(\eta - k_1)}{P(y = 0) = 1 - plogis(eta - k1)}
#' \deqn{P(y = 1) = \mathrm{logit}^{-1}(\eta - k_2)}{P(y = 1) = plogis(eta - k2)}
#' \deqn{P(0 < y < 1) = \mathrm{logit}^{-1}(\eta - k_1) - \mathrm{logit}^{-1}(\eta - k_2)}{P(0 < y < 1) = plogis(eta - k1) - plogis(eta - k2)}
#' and, given \eqn{0 < y < 1}{0 < y < 1}, \eqn{y} follows a beta distribution
#' with mean \eqn{\mu}{mu} and precision \eqn{\phi}{phi}, that is
#' \eqn{\mathrm{Beta}(\mu\phi, (1 - \mu)\phi)}{Beta(mu phi, (1 - mu) phi)}.
#'
#' In a model fit with [ordbetareg()], \eqn{\eta}{eta} is the linear predictor
#' for the mean and the thresholds are the parameters `cutzero` and
#' `cutzero + exp(cutone)`.
#'
#' @export
#' @param x Variates of the ordered beta distribution (should be in the \[0,1\] interval).
#' @param mu Value of the mean of the distribution.
#' Should be in the \(0,1\) interval (cannot be strictly equal to 0 or 1). If
#' length is greater than 1, should be of length x.
#' @param phi Value of the dispersion parameter. Should be strictly greater than 0. If
#' length is greater than 1, should be of length x.
#' @param cutpoints A vector of two numeric values for the cutpoints. Second value should
#' be strictly greater than the first value.
#' @param log where to return the log density
#' @return Returns a vector of length `x` of the density of the ordered beta distribution
#'  conditional on `mu` and `phi`.
#' @seealso [pordbeta()], [qordbeta()], [rordbeta()]
#' @examples
#'
#' # examine density (likelihood) of different possible values
#' # given fixed values for ordered beta parameters
#'
#' x <- seq(0, 1, by=0.01)
#'
#' x_dens <- dordbeta(x, mu = 0.3, phi=2, cutpoints=c(-2, 2))
#'
#' # Most likely value for x is approx 1
#' # Note discontinuity in density function between continuous/discrete values
#' # density function is a combined PMF/PDF, so not a real PDF
#' # can though be used for MLE
#'
#' plot(x_dens, x)
#'
#' # discrete values should be compared to each other:
#' # prob of discrete 0 > prob of discrete 1
#'
#' x_dens[x==0] > x_dens[x==1]
dordbeta <- function(x=.9,
                     mu=0.5,
                     phi=1,
                     cutpoints=c(-1,1),
                     log=FALSE) {

  .check_ordbeta_args(mu, phi, cutpoints, n = length(x))

  pr <- .ordbeta_probs(rep_len(mu, length(x)), cutpoints)

  out_beta <- dbeta(x = x, mu * phi, (1 - mu) * phi)

  outcomes <- ifelse(x == 0, pr$p0,
              ifelse(x == 1, pr$p1, pr$p_mid * out_beta))

  if(log) {

    return(log(outcomes))

  } else {

    return(outcomes)

  }

}

#' Distribution and Quantile Functions for the Ordered Beta Distribution
#'
#' `pordbeta()` gives the cumulative distribution function (CDF) and
#' `qordbeta()` the quantile function of the ordered beta distribution,
#' given values for the mean (`mu`), dispersion (`phi`) and cutpoints.
#'
#' With the notation of the Parameterization section, the CDF is
#' \deqn{F(q) = 0, \quad q < 0}{F(q) = 0, for q < 0}
#' \deqn{F(q) = P(y = 0) + P(0 < y < 1) \, I_q(\mu\phi, (1 - \mu)\phi), \quad 0 \le q < 1}{F(q) = P(y = 0) + P(0 < y < 1) pbeta(q, mu phi, (1 - mu) phi), for 0 <= q < 1}
#' \deqn{F(q) = 1, \quad q \ge 1}{F(q) = 1, for q >= 1}
#' where \eqn{I_q(a, b)}{pbeta(q, a, b)} is the beta CDF. The CDF jumps by
#' \eqn{P(y = 0)} at 0 and by \eqn{P(y = 1)} at 1.
#'
#' The quantile function inverts it:
#' \deqn{Q(p) = 0, \quad p \le P(y = 0)}{Q(p) = 0, for p <= P(y = 0)}
#' \deqn{Q(p) = 1, \quad p \ge 1 - P(y = 1)}{Q(p) = 1, for p >= 1 - P(y = 1)}
#' \deqn{Q(p) = I^{-1}_{u}(\mu\phi, (1 - \mu)\phi), \quad u = \frac{p - P(y = 0)}{P(0 < y < 1)}}{Q(p) = qbeta((p - P(y = 0)) / P(0 < y < 1), mu phi, (1 - mu) phi)}
#' otherwise.
#'
#' @inheritSection dordbeta Parameterization
#' @inheritParams dordbeta
#' @param q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param lower.tail If `TRUE` (default), probabilities are
#'   \eqn{P(y \le q)}{P(y <= q)}; otherwise \eqn{P(y > q)}.
#' @param log.p If `TRUE`, probabilities are given on the log scale.
#' @param mu Value of the mean of the distribution, in the \(0,1\) interval.
#'   Either length 1 or the length of `q` (or `p`).
#' @param phi Value of the dispersion parameter, greater than 0. Either length 1
#'   or the length of `q` (or `p`).
#' @return `pordbeta()` returns a vector of probabilities and `qordbeta()` a
#'   vector of quantiles, each the length of `q` or `p`.
#' @seealso [dordbeta()], [rordbeta()]
#' @examples
#' pordbeta(c(0, 0.5, 1), mu = 0.3, phi = 4, cutpoints = c(-1.5, 1))
#'
#' qordbeta(c(0.1, 0.5, 0.9), mu = 0.3, phi = 4, cutpoints = c(-1.5, 1))
#'
#' # thresholds from a fitted model: cutzero and cutzero + exp(cutone)
#' data("ord_fit_mean")
#' cp <- as.matrix(ord_fit_mean, variable = c("cutzero", "cutone"))
#' thresholds <- cbind(cp[, 1], cp[, 1] + exp(cp[, 2]))
#' head(thresholds)
#' @importFrom stats pbeta qbeta
#' @export
pordbeta <- function(q, mu = 0.5, phi = 1, cutpoints = c(-1, 1),
                     lower.tail = TRUE, log.p = FALSE) {

  .check_ordbeta_args(mu, phi, cutpoints, n = length(q))

  mu <- rep_len(mu, length(q))
  phi <- rep_len(phi, length(q))
  pr <- .ordbeta_probs(mu, cutpoints)

  # pbeta(0, ...) is 0, so q = 0 gives P(y = 0): the CDF is right-continuous
  out <- ifelse(q < 0, 0,
         ifelse(q >= 1, 1,
                pr$p0 + pr$p_mid * pbeta(pmax(q, 0), mu * phi, (1 - mu) * phi)))

  if(!lower.tail) out <- 1 - out
  if(log.p) out <- log(out)

  out

}

#' @rdname pordbeta
#' @export
qordbeta <- function(p, mu = 0.5, phi = 1, cutpoints = c(-1, 1),
                     lower.tail = TRUE, log.p = FALSE) {

  .check_ordbeta_args(mu, phi, cutpoints, n = length(p))

  if(log.p) p <- exp(p)
  if(!lower.tail) p <- 1 - p

  if(any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("Please pass probabilities between 0 and 1.", call. = FALSE)
  }

  mu <- rep_len(mu, length(p))
  phi <- rep_len(phi, length(p))
  pr <- .ordbeta_probs(mu, cutpoints)

  inner <- pmin(pmax((p - pr$p0) / pr$p_mid, 0), 1)

  ifelse(p <= pr$p0, 0,
  ifelse(p >= 1 - pr$p1, 1,
         qbeta(inner, mu * phi, (1 - mu) * phi)))

}

#' Generate Ordered Beta Variates
#'
#'
#' This function will generate ordered beta random variates given
#' values for the mean (`mu`), dispersion (`phi`) and cutpoints
#' governing the ratio of degenerate (discrete) to continuous
#' responses.
#'
#' Each variate is drawn in two steps (see the Parameterization section
#' for the notation). First, one of the three parts of the distribution is
#' chosen with probabilities \eqn{P(y = 0)}, \eqn{P(0 < y < 1)} and
#' \eqn{P(y = 1)}. Then, if the continuous part is chosen, the value is drawn
#' from \eqn{\mathrm{Beta}(\mu\phi, (1 - \mu)\phi)}{Beta(mu phi, (1 - mu) phi)}.
#'
#' @inheritSection dordbeta Parameterization
#' @export
#' @param n Number of variates to generate.
#' @param mu Value of the mean of the distribution.
#' Should be in the \(0,1\) interval (cannot be strictly equal to 0 or 1). If
#' length is greater than 1, should be of length `n`.
#' @param phi Value of the dispersion parameter. Should be strictly greater than 0. If
#' length is greater than 1, should be of length `n`.
#' @param cutpoints A vector of two numeric values for the cutpoints. Second value should
#' be strictly greater than the first value.
#' @return A vector of length `n` of variates from the ordered beta distribution.
#' @seealso [dordbeta()], [pordbeta()], [qordbeta()]
#' @examples
#'
#' # generate 100 random variates with an average of 0.7
#' # all will be in the closed interval \[0,1\]
#'
#' ordbeta_var <- rordbeta(n=100, mu=0.7, phi=2)
#'
#' # Will be approx mean = 0.7 with high positive skew
#'
#' summary(ordbeta_var)
rordbeta <- function(n=100,
                     mu=0.5,
                     phi=1,
                     cutpoints=c(-1,1)) {

  .check_ordbeta_args(mu, phi, cutpoints, n = n)

  pr <- .ordbeta_probs(rep_len(mu, n), cutpoints)

  # draw order kept from earlier versions so seeded results do not change

  out_beta <- rbeta(n = n,mu * phi, (1 - mu) * phi)

  # now determine which one we get for each observation
  outcomes <- sapply(1:n, function(i) {

      sample(1:3,size=1,prob=c(pr$p0[i],pr$p_mid[i],pr$p1[i]))

  })

  # if we get underflow/overflow, assign the max/min based on double floating point precision

  out_beta[out_beta==1] <- out_beta[out_beta==1] - .Machine$double.eps
  out_beta[out_beta==0] <- out_beta[out_beta==0] + .Machine$double.eps

  # now combine binary (0/1) with proportion (beta)

  ifelse(outcomes == 1, 0, ifelse(outcomes == 2, out_beta, 1))

}
