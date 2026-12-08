# Functions for the ordered Dirichlet distribution: density, marginal
# distribution and quantile functions of the shares, and random generation.
# They use the pattern probabilities and Dirichlet code that fit
# family = "ordered_dirichlet" (R/composition.R).

#' A composition argument as a matrix with one row per composition
#' @noRd
.od_rows <- function(v, name) {
  if (!is.numeric(v)) {
    stop("`", name, "` must be numeric.", call. = FALSE)
  }
  if (is.matrix(v)) v else matrix(v, nrow = 1, dimnames = list(NULL, names(v)))
}

#' Validate the parameters of the ordered Dirichlet distribution and recycle
#' them to n rows
#'
#' @param n_x,K_x Rows and columns of `x`, `q` or `p`.
#' @param n The number of rows, for rorderedDir(); otherwise the largest of the
#'   arguments' rows, which must each have 1 or n.
#' @return A list with `n`, `K`, `eta` (n x K log mean shares), `phi`
#'   (length n), `cut` (n x K thresholds) and `names` (the categories' names,
#'   if `mu` has them).
#' @noRd
.od_dist_args <- function(mu, phi, cutpoints, n_x = 1L, K_x = NULL, n = NULL) {
  mu <- .od_rows(mu, "mu")
  K <- ncol(mu)
  if (K < 2) {
    stop("`mu` needs one mean share per category, and at least two categories.",
         call. = FALSE)
  }
  if (!all(is.finite(mu)) || any(mu <= 0) || any(abs(rowSums(mu) - 1) > 1e-6)) {
    stop("`mu` must be positive mean shares that sum to 1 (in each row, if a matrix).",
         call. = FALSE)
  }
  cut <- .od_rows(cutpoints, "cutpoints")
  if (ncol(cut) != K || !all(is.finite(cut))) {
    stop("`cutpoints` needs one threshold per category (", K, " here).",
         call. = FALSE)
  }
  if (!is.numeric(phi) || !all(is.finite(phi)) || any(phi <= 0)) {
    stop("`phi` must be greater than 0.", call. = FALSE)
  }
  if (!is.null(K_x) && K_x != K) {
    stop("There are ", K, " categories in `mu` but ", K_x,
         " columns in the compositions, quantiles or probabilities.", call. = FALSE)
  }
  sizes <- c(if (is.null(n)) n_x, nrow(mu), length(phi), nrow(cut))
  if (is.null(n)) n <- max(sizes)
  if (!all(sizes %in% c(1, n))) {
    stop("Each argument must have either one row (one value for `phi`) or one ",
         "row per composition (", n, " here).", call. = FALSE)
  }
  .check_comp_categories(K)
  if (K > .od_max_categories) {
    warning("The ordered Dirichlet becomes computationally intensive with more than ",
            .od_max_categories, " categories.", call. = FALSE)
  }
  rows <- function(m) m[rep_len(seq_len(nrow(m)), n), , drop = FALSE]
  list(n = n, K = K, eta = rows(log(mu / rowSums(mu))), phi = rep_len(phi, n),
       cut = rows(cut), names = colnames(mu))
}

#' For each category, the pieces of the marginal distribution of its share:
#' `zero` and `one`, P(share = 0) and P(share = 1), and, for each pattern of
#' two or more categories that includes it, `weight`, the probability of the
#' pattern, and `shape`, the first shape parameter of the share's beta
#' distribution in that pattern (the second is phi - shape)
#' @noRd
.od_share_parts <- function(pars) {
  P <- .comp_patterns(pars$K)
  prob <- exp(.od_pattern_lp(pars$eta, pars$cut, seq_len(nrow(P))))
  mixed <- which(rowSums(P) >= 2)
  mu <- exp(pars$eta)
  lapply(seq_len(pars$K), function(k) {
    B <- mixed[P[mixed, k]]
    list(zero = rowSums(prob[, !P[, k], drop = FALSE]),
         one = prob[, 2L^(k - 1L)],
         weight = prob[, B, drop = FALSE],
         shape = pars$phi * mu[, k] / (mu %*% t(P[B, , drop = FALSE])))
  })
}

#' Marginal CDF of one category's share at q, 0 <= q < 1 (one value per row)
#' @noRd
.od_share_cdf <- function(part, phi, q) {
  out <- part$zero
  for (j in seq_len(ncol(part$weight))) {
    a <- part$shape[, j]
    out <- out + part$weight[, j] * stats::pbeta(q, a, phi - a)
  }
  out
}

#' Invert .od_share_cdf for probabilities strictly between P(share = 0) and
#' 1 - P(share = 1), by bisection on the logit scale, so that quantiles very
#' close to 0 or 1 keep their relative precision
#' @noRd
.od_share_quantile <- function(part, phi, p) {
  lo <- rep(-750, length(p))   # plogis(-750) is 0 and plogis(750) is 1
  hi <- rep(750, length(p))
  for (iter in seq_len(200)) {
    mid <- (lo + hi) / 2
    below <- .od_share_cdf(part, phi, stats::plogis(mid)) < p
    lo[below] <- mid[below]
    hi[!below] <- mid[!below]
    if (all(hi - lo < 1e-10)) break
  }
  stats::plogis((lo + hi) / 2)
}

#' Rows of the pieces from .od_share_parts()
#' @noRd
.od_part_rows <- function(part, s) {
  list(zero = part$zero[s], one = part$one[s],
       weight = part$weight[s, , drop = FALSE], shape = part$shape[s, , drop = FALSE])
}

#' The Ordered Dirichlet Distribution
#'
#' Density, marginal distribution function, marginal quantile function and
#' random generation for the ordered Dirichlet distribution, the distribution
#' of [ordbetareg()] models with `family = "ordered_dirichlet"`. It is a
#' distribution of compositions: shares of \eqn{K} categories that sum to one,
#' any of which can be exactly zero. With two categories it is the ordered
#' beta distribution (see [dordbeta()]).
#'
#' @section The distribution:
#' Each category \eqn{k} has a latent utility
#' \eqn{z_k = \log \mu_k + \epsilon_k}{z_k = log(mu_k) + e_k}, where the
#' \eqn{\epsilon_k}{e_k} are independent standard Gumbel errors, so that
#' \eqn{\mu_k}{mu_k}, the mean share in `mu`, is the probability that
#' category \eqn{k} has the largest utility. Category \eqn{k} is present (its
#' share is greater than zero) when its utility trails the largest of the
#' others by less than its threshold \eqn{c_k}{c_k} in `cutpoints`:
#' \deqn{z_k - \max_{j \ne k} z_j \ge -c_k.}{z_k - max(z_j, j != k) >= -c_k.}
#' A negative threshold means the category must lead the others by at least
#' \eqn{-c_k}{-c_k}, and two categories with \eqn{c_j + c_k \le 0}{c_j + c_k <= 0}
#' are never present together. The distribution is conditional on at least
#' one category being present. Write \eqn{P(A)} for the probability that
#' exactly the categories in the set \eqn{A} are present, which the functions
#' compute exactly.
#'
#' Given \eqn{A}, the shares of the categories in \eqn{A} follow a Dirichlet
#' distribution with concentrations \eqn{\phi \mu_k / \mu_A}{phi mu_k / mu_A},
#' where \eqn{\mu_A = \sum_{j \in A} \mu_j}{mu_A = sum(mu_j, j in A)}, and the
#' other shares are zero. If \eqn{A} has one category, its share is one.
#'
#' In a model fit with [ordbetareg()], \eqn{\mu} is the softmax of the linear
#' predictors, with zero for the first (reference) category, and the
#' thresholds are the parameters `cutA`, `cutB`, ... in column order. With two
#' categories, the share of the second has the ordered beta distribution with
#' mean \eqn{\mu_2}{mu_2}, precision \eqn{\phi}{phi} and cutpoints
#' \eqn{(-c_2, c_1)}{(-c_2, c_1)}.
#'
#' @section Density:
#' `dorderedDir()` returns, for a composition \eqn{y} whose nonzero shares
#' \eqn{y_A}{y_A} are those of the categories in \eqn{A},
#' \deqn{f(y) = P(A) \, \mathrm{Dirichlet}(y_A \mid \alpha_A), \quad \alpha_k = \phi \mu_k / \mu_A,}{f(y) = P(A) ddirichlet(y_A, alpha_A), with alpha_k = phi mu_k / mu_A,}
#' when \eqn{A} has two or more categories, and \eqn{f(y) = P(A)} when it has
#' one. It is a probability for the pattern of zeros times a density for the
#' nonzero shares, as `dordbeta()` is a probability at 0 and 1 and a density
#' in between, and it is what `log_lik()` returns for a fitted model.
#'
#' @section Distribution and quantile functions:
#' A composition has no single cumulative distribution function in the usual
#' sense, so `porderedDir()` and `qorderedDir()` work with the marginal
#' distribution of each category's share. Like the ordered beta, it has point
#' masses at 0 and 1 and a continuous part in between, which here is a
#' mixture of beta distributions, one for each set of two or more categories
#' that includes the category. Its CDF is
#' \deqn{F_k(q) = P(y_k = 0) + \sum_{A \ni k, |A| \ge 2} P(A) \, I_q(\phi m_{kA}, \phi (1 - m_{kA})), \quad 0 \le q < 1,}{F_k(q) = P(y_k = 0) + sum over A containing k and another category of P(A) pbeta(q, phi m_kA, phi (1 - m_kA)), for 0 <= q < 1,}
#' with \eqn{F_k(q) = 0}{F_k(q) = 0} for \eqn{q < 0} and \eqn{1} for
#' \eqn{q \ge 1}{q >= 1}, where \eqn{m_{kA} = \mu_k / \mu_A}{m_kA = mu_k / mu_A},
#' \eqn{I_q(a, b)}{pbeta(q, a, b)} is the beta CDF and \eqn{P(y_k = 0)} is the
#' sum of \eqn{P(A)} over the sets without \eqn{k}. The CDF jumps by
#' \eqn{P(y_k = 0)} at 0 and by \eqn{P(y_k = 1) = P(\{k\})}{P(y_k = 1) = P({k})}
#' at 1. The quantile function inverts it: it is 0 for
#' \eqn{p \le P(y_k = 0)}{p <= P(y_k = 0)}, 1 for
#' \eqn{p \ge 1 - P(y_k = 1)}{p >= 1 - P(y_k = 1)} and otherwise the \eqn{q}
#' with \eqn{F_k(q) = p}, found numerically.
#'
#' The values in `q` and `p` are arranged like compositions: element
#' `[i, k]` is a value for the share of category `k`, with the parameters of
#' row `i`. To get several quantiles of one share, give `p` one row per
#' quantile (see the examples).
#'
#' @section Random generation:
#' `rorderedDir()` draws the utilities to find the categories present, then
#' their shares from the Dirichlet, as `posterior_predict()` does for a fitted
#' model. A share whose Dirichlet draw underflows to zero, which can happen
#' when \eqn{\phi \mu_k}{phi mu_k} is tiny, stays zero.
#'
#' @param x Compositions: a matrix with one row per composition and one column
#'   per category, or a vector for a single composition. The shares must be
#'   nonnegative and sum to 1.
#' @param q Values of the shares, arranged like `x` (see the Distribution
#'   and quantile functions section).
#' @param p Probabilities, arranged like `x`.
#' @param n Number of compositions to draw.
#' @param mu Mean shares: a vector of \eqn{K} positive values that sum to 1,
#'   or a matrix with one such row per composition.
#' @param phi Precision of the Dirichlet distribution of the nonzero shares,
#'   greater than 0: one value, or one per composition.
#' @param cutpoints Thresholds, one per category: a vector of \eqn{K} values,
#'   or a matrix with one row per composition.
#' @param log,log.p If `TRUE`, densities or probabilities are given on the
#'   log scale.
#' @param lower.tail If `TRUE` (default), probabilities are
#'   \eqn{P(y_k \le q)}{P(y_k <= q)}; otherwise \eqn{P(y_k > q)}.
#' @details Every argument but `n` and the logical ones can have one row (one
#'   value for `phi`) or one row per composition; those with one row are
#'   recycled.
#' @return `dorderedDir()` returns a vector of densities, one per composition.
#'   `porderedDir()` and `qorderedDir()` return a matrix of probabilities or
#'   quantiles with one row per composition and one column per category, and
#'   `rorderedDir()` an `n` by \eqn{K} matrix of compositions. Columns are
#'   named after the columns of `x`, `q` or `p`, or else the names of `mu`.
#' @seealso [ordbetareg()] for fitting the model, [dordbeta()] for the ordered
#'   beta distribution and [explore_ordered_dirichlet()] for an app that shows
#'   how the parameters shape the distribution.
#' @examples
#' mu <- c(farm = 0.2, industry = 0.3, services = 0.5)
#' cuts <- c(1, 0.5, 2)
#'
#' # compositions, some with zeros
#' y <- rorderedDir(1000, mu = mu, phi = 10, cutpoints = cuts)
#' head(y)
#' colMeans(y == 0)   # how often each share is zero
#'
#' # densities: a probability for the pattern of zeros times a density
#' dorderedDir(rbind(c(0.2, 0.3, 0.5), c(0, 0.4, 0.6), c(0, 0, 1)),
#'             mu = mu, phi = 10, cutpoints = cuts)
#'
#' # the marginal CDF of each share: P(share = 0), the first row, matches
#' # the simulations above
#' porderedDir(rbind(c(0, 0, 0), c(0.5, 0.5, 0.5)), mu = mu, phi = 10,
#'             cutpoints = cuts)
#'
#' # the 10th, 50th and 90th percentiles of each share
#' qorderedDir(matrix(c(0.1, 0.5, 0.9), nrow = 3, ncol = 3), mu = mu,
#'             phi = 10, cutpoints = cuts)
#'
#' # with two categories, the share of the second is ordered beta
#' dorderedDir(c(0.7, 0.3), mu = c(0.6, 0.4), phi = 5, cutpoints = c(2, 1))
#' dordbeta(0.3, mu = 0.4, phi = 5, cutpoints = c(-1, 2))
#' @export
dorderedDir <- function(x, mu, phi = 1, cutpoints, log = FALSE) {
  x <- .od_rows(x, "x")
  ok <- stats::complete.cases(x)
  xo <- x[ok, , drop = FALSE]
  if (!all(is.finite(xo)) || any(xo < 0) || any(abs(rowSums(xo) - 1) > 1e-8)) {
    stop("Each row of `x` must be a composition: nonnegative shares that sum to 1.",
         call. = FALSE)
  }
  pars <- .od_dist_args(mu, phi, cutpoints, n_x = nrow(x), K_x = ncol(x))
  x <- x[rep_len(seq_len(nrow(x)), pars$n), , drop = FALSE]
  P <- .comp_patterns(pars$K)
  b <- drop((x > 0) %*% 2^(seq_len(pars$K) - 1))
  out <- rep(NA_real_, pars$n)
  for (pb in unique(b[!is.na(b)])) {
    s <- which(b == pb)
    lp <- .od_pattern_lp(pars$eta[s, , drop = FALSE], pars$cut[s, , drop = FALSE],
                         pb)[, pb]
    A <- which(P[pb, ])
    if (length(A) > 1L) {
      lp <- lp + .dirichlet_lpdf(x[s, A, drop = FALSE], pars$eta[s, A, drop = FALSE],
                                 pars$phi[s])
    }
    out[s] <- lp
  }
  if (log) out else exp(out)
}

#' @rdname dorderedDir
#' @export
porderedDir <- function(q, mu, phi = 1, cutpoints, lower.tail = TRUE, log.p = FALSE) {
  q <- .od_rows(q, "q")
  pars <- .od_dist_args(mu, phi, cutpoints, n_x = nrow(q), K_x = ncol(q))
  q <- q[rep_len(seq_len(nrow(q)), pars$n), , drop = FALSE]
  parts <- .od_share_parts(pars)
  out <- q
  for (k in seq_len(pars$K)) {
    qk <- q[, k]
    # pbeta(0, ...) is 0, so q = 0 gives P(share = 0): the CDF is right-continuous
    Fk <- .od_share_cdf(parts[[k]], pars$phi, pmin(pmax(qk, 0), 1))
    Fk[which(qk < 0)] <- 0
    Fk[which(qk >= 1)] <- 1
    out[, k] <- Fk
  }
  if (!lower.tail) out <- 1 - out
  if (log.p) out <- log(out)
  colnames(out) <- if (is.null(colnames(q))) pars$names else colnames(q)
  out
}

#' @rdname dorderedDir
#' @export
qorderedDir <- function(p, mu, phi = 1, cutpoints, lower.tail = TRUE, log.p = FALSE) {
  p <- .od_rows(p, "p")
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("Please pass probabilities between 0 and 1.", call. = FALSE)
  }
  pars <- .od_dist_args(mu, phi, cutpoints, n_x = nrow(p), K_x = ncol(p))
  p <- p[rep_len(seq_len(nrow(p)), pars$n), , drop = FALSE]
  parts <- .od_share_parts(pars)
  out <- p
  for (k in seq_len(pars$K)) {
    pk <- p[, k]
    part <- parts[[k]]
    qk <- rep(NA_real_, pars$n)
    qk[which(pk >= 1 - part$one)] <- 1
    # 0 where the CDF reaches p at 0, which takes precedence when there is no
    # continuous part and p is exactly P(share = 0)
    qk[which(pk <= part$zero)] <- 0
    todo <- which(is.na(qk) & !is.na(pk))
    if (length(todo)) {
      qk[todo] <- .od_share_quantile(.od_part_rows(part, todo), pars$phi[todo],
                                     pk[todo])
    }
    out[, k] <- qk
  }
  colnames(out) <- if (is.null(colnames(p))) pars$names else colnames(p)
  out
}

#' @rdname dorderedDir
#' @export
rorderedDir <- function(n, mu, phi = 1, cutpoints) {
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0 || n != round(n)) {
    stop("`n` must be a single nonnegative whole number.", call. = FALSE)
  }
  pars <- .od_dist_args(mu, phi, cutpoints, n = n)
  if (n == 0) {
    return(matrix(numeric(0), 0, pars$K, dimnames = list(NULL, pars$names)))
  }
  b <- .od_draw_patterns(pars$eta, pars$cut)
  out <- .comp_draw_shares(b, pars$eta, pars$phi)
  colnames(out) <- pars$names
  out
}
