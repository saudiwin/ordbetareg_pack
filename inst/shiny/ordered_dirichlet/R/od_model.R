# Exact probabilities of the ordered Dirichlet for one set of parameters.
#
# Model: category k has the utility z_k = theta_k + e_k, with independent
# standard Gumbel errors e_k and theta_1 = 0 (the reference). Category k is
# present when z_k - max_{j != k} z_j >= -cut_k, given that at least one
# category is present. The shares of the categories present are
# Dirichlet(phi * mu_A), where mu_A is the softmax of theta over those
# categories.
#
# The pattern probabilities come from the package's own functions, the ones
# that fit family = "ordered_dirichlet" (R/composition.R).

pkg_fun <- function(name) get(name, envir = asNamespace("ordbetareg"))

od_names <- function(K) paste0("y", seq_len(K))

#' Patterns b = 1, ..., 2^K - 1 as a logical matrix: category k is present in
#' pattern b when bit k - 1 of b is set (the package's numbering)
od_patterns <- function(K) {
  P <- pkg_fun(".comp_patterns")(K)
  colnames(P) <- od_names(K)
  P
}

od_pattern_labels <- function(P) {
  apply(P, 1, function(a) paste0("{", paste(colnames(P)[a], collapse = ", "), "}"))
}

#' Everything the app shows, computed once per set of parameters
od_model <- function(theta, cut, phi) {
  K <- length(theta)
  P <- od_patterns(K)
  e <- exp(theta - max(theta))
  w <- matrix(e, 1)
  cm <- matrix(cut, 1)
  # given that at least one category is present
  prob <- exp(pkg_fun(".od_pattern_lp")(matrix(theta, 1), cm, seq_len(nrow(P))))[1, ]
  empty <- pkg_fun(".od_empty_prob")(w, cm)
  # mean shares within each pattern: the softmax over the categories present
  mu_A <- P * rep(e, each = nrow(P))
  mu_A <- mu_A / rowSums(mu_A)
  lead <- e / sum(e)
  presence <- colSums(prob * P)
  alone <- prob[2^(seq_len(K) - 1)]
  list(
    K = K, names = od_names(K), theta = theta, cut = cut, phi = phi,
    patterns = P, labels = od_pattern_labels(P), size = rowSums(P),
    prob = prob, empty = empty, mu_A = mu_A,
    lead = lead,                                     # P(largest utility)
    presence_latent = plogis(qlogis(lead) + cut),    # before conditioning
    presence = presence, alone = alone, zero = 1 - presence,
    between = presence - alone,
    expected = colSums(prob * mu_A)                  # E[y_k]
  )
}

#' Pattern probabilities if categories were present independently, with the
#' same chances of being present. The chances rho
#' solve rho_k = presence_k * (1 - prod(1 - rho)), which has a solution only
#' when the chances of being present add up to more than one.
od_independent <- function(m) {
  if (sum(m$presence) <= 1 + 1e-6) return(rep(NA_real_, length(m$prob)))
  rho <- m$presence
  for (i in 1:2000) {
    new <- m$presence * (1 - prod(1 - rho))
    if (max(abs(new - rho)) < 1e-12) break
    rho <- new
  }
  apply(m$patterns, 1, function(a) prod(ifelse(a, rho, 1 - rho))) /
    (1 - prod(1 - rho))
}

#' Density of each category's share, split into one term per pattern: the
#' term for pattern A is P(A) times the Beta(phi mu_k^A, phi (1 - mu_k^A))
#' density, the marginal of the Dirichlet over A. Summed over the patterns,
#' the terms give the density of y_k on (0, 1), which integrates to
#' P(0 < y_k < 1).
od_share_terms <- function(m, x) {
  out <- list()
  for (k in seq_len(m$K)) {
    B <- which(m$patterns[, k] & m$size >= 2 & m$prob > 0)
    for (b in B) {
      a <- m$phi * m$mu_A[b, k]
      out[[length(out) + 1]] <- data.frame(
        category = m$names[k], x = x, pattern = m$labels[b], size = m$size[b],
        density = m$prob[b] * dbeta(x, a, m$phi - a))
    }
  }
  if (!length(out)) {
    return(data.frame(category = character(), x = numeric(), pattern = character(),
                      size = integer(), density = numeric()))
  }
  out <- do.call(rbind, out)
  out$category <- factor(out$category, levels = m$names)
  out
}

#' Draw compositions: a pattern from its exact probabilities, then the shares
#' of the categories present from the Dirichlet (through gamma draws)
od_draw <- function(m, n) {
  b <- sample.int(length(m$prob), n, replace = TRUE, prob = m$prob)
  alpha <- m$phi * m$mu_A[b, , drop = FALSE]
  g <- matrix(rgamma(length(alpha), shape = pmax(alpha, 1e-300)), n, m$K)
  g[alpha == 0] <- 0
  # as in the package, a share whose draw underflows to zero stays zero, and
  # if all of them do, the category with the largest alpha gets everything
  tot <- rowSums(g) == 0
  if (any(tot)) {
    top <- max.col(alpha[tot, , drop = FALSE], ties.method = "first")
    g[tot, ] <- 0
    g[cbind(which(tot), top)] <- 1
  }
  y <- g / rowSums(g)
  colnames(y) <- m$names
  list(y = y, pattern = b)
}
