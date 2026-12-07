# Plots for the ordered Dirichlet explorer. Each takes the model computed by
# od_model() and returns a ggplot without a title (the app's cards carry the
# titles and explanations).

# categorical colors in a fixed order: category k always gets slot k
od_palette <- c("#257de0", "#f47230", "#00b894", "#f2a600",
                "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
od_ink <- "#191919"
od_ink2 <- "#666666"
od_grid <- "#e7e7e7"
od_axis <- "#c2c2c2"
# absent / present / present with the largest utility (or the only category)
od_absent <- "#cfcfcf"
od_present <- "#84b9f3"
od_lead <- "#1757ac"
# sequential blues for ordered groups (number of categories present)
od_blues <- c("#b6d5f8", "#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e")

od_colors <- function(m) setNames(od_palette[seq_len(m$K)], m$names)

od_num <- function(x, digits = 1) {
  sub("^-", "\u2212", formatC(x, format = "f", digits = digits))
}

od_pct <- function(p, digits = 1) {
  ifelse(is.na(p), "", paste0(formatC(100 * p, format = "f", digits = digits), "%"))
}

theme_od <- function(base_size = 14) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = od_ink),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = od_grid, linewidth = 0.3),
      axis.text = element_text(colour = od_ink2),
      axis.title = element_text(colour = od_ink2, size = rel(0.9)),
      strip.text = element_text(colour = od_ink, face = "bold", hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_text(colour = od_ink2, size = rel(0.85)),
      legend.text = element_text(colour = od_ink2, size = rel(0.85)),
      legend.margin = margin(0, 0, 0, 0),
      panel.spacing = unit(1.4, "lines"),
      plot.margin = margin(6, 14, 6, 6)
    )
}

# ---- shares: point masses and densities --------------------------------

od_outcome_levels <- c("Absent (y = 0)", "Present with others (0 < y < 1)",
                       "The only category present (y = 1)")

plot_outcomes <- function(m) {
  d <- data.frame(
    category = factor(rep(m$names, 3), levels = rev(m$names)),
    outcome = factor(rep(od_outcome_levels, each = m$K), levels = od_outcome_levels),
    p = pmax(c(m$zero, m$between, m$alone), 0))
  # label a segment only when the label fits inside it
  d$label <- ifelse(d$p >= 0.07, od_pct(d$p, 0), "")
  d$ink <- ifelse(d$outcome == od_outcome_levels[3], "white", od_ink)
  ggplot(d, aes(x = p, y = category, fill = outcome)) +
    geom_col(width = 0.66, colour = "white", linewidth = 0.7,
             position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = label, colour = ink), size = 3.8,
              position = position_stack(vjust = 0.5, reverse = TRUE)) +
    scale_fill_manual(NULL, values = setNames(c(od_absent, od_present, od_lead),
                                              od_outcome_levels)) +
    scale_colour_identity() +
    scale_x_continuous(labels = function(x) paste0(100 * x, "%"),
                       expand = expansion(0), breaks = seq(0, 1, 0.25)) +
    labs(x = "Probability", y = NULL) +
    theme_od() +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(colour = od_ink, size = rel(1.05)))
}

#' Density of y_k given 0 < y_k < 1 on a grid, in total or by the number of
#' categories present. Values far above the rest near 0 or 1 (where a Beta
#' shape parameter is below one and the density has no upper bound) are cut
#' off at a ceiling, and the panel says so.
od_density_data <- function(m, by_size = FALSE, n = 400) {
  x <- seq(0.001, 0.999, length.out = n)
  terms <- od_share_terms(m, x)
  if (!nrow(terms)) return(list(curve = terms, cap = data.frame(), never = m$names))
  k <- as.integer(terms$category)
  terms$density <- terms$density / m$between[k]
  group <- if (by_size) "size" else NULL
  curve <- aggregate(terms["density"], terms[c("category", "x", group)], sum)
  # ceiling per category: a little above the density away from the edges
  tot <- aggregate(density ~ category + x, curve, sum)
  edge_max <- function(keep) {
    v <- tapply(tot$density[keep], as.character(tot$category[keep]), max)
    v[cats]
  }
  cats <- as.character(unique(tot$category))
  ceiling_k <- edge_max(tot$x > 0.03 & tot$x < 0.97) * 1.25
  cap <- data.frame(category = factor(cats, levels = m$names),
                    ceiling = as.numeric(ceiling_k),
                    low = as.numeric(edge_max(tot$x < 0.03)) > ceiling_k,
                    high = as.numeric(edge_max(tot$x > 0.97)) > ceiling_k)
  list(curve = curve, cap = cap, never = m$names[m$between <= 1e-12])
}

plot_share_density <- function(m, by_size = FALSE, zoom = FALSE) {
  dd <- od_density_data(m, by_size, n = if (zoom) 1500 else 400)
  curve <- dd$curve
  cap <- dd$cap
  ncol <- min(m$K, 4)
  if (!nrow(curve)) {
    return(ggplot() + annotate("text", 0.5, 0.5, colour = od_ink2, size = 5,
                               label = "No category is ever present with another.") +
             theme_void())
  }
  # cut each category's curve off at its ceiling, stacking included
  curve$ceiling <- cap$ceiling[match(curve$category, cap$category)]
  if (by_size) {
    curve <- curve[order(curve$category, curve$x, curve$size), ]
    top <- ave(curve$density, curve$category, curve$x, FUN = cumsum)
    bottom <- top - curve$density
    curve$ymax <- pmin(top, curve$ceiling)
    curve$ymin <- pmin(bottom, curve$ceiling)
  } else {
    curve$ymin <- 0
    curve$ymax <- pmin(curve$density, curve$ceiling)
  }
  if (zoom) {
    # keep the part of each panel that holds all but 0.2% of the density
    tot <- aggregate(density ~ category + x, curve, sum)
    tot <- tot[order(tot$category, tot$x), ]
    tot$cdf <- ave(tot$density, tot$category, FUN = function(d) cumsum(d) / sum(d))
    lo <- tapply(tot$x[tot$cdf >= 0.001], tot$category[tot$cdf >= 0.001], min)
    hi <- tapply(tot$x[tot$cdf <= 0.999], tot$category[tot$cdf <= 0.999], max)
    k <- as.character(curve$category)
    curve <- curve[curve$x >= lo[k] - 0.002 & curve$x <= hi[k] + 0.002, ]
  }
  # the mean of y_k given 0 < y_k < 1
  mean_between <- colSums(m$prob * m$mu_A * (m$size >= 2)) / m$between
  means <- data.frame(category = factor(m$names, levels = m$names), mean = mean_between)
  means <- means[m$between > 1e-12, ]
  means$label <- paste("mean", formatC(means$mean, format = "f", digits = 2))
  rng <- aggregate(x ~ category, curve, range)
  rng <- data.frame(category = rng$category, lo = rng$x[, 1], hi = rng$x[, 2])
  means <- merge(means, rng)
  means$hjust <- ifelse(means$mean > means$lo + 0.6 * (means$hi - means$lo), 1.08, -0.08)
  # an arrow over a density cut off at the top of its panel
  edge <- merge(rng, cap)
  off <- rbind(
    data.frame(category = edge$category, x = edge$lo, ceiling = edge$ceiling)[edge$low, ],
    data.frame(category = edge$category, x = edge$hi, ceiling = edge$ceiling)[edge$high, ])
  never <- data.frame(category = factor(dd$never, levels = m$names))

  p <- ggplot(curve, aes(x = x)) +
    facet_wrap(~ category, ncol = ncol, scales = if (zoom) "free" else "free_y",
               drop = FALSE)
  if (by_size) {
    sizes <- sort(unique(curve$size))
    fills <- od_blues[round(seq(2, length(od_blues), length.out = max(m$K - 1, 2)))][seq_along(sizes)]
    p <- p +
      geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = factor(size),
                      group = interaction(category, size)),
                  colour = "white", linewidth = 0.25, outline.type = "upper") +
      scale_fill_manual("Categories present", values = setNames(fills, sizes))
  } else {
    p <- p +
      geom_ribbon(aes(ymin = 0, ymax = ymax, fill = category), alpha = 0.25) +
      geom_line(aes(y = ymax, colour = category), linewidth = 0.8) +
      scale_fill_manual(values = od_colors(m), guide = "none") +
      scale_colour_manual(values = od_colors(m), guide = "none")
  }
  p <- p +
    geom_vline(data = means, aes(xintercept = mean), colour = od_ink2,
               linewidth = 0.4, linetype = "22") +
    geom_text(data = means, aes(x = mean, y = Inf, label = label, hjust = hjust),
              vjust = 1.6, size = 3.4, colour = od_ink2)
  if (nrow(off)) {
    p <- p + geom_text(data = off, aes(x = x, y = ceiling), label = "\u2191",
                       vjust = -0.15, size = 5, colour = od_ink)
  }
  if (nrow(never)) {
    p <- p + geom_text(data = never, aes(x = 0.5, y = 0.5),
                       label = "never present\nwith another category",
                       size = 3.6, colour = od_ink2)
  }
  x_scale <- if (zoom) {
    scale_x_continuous(labels = function(x) sub("^0\\.", ".", format(x, drop0trailing = TRUE)),
                       expand = expansion(0.02))
  } else {
    scale_x_continuous(breaks = seq(0, 1, 0.25), labels = c("0", ".25", ".5", ".75", "1"),
                       limits = c(0, 1), expand = expansion(0.01))
  }
  p + x_scale +
    scale_y_continuous(expand = expansion(c(0, 0.12))) +
    labs(x = "Share of the category, y", y = "Density") +
    theme_od()
}

# ---- patterns -----------------------------------------------------------

od_pattern_table <- function(m, ind, top = 15) {
  o <- order(m$prob, decreasing = TRUE)
  keep <- head(o, top)
  rest <- setdiff(o, keep)
  d <- data.frame(pattern = m$labels[keep], od = m$prob[keep], ind = ind[keep],
                  b = keep)
  if (length(rest)) {
    d <- rbind(d, data.frame(pattern = sprintf("%d other patterns", length(rest)),
                             od = sum(m$prob[rest]), ind = sum(ind[rest]), b = NA))
  }
  d
}

plot_patterns <- function(m, ind, compare = TRUE, top = 15) {
  d <- od_pattern_table(m, ind, top)
  d$pattern <- factor(d$pattern, levels = rev(d$pattern))
  compare <- compare && !anyNA(ind)
  p <- ggplot(d, aes(y = pattern)) +
    geom_col(aes(x = od, fill = "Ordered Dirichlet"), width = 0.66)
  if (compare) {
    p <- p +
      geom_point(aes(x = ind, shape = "Independent presence with the same chances"),
                 size = 3.4, fill = "white", colour = od_ink, stroke = 0.9) +
      scale_shape_manual(NULL, values = 23)
  }
  p +
    scale_fill_manual(NULL, values = od_palette[1]) +
    scale_x_continuous(labels = function(x) paste0(100 * x, "%"),
                       expand = expansion(c(0, 0.04))) +
    labs(x = "Probability of the pattern", y = NULL) +
    guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    theme_od() +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(colour = od_ink))
}

# ---- latent utilities ---------------------------------------------------

gumbel_density <- function(x, loc = 0) exp(-(x - loc) - exp(-(x - loc)))

plot_utilities <- function(m) {
  x <- seq(min(m$theta) - 4, max(m$theta) + 7, length.out = 500)
  d <- data.frame(category = factor(rep(m$names, each = length(x)), levels = m$names),
                  x = rep(x, m$K),
                  density = unlist(lapply(m$theta, function(t) gumbel_density(x, t))))
  ggplot(d, aes(x = x, y = density, colour = category)) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(NULL, values = od_colors(m)) +
    scale_y_continuous(expand = expansion(c(0, 0.05))) +
    expand_limits(y = 0) +
    labs(x = expression(paste("Utility ", z[k] == theta[k] + epsilon[k])), y = "Density") +
    theme_od()
}

od_region_levels <- c("Absent", "Present", "Present, largest utility")

#' The latent logistic variable of each category, D_k = z_k - max_{j != k} z_j,
#' located at logit(P(largest utility)), split into the regions in which the
#' category is absent, present, and present with the largest utility
od_latent_data <- function(m, n = 400) {
  loc <- qlogis(m$lead)
  thr <- -m$cut
  lo <- min(loc - 6, thr - 1, -1)
  hi <- max(loc + 6, thr + 1, 1)
  grid <- seq(lo, hi, length.out = n)
  out <- list()
  for (k in seq_len(m$K)) {
    pieces <- list(
      list(region = "Absent", from = lo, to = thr[k]),
      list(region = "Present", from = thr[k], to = 0),
      list(region = "Present, largest utility", from = max(0, thr[k]), to = hi))
    for (pc in pieces) {
      if (pc$to <= pc$from) next
      xs <- c(pc$from, grid[grid > pc$from & grid < pc$to], pc$to)
      out[[length(out) + 1]] <- data.frame(
        k = k, region = pc$region, x = xs, density = dlogis(xs, loc[k]))
    }
  }
  d <- do.call(rbind, out)
  d$region <- factor(d$region, levels = od_region_levels)
  list(regions = d, loc = loc, thr = thr, lo = lo, hi = hi)
}

od_latent_strips <- function(m) {
  paste0(m$names, ":  present ", od_pct(m$presence_latent),
         ",  largest utility ", od_pct(m$lead))
}

plot_latent <- function(m) {
  ld <- od_latent_data(m)
  strips <- od_latent_strips(m)
  d <- ld$regions
  d$category <- factor(strips[d$k], levels = strips)
  x <- seq(ld$lo, ld$hi, length.out = 400)
  curve <- data.frame(category = factor(rep(strips, each = length(x)), levels = strips),
                      x = rep(x, m$K),
                      density = unlist(lapply(ld$loc, function(l) dlogis(x, l))))
  marks <- data.frame(category = factor(strips, levels = strips), thr = ld$thr,
                      label = paste0("\u2212c = ", od_num(ld$thr)),
                      hjust = ifelse(ld$thr > (ld$lo + ld$hi) / 2, 1.08, -0.08))
  ggplot(d, aes(x = x)) +
    geom_ribbon(aes(ymin = 0, ymax = density, fill = region,
                    group = interaction(category, region))) +
    geom_line(data = curve, aes(y = density), colour = od_ink, linewidth = 0.5) +
    geom_vline(xintercept = 0, colour = od_ink2, linewidth = 0.4) +
    geom_vline(data = marks, aes(xintercept = thr), colour = od_ink,
               linewidth = 0.6, linetype = "22") +
    geom_text(data = marks, aes(x = thr, y = Inf, label = label, hjust = hjust),
              vjust = 1.5, size = 3.5, colour = od_ink) +
    facet_wrap(~ category, ncol = if (m$K <= 3) 1 else 2) +
    scale_fill_manual(NULL, values = setNames(c(od_absent, od_present, od_lead),
                                              od_region_levels), drop = FALSE) +
    scale_y_continuous(expand = expansion(c(0, 0.18))) +
    labs(x = expression(paste(z[k] - max(z[j], j != k),
                              ":  utility minus the largest of the others")),
         y = "Density") +
    theme_od()
}

# ---- draws --------------------------------------------------------------

plot_draws <- function(m, draws, n_show = 40, sort = TRUE) {
  y <- draws$y[seq_len(n_show), , drop = FALSE]
  b <- draws$pattern[seq_len(n_show)]
  if (sort) {
    # most likely patterns first, then by the share of the largest category
    o <- order(-m$prob[b], b, -apply(y, 1, max))
    y <- y[o, , drop = FALSE]
  }
  d <- data.frame(draw = factor(rep(seq_len(n_show), m$K), levels = rev(seq_len(n_show))),
                  category = factor(rep(m$names, each = n_show), levels = m$names),
                  share = c(y))
  d <- d[d$share > 0, ]
  ggplot(d, aes(x = share, y = draw, fill = category)) +
    geom_col(width = 0.8, colour = "white", linewidth = 0.5,
             position = position_stack(reverse = TRUE)) +
    scale_fill_manual(NULL, values = od_colors(m)) +
    scale_x_continuous(labels = function(x) paste0(100 * x, "%"), expand = expansion(0)) +
    labs(x = "Share", y = NULL) +
    theme_od() +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
          plot.margin = margin(6, 18, 6, 14))
}

plot_ternary <- function(m, draws) {
  y <- draws$y
  h <- sqrt(3) / 2
  pts <- data.frame(px = y[, 2] + y[, 3] / 2, py = y[, 3] * h)
  pts <- pts[rowSums(y > 0) >= 2, ]
  tri <- data.frame(px = c(0, 1, 0.5, 0), py = c(0, 0, h, 0))
  pr <- function(cats) m$prob[sum(2^(cats - 1))]
  vert <- data.frame(px = c(0, 1, 0.5), py = c(0, 0, h), category = m$names)
  vlab <- data.frame(
    px = c(-0.04, 1.04, 0.5), py = c(-0.03, -0.03, h + 0.05),
    hjust = c(1, 0, 0.5), vjust = c(1, 1, 0),
    label = paste0(m$names, " only: ", od_pct(c(pr(1), pr(2), pr(3)))))
  elab <- data.frame(
    px = c(0.5, 0.25 - 0.075, 0.75 + 0.075), py = c(-0.075, h / 2 + 0.045, h / 2 + 0.045),
    angle = c(0, 60, -60),
    label = c(paste0("{y1, y2}: ", od_pct(pr(c(1, 2)))),
              paste0("{y1, y3}: ", od_pct(pr(c(1, 3)))),
              paste0("{y2, y3}: ", od_pct(pr(c(2, 3))))))
  ggplot() +
    geom_path(data = tri, aes(px, py), colour = od_axis, linewidth = 0.5) +
    geom_point(data = pts, aes(px, py), colour = od_ink, alpha = 0.22, size = 1.1,
               stroke = 0) +
    geom_point(data = vert, aes(px, py, fill = category), shape = 21, size = 4.5,
               colour = "white", stroke = 1) +
    geom_text(data = vlab, aes(px, py, label = label, hjust = hjust, vjust = vjust),
              size = 4, colour = od_ink) +
    geom_text(data = elab, aes(px, py, label = label, angle = angle),
              size = 3.8, colour = od_ink2) +
    scale_fill_manual(values = od_colors(m), guide = "none") +
    coord_equal(xlim = c(-0.3, 1.3), ylim = c(-0.12, h + 0.1), clip = "off") +
    theme_void()
}
