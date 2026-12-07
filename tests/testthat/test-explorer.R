# The ordered Dirichlet explorer, explore_ordered_dirichlet(): its files, its
# computations and its server

app_dir <- system.file("shiny", "ordered_dirichlet", package = "ordbetareg")

# the app's helper functions, without attaching anything
app_helpers <- function() {
  env <- new.env()
  for (f in list.files(file.path(app_dir, "R"), full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  env
}

test_that("the app's files are installed", {
  expect_true(file.exists(file.path(app_dir, "app.R")))
  expect_true(file.exists(file.path(app_dir, "about.html")))
  expect_true(file.exists(file.path(app_dir, "R", "od_model.R")))
})

test_that("the app's computations are consistent with the model", {
  app <- app_helpers()
  cases <- list(
    list(theta = c(0, 1.5, -1), cut = c(2, 2, 2), phi = 10),
    # negative thresholds, so the empty pattern is possible
    list(theta = c(0, 1, -0.5, 0.3), cut = c(1.5, -0.6, -0.3, 1), phi = 8),
    # two categories whose thresholds sum to less than zero, never together
    list(theta = c(0, 0.5, 0.2), cut = c(1, -1.2, 2), phi = 4)
  )
  for (cs in cases) {
    m <- app$od_model(cs$theta, cs$cut, cs$phi)
    expect_equal(sum(m$prob), 1)
    # before conditioning on a category being present, presence is a binary
    # logit with location logit(pi_k) and cutpoint -cut_k
    expect_equal(unname(m$presence), unname(m$presence_latent / (1 - m$empty)))
    # the density terms integrate to P(0 < y_k < 1), and adding the point
    # mass at 1 gives the expected share
    terms <- app$od_share_terms(m, 0.5)
    for (k in seq_len(m$K)) {
      sub <- terms[terms$category == m$names[k], ]
      area <- sum(vapply(unique(sub$pattern), function(p) {
        b <- match(p, m$labels)
        a <- cs$phi * m$mu_A[b, k]
        m$prob[b] * stats::integrate(function(x) stats::dbeta(x, a, cs$phi - a),
                                     0, 1)$value
      }, numeric(1)))
      expect_equal(area, unname(m$between[k]), tolerance = 1e-6)
      expect_equal(sum(m$prob * m$mu_A[, k] * (m$size >= 2)) + unname(m$alone[k]),
                   unname(m$expected[k]))
    }
    # simulated compositions match the probabilities
    set.seed(1)
    n <- 2e4
    d <- app$od_draw(m, n)
    expect_lt(max(abs(tabulate(d$pattern, length(m$prob)) / n - m$prob)),
              4 * sqrt(0.25 / n))
    expect_lt(max(abs(colMeans(d$y) - m$expected)), 0.02)
    # independent presence with the same chances of being present
    ind <- app$od_independent(m)
    if (!anyNA(ind)) {
      expect_equal(sum(ind), 1)
      expect_equal(unname(colSums(ind * m$patterns)), unname(m$presence),
                   tolerance = 1e-8)
    }
  }
  # two categories: the ordered beta with cutpoints k1 = -cut_2 and k2 = cut_1
  m <- app$od_model(c(0, 0.7), c(1.5, 1), 5)
  expect_equal(unname(m$prob[1]), 1 - plogis(0.7 + 1))   # y = 0, only y1 present
  expect_equal(unname(m$prob[2]), plogis(0.7 - 1.5))     # y = 1, only y2 present
})

test_that("the app's server computes every output", {
  skip_on_cran()
  skip_if_not_installed("shiny", "1.7.0")
  skip_if_not_installed("bslib", "0.6.0")
  app <- app_helpers()
  outs <- c("outcomes_plot", "density_plot", "summary_table", "patterns_plot",
            "patterns_table", "utilities_plot", "latent_plot", "draws_plot",
            "softmax_note", "theta_ui", "cut_ui", "density_readout",
            "patterns_readout", "latent_readout")
  render_all <- function(output, extra = character()) {
    for (o in c(outs, extra)) expect_no_error(output[[o]])
  }
  shiny::testServer(shiny::shinyAppDir(app_dir), {
    # the vignette's example
    session$setInputs(K = 3, phi = 10, same_cut = FALSE, cut_all = 2,
                      by_size = FALSE, zoom = FALSE, compare = TRUE,
                      sort_draws = TRUE, redraw = 0, preset = "",
                      theta2 = 1.5, theta3 = -1, cut1 = 2, cut2 = 2, cut3 = 2)
    session$elapse(500)
    m <- model()
    expect_equal(m$K, 3)
    expect_equal(unname(m$prob[3]), 0.334, tolerance = 0.002)   # {y1, y2}
    render_all(output)
    session$setInputs(density_hover = list(x = 0.2, y = 1, panelvar1 = "y1"),
                      patterns_hover = list(x = 0.1, y = 7),
                      latent_hover = list(x = -1, y = 0.1,
                                          panelvar1 = app$od_latent_strips(m)[2]))
    expect_match(as.character(output$patterns_readout$html), "\\{")

    # a preset with more categories, then growing and shrinking K
    session$setInputs(preset = "many")
    expect_length(state$theta, 6)
    session$setInputs(K = 6, phi = 15, preset = "", theta2 = 0.5,
                      theta3 = -0.5, theta4 = 1, theta5 = -1, theta6 = -2,
                      cut1 = 2.5, cut2 = 2.5, cut3 = 2.5, cut4 = 2.5,
                      cut5 = 2.5, cut6 = 2.5)
    session$elapse(500)
    expect_equal(model()$K, 6)
    render_all(output)
    session$setInputs(K = 8)
    expect_length(state$theta, 8)
    session$setInputs(theta7 = 0, theta8 = 0, cut7 = 2.5, cut8 = 2.5)
    session$elapse(500)
    expect_equal(model()$K, 8)
    render_all(output)

    # a negative threshold, which allows the empty pattern
    session$setInputs(preset = "exclusive")
    session$setInputs(K = 3, phi = 8, preset = "", theta2 = 0.5, theta3 = 0.2,
                      cut1 = 1, cut2 = -1.2, cut3 = 2)
    session$elapse(500)
    m <- model()
    expect_equal(unname(m$prob[3]), 0)   # y1 and y2 are never present together
    expect_gt(m$empty, 0)
    render_all(output, c("empty_note", "ternary_plot", "ternary_interior"))
  })
})

test_that("explore_ordered_dirichlet() finds the app", {
  expect_true(nzchar(app_dir))
  expect_true(is.function(explore_ordered_dirichlet))
})
