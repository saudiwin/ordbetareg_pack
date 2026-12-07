# Ordered Dirichlet explorer, launched by ordbetareg::explore_ordered_dirichlet()
#
# The model code is in R/od_model.R and the plots in R/od_plots.R (Shiny
# sources both). tests/testthat/test-explorer.R in the package's source tests
# them.

library(shiny)
library(bslib)
library(ggplot2)

presets <- list(
  vignette = list(label = "Vignette example: three categories",
                  theta = c(0, 1.5, -1), cut = c(2, 2, 2), phi = 10),
  ordbeta = list(label = "Two categories: the ordered beta",
                 theta = c(0, 0.7), cut = c(1.5, 1), phi = 5),
  rare = list(label = "One common and two rare categories",
              theta = c(0, 1.5, -2, -3), cut = c(3, 3, 3, 3), phi = 20),
  exclusive = list(label = "A negative threshold: y1 and y2 never together",
                   theta = c(0, 0.5, 0.2), cut = c(1, -1.2, 2), phi = 8),
  many = list(label = "Six categories",
              theta = c(0, 0.5, -0.5, 1, -1, -2), cut = rep(2.5, 6), phi = 15)
)
preset_choices <- setNames(names(presets), vapply(presets, `[[`, "", "label"))

or_default <- function(x, default) if (is.null(x)) default else x

slider_theta <- function(k, value) {
  sliderInput(paste0("theta", k), paste0("θ for y", k), min = -5, max = 5,
              value = value, step = 0.1, ticks = FALSE)
}
slider_cut <- function(k, value) {
  sliderInput(paste0("cut", k), paste0("Threshold for y", k), min = -3, max = 8,
              value = value, step = 0.1, ticks = FALSE)
}
note <- function(...) p(class = "small text-muted mb-2", ...)

# a card whose plot sets its own height
plot_card <- function(title, ..., controls = NULL) {
  card(
    card_header(class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
                span(class = "fw-semibold", title), controls),
    card_body(fillable = FALSE, ...)
  )
}
inline_check <- function(id, label, value = FALSE) {
  div(class = "mb-n3", checkboxInput(id, label, value))
}

ui <- page_sidebar(
  title = "Ordered Dirichlet explorer",
  fillable = FALSE,
  theme = bs_theme(
    version = 5, primary = "#257de0",
    base_font = font_collection("system-ui", "-apple-system", "Segoe UI", "Roboto",
                                "sans-serif"),
    "font-size-base" = "0.95rem"
  ),
  tags$head(tags$style(HTML("
    .table { font-variant-numeric: tabular-nums; }
    .readout { min-height: 2.6em; }
    .accordion-button { font-weight: 600; }
  "))),
  sidebar = sidebar(
    width = 340,
    selectInput("preset", "Load an example",
                choices = c("Choose an example" = "", preset_choices)),
    sliderInput("K", "Number of categories", min = 2, max = 8, value = 3, step = 1,
                ticks = FALSE),
    sliderInput("phi", "Precision φ of the shares", min = 0.5, max = 100,
                value = 10, step = 0.5, ticks = FALSE),
    accordion(
      multiple = TRUE,
      open = TRUE,
      accordion_panel(
        "Linear predictors θ",
        note("y1 is the reference, with θ = 0. The chance that a category has the",
             "largest utility is softmax(θ):"),
        uiOutput("softmax_note"),
        uiOutput("theta_ui")
      ),
      accordion_panel(
        "Thresholds c",
        note("A category is present when its utility trails the largest of the others",
             "by less than its threshold. A negative threshold means it must lead the",
             "others by more than −c. Two categories whose thresholds add up to 0",
             "or less are never present together."),
        checkboxInput("same_cut", "Same threshold for every category", FALSE),
        conditionalPanel(
          "input.same_cut",
          sliderInput("cut_all", "Threshold for every category", min = -3, max = 8,
                      value = 2, step = 0.1, ticks = FALSE)
        ),
        conditionalPanel("!input.same_cut", uiOutput("cut_ui"))
      )
    )
  ),

  uiOutput("empty_note"),
  navset_underline(
    id = "tab",

    nav_panel(
      "Shares",
      plot_card(
        "How often each share is 0, 1, or in between",
        note("A share is 0 when the category is absent and 1 when it is the only",
             "category present. Otherwise the categories present split the total",
             "through a Dirichlet distribution."),
        plotOutput("outcomes_plot", height = "auto")
      ),
      plot_card(
        "Density of each share when it is between 0 and 1",
        controls = div(class = "d-flex flex-wrap gap-3",
                       inline_check("by_size", "Split by number of categories present"),
                       inline_check("zoom", "Zoom each panel")),
        note("Given the categories present, a share follows a beta distribution, the",
             "margin of the Dirichlet over them. Each curve is the mixture of these beta",
             "densities over the patterns that include the category, weighted by",
             "their probabilities. Each panel has its own vertical scale; an arrow",
             "marks a density that rises past the top of the panel."),
        plotOutput("density_plot", height = "auto",
                   hover = hoverOpts("density_hover", delay = 60, delayType = "throttle")),
        div(class = "readout", uiOutput("density_readout"))
      ),
      card(
        card_header(span(class = "fw-semibold", "Summary by category")),
        card_body(fillable = FALSE,
                  tableOutput("summary_table"),
                  note("Largest utility is softmax(θ). Expected share sums over the",
                       "patterns, so it differs from softmax(θ) when there are zeros."))
      )
    ),

    nav_panel(
      "Patterns",
      plot_card(
        "Which categories are present together",
        controls = inline_check("compare", "Compare with independent presence", TRUE),
        note("The probability of each set of categories being present. The diamonds",
             "give the probabilities if each category were present independently",
             "with the same chance of being present as here."),
        plotOutput("patterns_plot", height = "auto",
                   hover = hoverOpts("patterns_hover", delay = 60, delayType = "throttle")),
        div(class = "readout", uiOutput("patterns_readout"))
      ),
      card(
        card_header(span(class = "fw-semibold", "All patterns")),
        card_body(fillable = FALSE,
                  div(style = "max-height: 360px; overflow-y: auto;",
                      tableOutput("patterns_table")))
      )
    ),

    nav_panel(
      "Latent utilities",
      plot_card(
        "Utilities: θ plus a standard Gumbel error",
        note("Each category's utility is its linear predictor plus an independent",
             "standard Gumbel error. The category with the largest utility is always",
             "present when its threshold is 0 or more."),
        plotOutput("utilities_plot", height = "auto")
      ),
      plot_card(
        "Presence as a logistic latent variable",
        note("A category's utility minus the largest of the others has a logistic",
             "distribution located at logit(softmax(θ)). The category is present",
             "when this variable is above −c (dashed line) and has the largest",
             "utility when it is above 0. So the chance of being present is",
             "logit⁻¹(logit(softmax(θ)) + c), a binary logit."),
        uiOutput("latent_empty_note"),
        plotOutput("latent_plot", height = "auto",
                   hover = hoverOpts("latent_hover", delay = 60, delayType = "throttle")),
        div(class = "readout", uiOutput("latent_readout"))
      )
    ),

    nav_panel(
      "Draws",
      plot_card(
        "Compositions drawn from the model",
        controls = div(class = "d-flex flex-wrap align-items-center gap-3",
                       inline_check("sort_draws", "Sort by pattern", TRUE),
                       actionButton("redraw", "New draws", class = "btn-sm btn-outline-primary")),
        note("Forty compositions drawn from the model, one bar each. A missing color is",
             "a category with a share of exactly 0."),
        plotOutput("draws_plot", height = "auto")
      ),
      conditionalPanel(
        "input.K == 3",
        plot_card(
          "2,000 draws on the simplex",
          note("Each point is a composition. Inside the triangle all three categories",
               "are present; on an edge one share is 0; at a corner only one category",
               "is present. The labels give the exact probability of each pattern."),
          uiOutput("ternary_interior"),
          plotOutput("ternary_plot", height = "520px")
        )
      )
    ),

    nav_panel(
      "About",
      card(card_body(fillable = FALSE, withMathJax(includeHTML("about.html"))))
    )
  )
)

server <- function(input, output, session) {

  state <- reactiveValues(theta = presets$vignette$theta, cut = presets$vignette$cut,
                          version = 0)

  # links can open a tab and an example: ?tab=Patterns&preset=many
  observeEvent(session$clientData$url_search, {
    q <- parseQueryString(session$clientData$url_search)
    if (!is.null(q$preset) && q$preset %in% names(presets)) {
      updateSelectInput(session, "preset", selected = q$preset)
    }
    if (!is.null(q$tab)) nav_select("tab", q$tab)
  }, once = TRUE)

  # the parameters as the sliders have them (state fills in sliders not yet drawn)
  current <- function() {
    K <- length(state$theta)
    theta <- c(0, vapply(seq_len(K)[-1], function(k)
      or_default(input[[paste0("theta", k)]], state$theta[k]), numeric(1)))
    cut <- vapply(seq_len(K), function(k)
      or_default(input[[paste0("cut", k)]], state$cut[k]), numeric(1))
    list(theta = theta, cut = cut)
  }

  output$theta_ui <- renderUI({
    state$version
    th <- isolate(state$theta)
    tagList(lapply(seq_along(th)[-1], function(k) slider_theta(k, th[k])))
  })
  output$cut_ui <- renderUI({
    state$version
    ct <- isolate(state$cut)
    tagList(lapply(seq_along(ct), function(k) slider_cut(k, ct[k])))
  })

  # change the number of categories, keeping the values already set
  observeEvent(input$K, {
    old <- current()
    n <- length(old$theta)
    K <- input$K
    if (K == n) return()
    keep <- seq_len(min(K, n))
    state$theta <- c(old$theta[keep], rep(0, max(K - n, 0)))
    state$cut <- c(old$cut[keep], rep(old$cut[n], max(K - n, 0)))
    state$version <- state$version + 1
  }, ignoreInit = TRUE)

  observeEvent(input$preset, {
    req(nzchar(input$preset))
    p <- presets[[input$preset]]
    state$theta <- p$theta
    state$cut <- p$cut
    state$version <- state$version + 1
    updateSliderInput(session, "K", value = length(p$theta))
    updateSliderInput(session, "phi", value = p$phi)
    updateCheckboxInput(session, "same_cut", value = FALSE)
    updateSelectInput(session, "preset", selected = "")
  })

  params <- reactive({
    p <- current()
    if (isTRUE(input$same_cut)) p$cut <- rep(input$cut_all, length(p$theta))
    p$phi <- input$phi
    p
  })
  params_d <- debounce(params, 150)
  model <- reactive({
    p <- params_d()
    od_model(p$theta, p$cut, p$phi)
  })
  independent <- reactive(od_independent(model()))
  draws <- reactive({
    input$redraw
    od_draw(model(), 2000)
  })

  output$softmax_note <- renderUI({
    m <- model()
    note(paste(m$names, od_pct(m$lead, 0), collapse = ",  "))
  })

  output$empty_note <- renderUI({
    m <- model()
    if (m$empty < 5e-4) return(NULL)
    div(class = "alert alert-secondary py-2 small",
        sprintf(paste("With these thresholds, no category is present %s of the time.",
                      "The model conditions on at least one being present, so every",
                      "probability shown divides by %s."),
                od_pct(m$empty), od_num(1 - m$empty, 3)))
  })

  # ---- shares ----
  output$outcomes_plot <- renderPlot(plot_outcomes(model()), res = 96,
                                     height = function() 100 + 50 * model()$K)

  density_rows <- function(K) ceiling(K / min(K, 4))
  output$density_plot <- renderPlot(
    plot_share_density(model(), by_size = isTRUE(input$by_size), zoom = isTRUE(input$zoom)),
    height = function() 80 + 260 * density_rows(model()$K) + 40 * isTRUE(input$by_size),
    res = 96
  )

  output$density_readout <- renderUI({
    h <- input$density_hover
    if (is.null(h) || is.null(h$panelvar1)) {
      return(note("Point at a curve to see its value and the patterns it comes from."))
    }
    m <- model()
    k <- match(h$panelvar1, m$names)
    if (is.na(k) || h$x <= 0 || h$x >= 1 || m$between[k] <= 0) return(NULL)
    terms <- od_share_terms(m, h$x)
    terms <- terms[terms$category == m$names[k] & terms$density > 0, ]
    terms <- terms[order(-terms$density), ]
    parts <- head(terms[terms$density >= 0.005 * sum(terms$density), ], 4)
    from <- paste(sprintf("%s %s", parts$pattern, od_pct(parts$density / sum(terms$density), 0)),
                  collapse = ", ")
    rest <- 1 - sum(parts$density) / sum(terms$density)
    if (rest >= 0.005) from <- paste0(from, ", others ", od_pct(rest, 0))
    p(class = "small mb-0",
      strong(sprintf("%s = %s", m$names[k], od_num(h$x, 3)), .noWS = "after"),
      sprintf(": density %s given 0 < %s < 1. Patterns: %s.",
              od_num(sum(terms$density) / m$between[k], 2), m$names[k], from))
  })

  output$summary_table <- renderTable({
    m <- model()
    data.frame(
      Category = m$names,
      "θ" = od_num(m$theta),
      "Threshold c" = od_num(m$cut),
      "Largest utility" = od_pct(m$lead),
      "Present" = od_pct(m$presence),
      "y = 0" = od_pct(m$zero),
      "0 < y < 1" = od_pct(m$between),
      "y = 1" = od_pct(m$alone),
      "Expected share" = formatC(m$expected, format = "f", digits = 3),
      check.names = FALSE)
  }, align = "lrrrrrrrr", hover = TRUE, spacing = "s", width = "100%")

  # ---- patterns ----
  pattern_rows <- reactive(od_pattern_table(model(), independent()))
  output$patterns_plot <- renderPlot(
    plot_patterns(model(), independent(), compare = isTRUE(input$compare)),
    height = function() 100 + 34 * nrow(pattern_rows()),
    res = 96
  )

  output$patterns_readout <- renderUI({
    h <- input$patterns_hover
    d <- pattern_rows()
    if (is.null(h)) return(note("Point at a bar to read its probabilities."))
    i <- nrow(d) + 1 - round(h$y)
    if (i < 1 || i > nrow(d)) return(NULL)
    ind <- if (anyNA(d$ind)) "" else
      sprintf("; with independent presence %s (%s times as likely here)",
              od_pct(d$ind[i]), od_num(d$od[i] / d$ind[i], 2))
    p(class = "small mb-0", strong(d$pattern[i], .noWS = "after"), sprintf(": %s%s.", od_pct(d$od[i]), ind))
  })

  output$patterns_table <- renderTable({
    m <- model()
    ind <- independent()
    o <- order(m$prob, decreasing = TRUE)
    out <- data.frame(Pattern = m$labels[o], "Categories present" = as.integer(m$size[o]),
                      "Ordered Dirichlet" = od_pct(m$prob[o], 2), check.names = FALSE)
    if (!anyNA(ind)) {
      out[["Independent presence"]] <- od_pct(ind[o], 2)
      out[["Ratio"]] <- od_num(m$prob[o] / ind[o], 2)
    }
    out
  }, align = "l", hover = TRUE, spacing = "s", width = "100%")

  # ---- latent utilities ----
  output$utilities_plot <- renderPlot(plot_utilities(model()), height = 320, res = 96)

  output$latent_plot <- renderPlot(
    plot_latent(model()),
    height = function() {
      K <- model()$K
      80 + 190 * if (K <= 3) K else ceiling(K / 2)
    },
    res = 96
  )

  output$latent_empty_note <- renderUI({
    m <- model()
    if (m$empty < 5e-4) return(NULL)
    note(sprintf(paste("The chances in the panel titles are before conditioning on at",
                       "least one category being present (no category is present %s",
                       "of the time)."), od_pct(m$empty)))
  })

  output$latent_readout <- renderUI({
    h <- input$latent_hover
    if (is.null(h) || is.null(h$panelvar1)) {
      return(note("Point at a panel to read the chance that the latent variable is above that value."))
    }
    m <- model()
    k <- match(h$panelvar1, od_latent_strips(m))
    if (is.na(k)) return(NULL)
    above <- plogis(h$x, qlogis(m$lead[k]), lower.tail = FALSE)
    p(class = "small mb-0", strong(m$names[k], .noWS = "after"),
      sprintf(": the utility minus the largest of the others is above %s with probability %s.",
              od_num(h$x, 2), od_pct(above)))
  })

  # ---- draws ----
  output$draws_plot <- renderPlot(
    plot_draws(model(), draws(), n_show = 40, sort = isTRUE(input$sort_draws)),
    height = 720, res = 96
  )
  output$ternary_plot <- renderPlot({
    req(model()$K == 3)
    plot_ternary(model(), draws())
  }, res = 96)
  output$ternary_interior <- renderUI({
    m <- model()
    req(m$K == 3)
    note(sprintf("All three present (the points inside): %s.", od_pct(m$prob[7])))
  })
}

shinyApp(ui, server)
