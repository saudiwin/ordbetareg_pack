#' Explore the Ordered Dirichlet Distribution Interactively
#'
#' Opens a Shiny app that shows how the parameters of the ordered Dirichlet
#' distribution, the response distribution of
#' `ordbetareg(family = "ordered_dirichlet")`, shape a composition. Sliders set
#' the number of categories (2 to 8), each category's linear predictor
#' \eqn{\theta_k} (the first category is the reference, with
#' \eqn{\theta_1 = 0}), each category's threshold \eqn{c_k}, and the
#' precision \eqn{\phi}. The app shows:
#'
#' * the distribution of each category's share: a point mass at 0 (absent), a
#'   point mass at 1 (the only category present), and a density between them;
#' * the probability of each pattern of present categories, compared with
#'   categories present independently of each other;
#' * the latent Gumbel utilities and, for each category, the logistic latent
#'   variable whose threshold decides whether it is present;
#' * compositions simulated from the distribution.
#'
#' The probabilities are exact, computed by the same code that fits the model.
#' See the vignette "Compositions with Zeros" for the model.
#'
#' The app needs the `shiny` and `bslib` packages.
#'
#' @param ... Passed to [shiny::runApp()], such as `launch.browser` or `port`.
#' @return The value of [shiny::runApp()], invisibly, once the app is closed.
#'   The function is called for its side effect of running the app.
#' @examples
#' if (interactive()) {
#'   explore_ordered_dirichlet()
#' }
#' @export
explore_ordered_dirichlet <- function(...) {
  needed <- c("shiny", "bslib")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("explore_ordered_dirichlet() needs the ",
         paste(missing, collapse = " and "),
         if (length(missing) > 1) " packages" else " package",
         ". Install with install.packages(",
         paste(deparse(missing), collapse = ""), ").", call. = FALSE)
  }
  app_dir <- system.file("shiny", "ordered_dirichlet", package = "ordbetareg")
  if (!nzchar(app_dir)) {
    stop("Could not find the app's files. Try reinstalling ordbetareg.",
         call. = FALSE)
  }
  invisible(shiny::runApp(app_dir, ...))
}
