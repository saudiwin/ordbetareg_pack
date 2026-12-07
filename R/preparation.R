#' Normalize Outcome/Response to \\[0,1\\] Interval
#'
#' This function takes a continuous (double) column of data and converts it
#' to have 0 as the lower bound and 1 as the upper bound.
#'
#' Beta regression can only be done with a response that is continuous with a
#' lower bound of 0 and an upper bound of 1. However, it is
#' straightforward to transform any lower and upper-bounded continuous
#' variable to the \\[0,1\\] interval. This function does the transformation
#' and saves the original bounds as attributes so that the bounds can be
#' reverse-transformed.
#'
#' @param outcome Any non-character vector. Factors will be converted
#' to numeric via coercion.
#' @param true_bounds Specify this parameter with the lower and upper bound
#'        if the observed min/max of the outcome should not be used. Useful when
#'        an upper or lower bound exists but the observed data is less than/more than
#'        that bound. The normalization function will respect these bounds.
#' @return A numeric vector with an upper bound of 1 and a lower bound of
#' 0. The original bounds are saved in the attributes "lower_bound" and
#' "upper_bound".
#' @examples
#' # set up arbitrary upper and lower-bounded vector
#' outcome <- runif(1000, min=-33, max=445)
#'
#' # normalize to \\[0,1\\]
#'
#' trans_outcome <- normalize(outcome=outcome)
#' summary(trans_outcome)
#'
#' # only works with numeric vectors and factors
#'
#'   try(normalize(outcome=c('a','b')))
#'
#' @export
normalize <- function(outcome,true_bounds=NULL) {

  if(is.character(outcome)) {

    stop("Please do not pass a character vector as a response/outcome.\nThat really doesn't make any sense.")

  }

  if(is.factor(outcome)) {

    message("Converting factor response variable to numeric.")

    outcome <- as.numeric(outcome)

  }

  if(is.na(min(outcome, na.rm=T)) || is.infinite(min(outcome, na.rm=T))) {

    stop("The vector does not have enough non-missing data.")

  }

  if(!is.null(true_bounds)) {

    min_out <- true_bounds[1]
    max_out <- true_bounds[2]
  } else {

    min_out <- min(outcome, na.rm=T)
    max_out <- max(outcome, na.rm=T)

    message(paste0("Normalizing using the observed bounds of ",min_out, " - ",
                 max_out,". If these are incorrect, please pass the bounds to use to the true_bounds parameter."))

  }

  trans_out <- (outcome - min_out) / (max_out - min_out)

  # handle values very close to 0

  attr(trans_out, "upper_bound") <- max_out
  attr(trans_out, "lower_bound") <- min_out

  return(trans_out)


}

#' Data columns of the ordered beta responses
#'
#' @return A character vector of column names, named by brms response name
#'   (`""` for a univariate model).
#' @noRd
.response_columns <- function(formula) {
  forms <- .ordbeta_forms(formula)
  cols <- vapply(forms, function(f) all.vars(f$formula)[1], character(1))
  names(cols) <- if (inherits(formula, "mvbrmsformula")) names(forms) else ""
  cols
}

#' Normalize every ordered beta response in a data frame to the 0-1 interval
#'
#' @param true_bounds `NULL`, one `c(lower, upper)` used for every response,
#'   or a list of them named by column.
#' @return A list with the updated `data` and the `bounds` of each response,
#'   named like `cols`.
#' @noRd
.normalize_responses <- function(data, cols, true_bounds = NULL) {
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols)) {
    stop("Response variable(s) not found in the data: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  bounds <- vector("list", length(cols))
  names(bounds) <- names(cols)
  for (k in seq_along(cols)) {
    col <- cols[[k]]
    tb <- if (is.list(true_bounds)) true_bounds[[col]] else true_bounds
    y <- data[[col]]
    if (!all(y >= 0 & y <= 1, na.rm = TRUE)) {
      y <- normalize(y, true_bounds = tb)
    } else {
      attr(y, "lower_bound") <- 0
      attr(y, "upper_bound") <- 1
    }
    data[[col]] <- y
    bounds[[k]] <- list(lower = attr(y, "lower_bound"),
                        upper = attr(y, "upper_bound"))
  }
  list(data = data, bounds = bounds)
}

#' Resolve the `dv` argument of the plotting functions
#'
#' Accepts either the data column name (e.g. `Y_2`) or the brms response name
#' (e.g. `Y2`, which brms derives by removing `_` and `.`).
#' @return A list with `resp` (for brms' `resp` argument), `col` (the column
#'   in `model$data`) and `key` (the name used in `model$lower_bound` and
#'   `model$upper_bound`; `NULL` for univariate models).
#' @noRd
.resolve_dv <- function(model, dv = NULL) {
  .stop_if_composition(model)
  if (!inherits(model$formula, "mvbrmsformula")) {
    return(list(resp = NULL, col = names(model$data)[1], key = NULL))
  }
  cols <- .response_columns(model$formula)
  if (is.null(dv)) {
    if (length(cols) == 1) {
      return(list(resp = names(cols), col = cols[[1]], key = names(cols)))
    }
    stop("This model has several ordered beta responses; set `dv` to one of: ",
         paste(cols, collapse = ", "), call. = FALSE)
  }
  resp <- if (dv %in% names(cols)) dv else names(cols)[match(dv, cols)]
  if (is.na(resp)) {
    stop("`dv` must name an ordered beta response in the model: ",
         paste(cols, collapse = ", "), call. = FALSE)
  }
  list(resp = resp, col = cols[[resp]], key = resp)
}

#' Response bound for a resolved dv
#' @noRd
.dv_bound <- function(bound, d) {
  if (is.null(d$key)) bound else bound[[d$key]]
}
