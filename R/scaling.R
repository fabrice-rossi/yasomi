#' Scaling of vector data
#'
#' `data_scaling()` estimates the centres and the scales of the variables
#' given by the `scaling` argument of [som_model()]; `apply_scaling()`
#' applies them to data.
#'
#' The centres are the weighted means of the variables. The scales are their
#' weighted standard deviations, with the correction of unbiased weighted
#' (co)variances of [stats::cov.wt()]: without weights, they are those of
#' [scale()]. A constant variable is only centred. Missing values are
#' ignored, variable by variable.
#'
#' @param data a numeric matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param scaling `"none"`, `"centre"` or `"unit_variance"`.
#' @returns `data_scaling()` returns `NULL` for `"none"`, otherwise a list
#'   with components `centre` and `scale` (all ones for `"centre"`), named
#'   by the variables. `apply_scaling()` returns the scaled matrix, or
#'   `data` itself when `scaling` is `NULL`.
#' @noRd
data_scaling <- function(data, weights, scaling) {
  if (is.null(scaling) || scaling == "none") {
    return(NULL)
  }
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  observed <- !is.na(data)
  values <- data
  values[!observed] <- 0
  column_weights <- weights * observed
  totals <- colSums(column_weights)
  centre <- colSums(column_weights * values) / totals
  scale <- rep(1, ncol(data))
  if (scaling == "unit_variance") {
    deviations <- sweep(values, 2, centre)^2 * observed
    normalised <- sweep(column_weights, 2, totals, "/")
    correction <- 1 - colSums(normalised^2)
    variances <- colSums(normalised * deviations) / correction
    usable <- is.finite(variances) & variances > 0
    scale[usable] <- sqrt(variances[usable])
  }
  names(centre) <- names(scale) <- colnames(data)
  list(centre = centre, scale = scale)
}

#' @rdname data_scaling
#' @param scaling for `apply_scaling()` and `undo_scaling()`, the result of
#'   `data_scaling()`.
#' @noRd
apply_scaling <- function(data, scaling) {
  if (is.null(scaling)) {
    return(data)
  }
  sweep(sweep(data, 2, scaling$centre), 2, scaling$scale, "/")
}

#' @rdname data_scaling
#' @returns `undo_scaling()` returns scaled data (or prototypes) in the
#'   original units.
#' @noRd
undo_scaling <- function(data, scaling) {
  if (is.null(scaling)) {
    return(data)
  }
  sweep(sweep(data, 2, scaling$scale, "*"), 2, scaling$centre, "+")
}

#' Refuse the scaling of data that are not vectors
#'
#' @param model a SOM specification, or a list with a component `scaling`.
#' @param data the data, prepared by `prepare_data()`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_scaling <- function(model, data, call = rlang::caller_env()) {
  vectors <- data_type(data) == "numerical"
  if (!vectors && !identical(model$scaling, "none")) {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(data_type(data))
    hint <- if (data_type(data) == "kernel") {
      "Use {.code scaling = \"none\"}, or normalise a kernel with
       {.code as_kernel_matrix(cosine = TRUE)}."
    } else {
      "Use {.code scaling = \"none\"}."
    }
    # nolint next: object_usage_linter. Used in a cli message.
    scaling <- model$scaling
    cli::cli_abort(
      c("Only vector data can be scaled",
        "x" = "{.arg scaling} is {.val {scaling}}, but the data are
          {what}.",
        "i" = hint
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}
