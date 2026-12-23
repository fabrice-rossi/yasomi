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
#' The indicators of the factors of a `coding` are never scaled column by
#' column: their centres and scales come from the coding of the factors of
#' the specification (see `indicator_scaling()`), whatever `scaling`.
#'
#' @param data a numeric matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param scaling `"none"`, `"centre"` or `"unit_variance"`.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`.
#' @returns `data_scaling()` returns `NULL` for `"none"` without indicators
#'   to weigh, otherwise a list with components `centre` and `scale` (all
#'   ones for `"centre"`), named by the variables. `apply_scaling()` returns
#'   the scaled matrix, or `data` itself when `scaling` is `NULL`.
#' @noRd
data_scaling <- function(data, weights, scaling, coding = NULL) {
  indicators <- indicator_columns(coding)
  none <- is.null(scaling) || scaling == "none"
  if (none && length(indicators) == 0L) {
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
  deviations <- sweep(values, 2, centre)^2 * observed
  normalised <- sweep(column_weights, 2, totals, "/")
  correction <- 1 - colSums(normalised^2)
  variances <- colSums(normalised * deviations) / correction
  scale <- rep(1, ncol(data))
  if (identical(scaling, "unit_variance")) {
    usable <- is.finite(variances) & variances > 0
    scale[usable] <- sqrt(variances[usable])
  }
  result <- list(
    centre = if (none) rep(0, ncol(data)) else centre, scale = scale
  )
  for (indices in indicators) {
    weighted <- indicator_scaling(indices, centre, variances, coding$factors)
    result$centre[indices] <- weighted$centre
    result$scale[indices] <- weighted$scale
  }
  names(result$centre) <- names(result$scale) <- colnames(data)
  result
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
    } else if (data_type(data) == "reduced") {
      "Use {.code scaling = \"none\"}, and scale the data before
       {.fn reduced_data}."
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
