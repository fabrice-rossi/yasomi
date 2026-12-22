## Validation of the arguments, with cli error messages. The generic checks
## follow those of blvim. Errors on incompatible dimensions have class
## "yasomi_error_dimension", errors on features not available for a type of
## data or of map "yasomi_error_unsupported", and errors on computations
## that need the training data when they were not kept
## "yasomi_error_missing_data".

#' Describe a wrong value in an error bullet
#'
#' Gives the cli template of the `"x"` bullet of an error message that shows
#' a wrong value: the value itself when it is a short atomic vector, its type
#' otherwise. The template refers to the variables `arg` (the name of the
#' argument) and `value` (its value), which must exist in the environment
#' where the message is interpolated.
#'
#' @param value the wrong value.
#' @returns A character string, a cli template.
#' @noRd
wrong_value_bullet <- function(value) {
  atomic <- is.numeric(value) || is.logical(value) || is.character(value)
  short_atomic <- atomic && length(value) >= 1L && length(value) <= 5L
  if (short_atomic) {
    "{.arg {arg}} is {.val {value}}."
  } else {
    "{.arg {arg}} is {.obj_type_friendly {value}}."
  }
}

#' Check a flag
#'
#' Checks that a value is `TRUE` or `FALSE` (see [rlang::is_bool()]).
#'
#' @param value the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   value is not a flag).
#' @noRd
check_flag <- function(value, arg = rlang::caller_arg(value),
                       call = rlang::caller_env()) {
  if (!rlang::is_bool(value)) {
    cli::cli_abort(
      c("{.arg {arg}} must be {.code TRUE} or {.code FALSE}",
        "x" = wrong_value_bullet(value)
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check a number
#'
#' Checks that a value is a single finite number, non negative or positive.
#'
#' @param value the value to check.
#' @param positive whether the value must be positive (non negative
#'   otherwise).
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   value is not a valid number).
#' @noRd
check_number <- function(value, positive = FALSE,
                         arg = rlang::caller_arg(value),
                         call = rlang::caller_env()) {
  valid <- is.numeric(value) && length(value) == 1L && is.finite(value) &&
    (if (positive) value > 0 else value >= 0)
  if (!valid) {
    cli::cli_abort(
      c(
        if (positive) {
          "{.arg {arg}} must be a positive number"
        } else {
          "{.arg {arg}} must be a non-negative number"
        },
        "x" = wrong_value_bullet(value)
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check a count
#'
#' Checks that a value is a single positive whole number.
#'
#' @param value the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   value is not a positive whole number).
#' @noRd
check_count <- function(value, arg = rlang::caller_arg(value),
                        call = rlang::caller_env()) {
  if (!(rlang::is_scalar_integerish(value, finite = TRUE) && value >= 1)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a positive integer",
        "x" = wrong_value_bullet(value)
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check a prior structure
#'
#' @param grid the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   value is not an object of class `"som_grid"`).
#' @noRd
check_som_grid <- function(grid, arg = rlang::caller_arg(grid),
                           call = rlang::caller_env()) {
  if (!inherits(grid, "som_grid")) {
    cli::cli_abort(
      c("{.arg {arg}} must be a prior structure created by {.fn som_grid}",
        "x" = "{.arg {arg}} is {.obj_type_friendly {grid}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check a fitted map
#'
#' @param object the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   value is not a fitted map, an object of class `"som_fit"`).
#' @noRd
check_som_fit <- function(object, arg = rlang::caller_arg(object),
                          call = rlang::caller_env()) {
  if (!inherits(object, "som_fit")) {
    cli::cli_abort(
      c("{.arg {arg}} must be a fitted map",
        "x" = "{.arg {arg}} is {.obj_type_friendly {object}}.",
        "i" = "Fit a map with {.fn fit}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check the weights of the observations
#'
#' Checks that the weights are finite non negative numbers, one per
#' observation, with a positive sum.
#'
#' @param weights the value to check.
#' @param n the number of observations.
#' @param data_arg the name of the argument holding the observations.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   weights are not valid).
#' @noRd
check_weights <- function(weights, n, data_arg = "data",
                          arg = rlang::caller_arg(weights),
                          call = rlang::caller_env()) {
  invalid <- !is.numeric(weights) || anyNA(weights) ||
    !all(is.finite(weights)) || any(weights < 0)
  if (invalid) {
    cli::cli_abort(
      c("{.arg {arg}} must be a vector of finite non-negative numbers",
        "x" = if (is.numeric(weights)) {
          "{.arg {arg}} contains missing, infinite or negative values."
        } else {
          "{.arg {arg}} is {.obj_type_friendly {weights}}."
        }
      ),
      call = call
    )
  }
  if (length(weights) != n) {
    cli::cli_abort(
      c("{.arg {arg}} must have one value per observation of {.arg {data_arg}}",
        "x" = "{.arg {arg}} has length {.val {length(weights)}}, but there
        {cli::qty(n)}{?is/are} {.val {n}} observation{?s}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (sum(weights) <= 0) {
    cli::cli_abort(
      c("{.arg {arg}} must have a positive sum",
        "x" = "All the values of {.arg {arg}} are zero."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Weights of the observations of a quality measure
#'
#' With `new_data`, the weights given weight the new observations. Without
#' new data, they replace the weights of the training observations, which
#' are used by default.
#'
#' @param object a fitted map.
#' @param weights the weights, or `NULL`.
#' @param new_data the new data, or `NULL`.
#' @param n the number of observations of `new_data`.
#' @param call the environment of the call, for the error messages.
#' @returns The weights to use (`NULL` for equal weights).
#' @noRd
measure_weights <- function(object, weights, new_data, n,
                            call = rlang::caller_env()) {
  if (is.null(weights)) {
    return(if (is.null(new_data)) object$weights else NULL)
  }
  if (is.null(new_data)) {
    check_weights(weights, length(object$unit), call = call)
  } else {
    check_weights(weights, n, data_arg = "new_data", call = call)
  }
  weights
}

#' Check the dimensions of a matrix
#'
#' Checks the number of rows or of columns of a matrix against an expected
#' value.
#'
#' @param x the matrix to check.
#' @param expected the expected number of rows or columns.
#' @param what what is expected, for the error message, e.g. `"one row per
#'   unit of {.arg somgrid}"`, a cli template interpolated in the
#'   environment of this function.
#' @param rows whether the rows (`TRUE`) or the columns (`FALSE`) are
#'   checked.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   dimension does not match).
#' @noRd
check_dimension <- function(x, expected, what, rows = TRUE,
                            arg = rlang::caller_arg(x),
                            call = rlang::caller_env()) {
  actual <- if (rows) NROW(x) else NCOL(x)
  if (actual != expected) {
    # nolint next: object_usage_linter. Used in a cli message.
    dimension <- paste0(if (rows) "row" else "column", if (actual != 1) "s")
    cli::cli_abort(
      c(paste("{.arg {arg}} must have", what),
        "x" = "{.arg {arg}} has {.val {actual}} {dimension}, expected
        {.val {expected}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  invisible(NULL)
}

#' Check initial prototypes
#'
#' Checks that a matrix of given initial prototypes has one row per unit of
#' the prior structure and the expected number of columns.
#'
#' @param prototypes the matrix to check.
#' @param grid the prior structure.
#' @param ncol the expected number of columns.
#' @param columns what the columns must match, for the error message, a cli
#'   template, e.g. `"one column per variable of {.arg data}"`.
#' @param arg the name of the argument holding the prototypes, for the error
#'   message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when the
#'   dimensions do not match).
#' @noRd
check_prototypes <- function(prototypes, grid, ncol, columns, arg = "init",
                             call = rlang::caller_env()) {
  check_dimension(prototypes, ncol, columns,
    rows = FALSE, arg = arg, call = call
  )
  check_dimension(prototypes, grid$size, "one row per unit of {.arg grid}",
    arg = arg, call = call
  )
  invisible(NULL)
}

#' Abort on an assignment rule not available for a type of data
#'
#' @param assignment the assignment rule.
#' @param data_type a description of the type of data, e.g. `"dissimilarity
#'   data"`.
#' @param call the environment of the call, for the error message.
#' @returns Does not return.
#' @noRd
abort_assignment <- function(assignment, data_type,
                             call = rlang::caller_env()) {
  cli::cli_abort(
    c("The {.val {assignment}} assignment rule is not implemented for
      {data_type}",
      "i" = "Use {.code assignment = \"single\"}."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Abort on robust updates or adaptive weights for unsupported data
#'
#' `check_not_adaptive()` refuses the adaptive weights, which need vector
#' data or several dissimilarities. `check_not_robust()` refuses both the
#' adaptive weights and the robust updates, implemented for vector,
#' dissimilarity and kernel data but not for contingency tables.
#'
#' @param algorithm the training algorithm.
#' @param data_type the type of data, for the message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly when `algorithm` has none of these options, or
#'   stops.
#' @noRd
check_not_robust <- function(algorithm, data_type,
                             call = rlang::caller_env()) {
  check_not_adaptive(algorithm, data_type, call = call)
  if (robust_code(algorithm) > 0) {
    cli::cli_abort(
      c("The robust updates are not implemented for {data_type}",
        "i" = "Use {.code som_batch(robust = \"none\")}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}

#' Abort on coordinate-wise medians for data without variables
#'
#' The coordinate-wise medians of `som_batch(robust = "median")` need the
#' variables of vector data: dissimilarities and kernels have none, and
#' principal coordinates rotate them.
#'
#' @param algorithm the training algorithm.
#' @param data the data, prepared by `prepare_training_data()`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_median_update <- function(algorithm, data,
                                call = rlang::caller_env()) {
  without_variables <- data_type(data) != "numerical"
  if (identical(algorithm$robust, "median") && without_variables) {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(data_type(data))
    cli::cli_abort(
      c("The coordinate-wise medians need the variables of vector data",
        "x" = "{.arg data} holds {what}.",
        "i" = "Use another {.arg robust} update in {.fn som_batch}, or
          {.fn som_median} for dissimilarities."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}

#' @rdname check_not_robust
#' @noRd
check_not_adaptive <- function(algorithm, data_type,
                               call = rlang::caller_env()) {
  if (is_adaptive(algorithm$adaptive)) {
    cli::cli_abort(
      c("The adaptive weights are not implemented for {data_type}",
        "i" = "They weight the variables of vector data, or several
               dissimilarities given as a list of {.cls dist} objects.",
        "i" = "Use {.code som_batch(adaptive = FALSE)}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}

#' Abort when the training data are needed but were not kept
#'
#' @param what what needs the training data, for the error message, a cli
#'   template.
#' @param hint how to avoid the error, a cli template.
#' @param call the environment of the call, for the error message.
#' @returns Does not return.
#' @noRd
abort_missing_data <- function(what,
                               hint = "Give new data, or fit the map with
                               {.code keep_data = TRUE}.",
                               call = rlang::caller_env()) {
  cli::cli_abort(
    c(paste(what, "needs the training data"),
      "x" = "The map was fitted with {.code keep_data = FALSE}.",
      "i" = hint
    ),
    class = "yasomi_error_missing_data",
    call = call
  )
}

#' Abort when the norms of new kernel data are missing
#'
#' @param call the environment of the call, for the error message.
#' @returns Does not return.
#' @noRd
abort_new_data_norms <- function(call = rlang::caller_env()) {
  cli::cli_abort(
    c("{.arg new_data_norms} is required with {.arg new_data}",
      "i" = "Give the squared norms of the new observations in the feature
      space, {.code K(y, y)} for each new observation {.code y}."
    ),
    call = call
  )
}

#' Abort on a map that is not fitted to vector data
#'
#' @param som the map.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns Does not return.
#' @noRd
abort_not_numerical <- function(som, arg = rlang::caller_arg(som),
                                call = rlang::caller_env()) {
  cli::cli_abort(
    c("{.arg {arg}} must be a map fitted to vector data",
      "x" = "{.arg {arg}} is a map of class {.cls {class(som)[1]}}, whose
      prototypes are not vectors."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}
