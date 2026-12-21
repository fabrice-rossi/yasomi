## Coding of the variables of a data frame or of a formula into the numeric
## matrix of a map: factors (and character and logical columns) by the
## indicators of their levels, ordered factors by the same indicators or by
## their integer codes. The weights of the indicators are scales of the
## scaling of the map (see data_scaling()).

#' Prepare the training data of a fit, coding factors and formulas
#'
#' Codes a data frame with non-numeric columns, or the variables of a
#' formula, into a numeric matrix carrying the coding in its attribute
#' `"coding"` (read by `fit_som.default()`), then checks the data with
#' `prepare_data()`.
#'
#' @param data the data given to `fit()`.
#' @param formula a one-sided formula, or `NULL`.
#' @param model the SOM or k-means specification (its `factors` and
#'   `ordered` components).
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @param missing,multiple whether missing values, and several
#'   dissimilarities or a contingency table, are accepted (see
#'   `prepare_data()`): by a map, not by the k-means.
#' @returns The prepared data (see `prepare_data()`), keeping the row names
#'   of a matrix or the explicit row names of a data frame.
#' @noRd
prepare_training_data <- function(data, formula, model, arg = "data",
                                  call = rlang::caller_env(),
                                  missing = TRUE, multiple = TRUE) {
  terms <- NULL
  # the row names that as.matrix() keeps, not those model.frame() makes
  automatic <- is.data.frame(data) && .row_names_info(data) <= 0L
  row_names <- if (!automatic) rownames(data)
  if (!is.null(formula)) {
    frame <- formula_frame(formula, data, arg, call)
    terms <- frame$terms
    data <- frame$frame
  }
  if (!is.null(terms) || needs_coding(data)) {
    coding <- new_coding(data, model, terms, arg, call)
    data <- code_frame(coding, data, training = TRUE, arg = arg, call = call)
    rownames(data) <- row_names
    attr(data, "coding") <- coding
  }
  prepare_data(data,
    missing = missing, multiple = multiple, arg = arg, call = call
  )
}

#' Whether a data frame has columns to code
#'
#' @param data the data given to `fit()`.
#' @returns `TRUE` for a data frame with a column that is not a numeric
#'   vector.
#' @noRd
needs_coding <- function(data) {
  is.data.frame(data) &&
    !all(vapply(data, function(x) is.numeric(x) && is.null(dim(x)), TRUE))
}

#' Evaluate the formula of a fit on its data
#'
#' @param formula a one-sided formula, without interactions.
#' @param data a data frame (or a matrix with column names).
#' @param arg the name of the data argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `frame`, the model frame (missing values
#'   kept), and `terms`, its terms (with their `predvars`, for new data).
#' @noRd
formula_frame <- function(formula, data, arg, call) {
  if (!inherits(formula, "formula")) {
    cli::cli_abort(
      c("{.arg formula} must be a formula",
        "x" = "{.arg formula} is {.obj_type_friendly {formula}}."
      ),
      call = call
    )
  }
  if (is.matrix(data) && !is.null(colnames(data))) {
    data <- as.data.frame(data)
  }
  if (!is.data.frame(data)) {
    cli::cli_abort(
      c("With a formula, {.arg {arg}} must be a data frame",
        "x" = "{.arg {arg}} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  terms <- stats::terms(formula, data = data)
  if (attr(terms, "response") != 0L) {
    cli::cli_abort(
      c("{.arg formula} must be one-sided",
        "x" = "The formula has a response: {.code {format(formula)}}.",
        "i" = "Use {.code ~ x + y}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (any(attr(terms, "order") > 1L) || !is.null(attr(terms, "offset"))) {
    cli::cli_abort(
      c("{.arg formula} must not contain interactions or offsets",
        "x" = "{.arg formula} is {.code {format(formula)}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (length(attr(terms, "term.labels")) == 0L) {
    cli::cli_abort(
      c("{.arg formula} must contain variables",
        "x" = "{.arg formula} is {.code {format(formula)}}."
      ),
      call = call
    )
  }
  frame <- stats::model.frame(terms, data, na.action = stats::na.pass)
  terms <- stats::delete.response(attr(frame, "terms"))
  attr(frame, "terms") <- NULL
  list(frame = frame, terms = terms)
}

#' Learn the coding of the variables of a data frame
#'
#' @param data a data frame: numeric vectors or matrices, factors, character
#'   and logical vectors.
#' @param model the SOM or k-means specification (its `factors` and
#'   `ordered` components).
#' @param terms the terms of a formula, or `NULL`.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A coding: a list with components `variables` (one element per
#'   variable: `name`, `kind`, `"numeric"`, `"factor"` or `"integer"`,
#'   `levels`, `columns`, the names of its columns in the coded matrix, and
#'   `ordered`, whether it is an ordered factor),
#'   `columns` (the names of all the columns), `assign` (the index of the
#'   variable of each column), `factors` and `ordered` (the codings of the
#'   specification) and `terms`.
#' @noRd
new_coding <- function(data, model, terms, arg, call) {
  factors <- model$factors %||% "balanced"
  ordered <- model$ordered %||% "indicators"
  variables <- lapply(names(data), function(name) {
    x <- data[[name]]
    kind <- variable_kind(x)
    if (is.na(kind)) {
      cli::cli_abort(
        c("The variables of {.arg {arg}} must be numeric, factors, character
           or logical",
          "x" = "Variable {.field {name}} is {.obj_type_friendly {x}}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    if (kind == "factor" && is.ordered(x) && ordered == "integer") {
      return(list(
        name = name, kind = "integer", levels = levels(x), columns = name,
        ordered = TRUE
      ))
    }
    if (kind == "numeric") {
      return(list(
        name = name, kind = kind, levels = NULL,
        columns = numeric_columns(name, x), ordered = FALSE
      ))
    }
    levels <- observed_levels(x)
    if (length(levels) == 0L) {
      cli::cli_abort(
        c("Each variable of {.arg {arg}} must have an observed value",
          "x" = "Variable {.field {name}} has only missing values."
        ),
        class = "yasomi_error_missing_data",
        call = call
      )
    }
    list(
      name = name, kind = kind, levels = levels,
      columns = paste(name, levels, sep = "_"), ordered = is.ordered(x)
    )
  })
  columns <- unlist(lapply(variables, `[[`, "columns"))
  assign <- rep(
    seq_along(variables), vapply(variables, function(v) length(v$columns), 1L)
  )
  columns <- make.unique(columns)
  list(
    variables = variables, columns = columns, assign = assign,
    factors = factors, ordered = ordered, terms = terms
  )
}

#' Kind of a variable to code
#'
#' @param x a column of a data frame.
#' @returns `"numeric"` (numeric vector or matrix), `"factor"` (factor,
#'   character or logical vector) or `NA`.
#' @noRd
variable_kind <- function(x) {
  categorical <- is.factor(x) || is.character(x) || is.logical(x)
  if (is.numeric(x) && (is.null(dim(x)) || is.matrix(x))) {
    "numeric"
  } else if (is.null(dim(x)) && categorical) {
    "factor"
  } else {
    NA_character_
  }
}

#' Names of the columns of a numeric variable
#'
#' @param name the name of the variable.
#' @param x a numeric vector, or a matrix (e.g. `poly(x, 2)` in a formula).
#' @returns `name` for a vector; for a matrix, `name` followed by the names
#'   of its columns or by their numbers, as [model.matrix()].
#' @noRd
numeric_columns <- function(name, x) {
  if (!is.matrix(x)) {
    return(name)
  }
  paste0(name, colnames(x) %||% seq_len(ncol(x)))
}

#' Levels of a factor present in the training data
#'
#' @param x a factor, character or logical vector.
#' @returns The levels of a factor that are observed, in their order; the
#'   distinct values of a character or logical vector, sorted as in the C
#'   locale (the same order on every platform).
#' @noRd
observed_levels <- function(x) {
  values <- unique(as.character(x[!is.na(x)]))
  if (is.factor(x)) {
    levels(x)[levels(x) %in% values]
  } else {
    sort(values, method = "radix")
  }
}

#' Code the variables of a data frame
#'
#' @param coding a coding, from `new_coding()`.
#' @param data a data frame with the variables of the coding.
#' @param training whether the data are the training data (new data report
#'   the levels unknown to the map, turned into missing values).
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A numeric matrix, one column per column of the coding: the
#'   indicators of a factor are missing when the factor is.
#' @noRd
code_frame <- function(coding, data, training, arg, call) {
  n <- nrow(data)
  novel <- list()
  blocks <- vector("list", length(coding$variables))
  for (k in seq_along(coding$variables)) {
    variable <- coding$variables[[k]]
    x <- data[[variable$name]]
    if (variable$kind == "numeric") {
      if (!is.numeric(x)) {
        abort_variable_type(variable$name, "numeric", x, arg, call)
      }
      blocks[[k]] <- matrix(as.double(x), n)
      next
    }
    if (!variable_kind(x) %in% "factor") {
      abort_variable_type(variable$name, "a factor", x, arg, call)
    }
    values <- as.character(x)
    index <- match(values, variable$levels)
    unknown <- !is.na(values) & is.na(index)
    if (any(unknown)) {
      novel[[variable$name]] <- unique(values[unknown])
    }
    blocks[[k]] <- if (variable$kind == "integer") {
      matrix(as.double(index), n)
    } else {
      indicator_matrix(index, length(variable$levels))
    }
  }
  if (!training && length(novel) > 0L) {
    warn_novel_levels(novel, arg, call)
  }
  coded <- do.call(cbind, blocks)
  dimnames(coded) <- list(NULL, coding$columns)
  coded
}

#' Indicators of the levels of a factor
#'
#' @param index the index of the level of each observation, `NA` when it is
#'   missing (or unknown to the map).
#' @param n_levels the number of levels.
#' @returns A matrix with one row per observation and one column per level,
#'   the indicators of the levels, all missing when the level is.
#' @noRd
indicator_matrix <- function(index, n_levels) {
  indicators <- matrix(0, length(index), n_levels)
  observed <- which(!is.na(index))
  indicators[cbind(observed, index[observed])] <- 1
  indicators[is.na(index), ] <- NA
  indicators
}

#' Refuse a variable of the wrong type in new data
#'
#' @param name the name of the variable.
#' @param expected a description of the expected type.
#' @param x the variable in the new data.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns Does not return.
#' @noRd
abort_variable_type <- function(name, expected, x, arg, call) {
  cli::cli_abort(
    c("Variable {.field {name}} of {.arg {arg}} must be {expected}, as in
       the training data",
      "x" = "It is {.obj_type_friendly {x}}."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}
#' Warn about the levels of new data absent from the training data
#' Warn about the levels of new data unknown to a map
#'
#' @param novel a named list, the unknown levels of each variable.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, after the warning.
#' @noRd
warn_novel_levels <- function(novel, arg, call) {
  details <- vapply(names(novel), function(name) {
    # nolint next: object_usage_linter. Used in a cli message.
    levels <- novel[[name]]
    cli::format_inline("{.field {name}}: {.val {levels}}.")
  }, character(1))
  cli::cli_warn(
    c("{.arg {arg}} has levels absent from the training data, coded as
      missing values",
      stats::setNames(details, rep("x", length(details))),
      "i" = "The observations are assigned by their other variables."
    ),
    class = "yasomi_warning_novel_level",
    call = call
  )
}

#' Code new data for a map fitted with a coding
#'
#' @param coding the coding of the map.
#' @param new_data a data frame (or a matrix with column names) with the
#'   variables of the map, or of its formula.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The coded matrix (see `code_frame()`).
#' @noRd
code_new_data <- function(coding, new_data, arg, call) {
  if (is.matrix(new_data) && !is.null(colnames(new_data))) {
    new_data <- as.data.frame(new_data)
  }
  if (!is.data.frame(new_data)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a data frame with the variables of the map",
        "x" = "{.arg {arg}} is {.obj_type_friendly {new_data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (!is.null(coding$terms)) {
    new_data <- rlang::try_fetch(
      stats::model.frame(coding$terms, new_data, na.action = stats::na.pass),
      error = function(cnd) {
        cli::cli_abort(
          "The formula of the map cannot be evaluated on {.arg {arg}}",
          parent = cnd, class = "yasomi_error_dimension", call = call
        )
      }
    )
  }
  names <- vapply(coding$variables, `[[`, "", "name")
  # nolint next: object_usage_linter. Used in a cli message.
  absent <- setdiff(names, names(new_data))
  if (length(absent) > 0L) {
    cli::cli_abort(
      c("{.arg {arg}} must contain the variables of the map",
        "x" = "{cli::qty(length(absent))}Variable{?s} {.field {absent}}
          {?is/are} missing."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  code_frame(coding, new_data, training = FALSE, arg = arg, call = call)
}

#' Columns of the indicators of each factor of a coding
#'
#' @param coding a coding, or `NULL`.
#' @returns A list with one element per factor coded by indicators: the
#'   indices of its columns.
#' @noRd
indicator_columns <- function(coding) {
  if (is.null(coding)) {
    return(list())
  }
  factors <- which(vapply(
    coding$variables, function(v) v$kind == "factor", TRUE
  ))
  lapply(factors, function(k) which(coding$assign == k))
}

#' Centres and scales of the indicators of the factors
#'
#' @param indices the columns of the indicators of a factor.
#' @param centre,variance the weighted means and variances of all the
#'   columns (see `data_scaling()`).
#' @param factors the coding of the factors: `"balanced"`, `"raw"`,
#'   `"standardised"` or `"famd"`.
#' @returns A list with components `centre` and `scale`, for these columns.
#' @noRd
indicator_scaling <- function(indices, centre, variance, factors) {
  proportions <- centre[indices]
  zeros <- rep(0, length(indices))
  ones <- rep(1, length(indices))
  switch(factors,
    raw = list(centre = zeros, scale = ones),
    balanced = {
      total <- sum(variance[indices])
      list(
        centre = zeros,
        scale = ones * if (is.finite(total) && total > 0) sqrt(total) else 1
      )
    },
    standardised = {
      usable <- is.finite(variance[indices]) & variance[indices] > 0
      list(
        centre = proportions,
        scale = ifelse(usable, sqrt(variance[indices]), 1)
      )
    },
    famd = list(
      centre = proportions,
      scale = ifelse(proportions > 0, sqrt(proportions), 1)
    )
  )
}

#' Decode coded data into the variables of the user
#'
#' The inverse of `code_frame()`, also for values that are not codes, such
#' as prototypes or imputed values: a factor takes the level of its largest
#' indicator (the first one in case of ties), an ordered factor coded by its
#' integer codes the level of the nearest code.
#'
#' @param coding a coding, from `new_coding()`.
#' @param data a numeric matrix with the columns of the coding, in the units
#'   of the user (the scaling of the map undone).
#' @returns A data frame with one column per numerical column (the columns
#'   of a matrix variable, such as `poly(x, 2)`, separately) and one factor
#'   per factor (ordered when it was), missing when its indicators are.
#' @noRd
decode_frame <- function(coding, data) {
  columns <- lapply(seq_along(coding$variables), function(k) {
    variable <- coding$variables[[k]]
    indices <- which(coding$assign == k)
    block <- data[, indices, drop = FALSE]
    if (variable$kind == "numeric") {
      return(stats::setNames(
        as.data.frame(unname(block)), coding$columns[indices]
      ))
    }
    levels <- variable$levels
    index <- if (variable$kind == "integer") {
      pmin(pmax(round(block[, 1]), 1), length(levels))
    } else {
      max.col(block, ties.method = "first")
    }
    index[rowSums(is.na(block)) > 0L] <- NA
    values <- factor(levels[index],
      levels = levels, ordered = isTRUE(variable$ordered)
    )
    stats::setNames(data.frame(values), variable$name)
  })
  decoded <- do.call(cbind, columns)
  rownames(decoded) <- NULL
  decoded
}

#' Columns of each variable of a map of vector data
#'
#' @param object a map fitted to vector data.
#' @returns A named list with one element per variable of the user, the
#'   indices of its columns in the prototypes; without a coding, one element
#'   per column, named by `variable_names()`. A variable of the user is a
#'   column of the data frame, or a term of the formula, with its coding.
#' @noRd
variable_columns <- function(object) {
  coding <- object$coding
  if (is.null(coding)) {
    columns <- as.list(seq_len(ncol(object$prototypes)))
    return(stats::setNames(columns, variable_names(object)))
  }
  columns <- lapply(seq_along(coding$variables), function(k) {
    which(coding$assign == k)
  })
  stats::setNames(columns, vapply(coding$variables, `[[`, "", "name"))
}

#' A map that takes the coded columns of its variables
#'
#' @param object a fitted map.
#' @returns The map without its coding: [predict()] and the measures then
#'   take numeric matrices with the columns of the prototypes, such as the
#'   coded data permuted by `variable_importance()`.
#' @noRd
without_coding <- function(object) {
  object$coding <- NULL
  object
}
