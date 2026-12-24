#' Describe a fitted self-organising map
#'
#' Print and summary methods for fitted self-organising maps. `print()`
#' describes the map: the type of data, the prior structure and the
#' parameters of the training. `summary()` adds the final quantisation error,
#' the number of observations and of empty units, and all the radii of the
#' annealing schedule.
#'
#' @param x,object a fitted map, an object of class `"som_fit"`, or for
#'   `format.summary_som_fit()` and `print.summary_som_fit()` its summary, an
#'   object of class `"summary_som_fit"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#'   `summary()` returns an object of class `"summary_som_fit"`, a list with
#'   components:
#'   * `type`: the type of data, `"numerical"`, `"relational"` or `"kernel"`;
#'   * `model`: the specification of the map (see [som_model()]);
#'   * `error`: the final quantisation error;
#'   * `n`: the number of observations;
#'   * `empty`: the number of units with no observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- fit(som_model(sg), X)
#' som
#' summary(som)
#' @export
format.som_fit <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2(som_title(som_type(x)))
    cli::cli_ul()
    nystrom_cli_item(x$nystrom)
    reduction_cli_item(x$reduction)
    som_cli_items(x$model, coding = x$coding)
    cli::cli_end()
  })
}

#' Describe the Nyström approximation of a map with cli
#'
#' @param nystrom the `nystrom` component of a fitted map, or `NULL`.
#' @returns Nothing; adds an item to the current cli list.
#' @noRd
nystrom_cli_item <- function(nystrom) {
  if (!is.null(nystrom)) {
    # nolint start: object_usage_linter. Used in a cli message.
    m <- length(nystrom$landmarks)
    r <- ncol(nystrom$projection)
    # nolint end
    cli::cli_li("Nystr\u00f6m approximation of {nystrom$type}: {.val {m}}
      landmarks, {.val {r}} coordinate{?s}.")
  }
}

#' @rdname format.som_fit
#' @export
print.som_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname format.som_fit
#' @export
summary.som_fit <- function(object, ...) {
  structure(
    list(
      type = som_type(object), model = object$model, coding = object$coding,
      nystrom = object$nystrom, reduction = object$reduction,
      error = object$trace$error[nrow(object$trace)],
      n = length(object$unit),
      empty = object$model$grid$size -
        length(unique(object$unit))
    ),
    class = "summary_som_fit"
  )
}

#' @rdname format.som_fit
#' @export
format.summary_som_fit <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2(som_title(x$type))
    cli::cli_ul()
    cli::cli_li("Quantisation error: {.val {signif(x$error, 6)}}.")
    cli::cli_li("{.val {x$n}} observation{?s}, {.val {x$empty}} empty
                     unit{?s}.")
    nystrom_cli_item(x$nystrom)
    reduction_cli_item(x$reduction)
    som_cli_items(x$model, all_radii = TRUE, coding = x$coding)
    cli::cli_end()
  })
}

#' @rdname format.som_fit
#' @export
print.summary_som_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Type of data of a fitted map
#'
#' @param som a fitted map (that of a k-means is given by `kmeans_map()`).
#' @returns `"numerical"`, `"relational"`, `"kernel"`, `"contingency"` or
#'   `"disjunctive"`.
#' @noRd
som_type <- function(som) {
  if (inherits(som, "som_kdisj")) {
    "disjunctive"
  } else if (inherits(som, "som_korresp")) {
    "contingency"
  } else if (inherits(som, "som_relational")) {
    "relational"
  } else if (inherits(som, "som_kernel")) {
    "kernel"
  } else {
    "numerical"
  }
}

#' Title of the description of a fitted map
#'
#' @param type the type of data, as given by `som_type()`.
#' @returns A character string.
#' @noRd
som_title <- function(type) {
  switch(type,
    numerical = "Self-organising map",
    relational = "Relational self-organising map (dissimilarity data)",
    kernel = "Kernel self-organising map",
    contingency = "Self-organising map of a contingency table (KORRESP)",
    disjunctive = "Self-organising map of a disjunctive table (KDISJ)"
  )
}

#' Describe the grid and the training parameters of a map with cli
#'
#' Emits cli list items, in a `cli::cli_format_method()` context.
#'
#' @param model the specification of the map (see `som_model()`).
#' @param all_radii whether to list all the radii, or only the first and the
#'   last ones when there are more than five.
#' @param coding the coding of the variables of a fitted map (see
#'   `new_coding()`), or `NULL`: the coding of the factors of a specification
#'   is then described when it is not the default.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
som_cli_items <- function(model, all_radii = FALSE, coding = NULL) {
  cli::cli_li("Grid: {grid_description(model$grid)}.")
  radii <- signif(model$radii, 4)
  n_radii <- length(radii)
  # nolint next: object_usage_linter. Used in a cli message.
  training <- if (inherits(model$algorithm, "som_online")) {
    "online algorithm"
  } else {
    paste0(
      if (inherits(model$algorithm, "som_median")) "median" else "batch",
      " algorithm, ", model$algorithm$annealing, " annealing",
      robust_description(model$algorithm)
    )
  }
  # nolint next: object_usage_linter. Used in a cli message.
  schedule <- if (identical(model$decrease, "letremy")) {
    " (Letr\u00e9my's schedule)"
  } else {
    ""
  }
  if (all_radii || n_radii < 6) {
    cli::cli_li("Training: {training} with
                     {if (n_radii == 1) \"radius\" else \"radii\"}
                     {.val {radii}}{schedule}.")
  } else {
    cli::cli_li("Training: {training} with
                     {n_radii} radii from {.val {radii[1]}} down to
                     {.val {radii[n_radii]}}{schedule}.")
  }
  cli::cli_li("Neighbourhood: {model$neighbourhood} kernel, {if
                 (model$normalised) \"normalised\" else \"not normalised\"},
                 {model$assignment} assignment rule.")
  scaling_cli_item(model$scaling)
  coding_cli_items(model, coding)
}

#' Describe the scaling of the data of a map or a k-means with cli
#'
#' @param scaling the `scaling` of the specification, `NULL` for a
#'   specification made before it existed.
#' @returns The value of the cli call, used for its side effect, or `NULL`
#'   without scaling.
#' @noRd
scaling_cli_item <- function(scaling) {
  if (!is.null(scaling) && scaling != "none") {
    # nolint next: object_usage_linter. Used in a cli message.
    description <- if (scaling == "centre") {
      "centred variables"
    } else {
      "centred variables of unit variance"
    }
    cli::cli_li("Scaling: {description}.")
  }
}

#' Describe the coding of the factors of a map or a k-means with cli
#'
#' @param model the specification of the map or of the k-means.
#' @param coding the coding of the variables of a fitted map or k-means, or
#'   `NULL`.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
coding_cli_items <- function(model, coding) {
  factors <- model$factors %||% "balanced"
  ordered <- model$ordered %||% "indicators"
  # nolint next: object_usage_linter. Used in a cli message.
  description <- switch(factors,
    balanced = "balanced indicators",
    raw = "raw indicators",
    standardised = "standardised indicators",
    famd = "indicators weighted as in FAMD",
    multinomial = "multinomial distributions"
  )
  if (is.null(coding)) {
    if (factors != "balanced" || ordered != "indicators") {
      # nolint next: object_usage_linter. Used in a cli message.
      integer <- if (ordered == "integer") ", ordered factors by integer codes"
      cli::cli_li("Factors: {description}{integer}.")
    }
    return(invisible(NULL))
  }
  if (!is.null(coding$terms)) {
    # nolint next: object_usage_linter. Used in a cli message.
    formula <- deparse1(stats::formula(coding$terms))
    cli::cli_li("Formula: {.code {formula}}.")
  }
  kinds <- vapply(coding$variables, `[[`, "", "kind")
  names <- vapply(coding$variables, `[[`, "", "name")
  if (any(kinds == "factor")) {
    # nolint next: object_usage_linter. Used in a cli message.
    coded <- names[kinds == "factor"]
    if (factors == "multinomial") {
      cli::cli_li("Factors with {description}: {.field {coded}}.")
    } else {
      cli::cli_li("Factors coded by {description}: {.field {coded}}.")
    }
  }
  if (any(kinds == "integer")) {
    # nolint next: object_usage_linter. Used in a cli message.
    coded <- names[kinds == "integer"]
    cli::cli_li("Ordered factors coded by their integer codes:
                 {.field {coded}}.")
  }
}

#' Map additional variables to the units of a self-organising map
#'
#' `split_by_unit()` maps additional variables, typically variables that were
#' not used to fit the map (e.g. factors), to the units of a fitted
#' self-organising map.
#'
#' The mapping relies only on the assignment of the training observations to
#' the units: if observation `k` was assigned to unit `l`, then `values[k, ]`
#' goes to the `l`-th element of the result. To assign new observations to
#' the units of a fitted map, use [predict()] (e.g. [predict.som_numeric()]).
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param values a vector, a factor, a matrix or a data frame with one
#'   element or row per observation used to fit the map.
#' @returns A list with one element per unit of the map, holding the subset
#'   of `values` mapped to this unit.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "hex")
#' som <- fit(som_model(sg), X)
#'
#' # the species in each unit
#' species <- split_by_unit(som, iris$Species)
#' species[1:3]
#' @export
split_by_unit <- function(som, values) {
  if (is.null(nrow(values))) {
    if (length(values) != length(som$unit)) {
      cli::cli_abort(
        c("{.arg values} must have one element per observation used
                   to fit {.arg som}",
          "x" = "{.arg values} has length {.val {length(values)}},
                         expected {.val {length(som$unit)}}."
        ),
        class = "yasomi_error_dimension"
      )
    }
  } else {
    check_dimension(
      values, length(som$unit),
      "one row per observation used to fit {.arg som}"
    )
  }
  result <- vector("list", nrow(som$prototypes))
  if (is.null(dim(values))) {
    for (i in seq_along(result)) {
      result[[i]] <- values[som$unit == i]
    }
  } else {
    for (i in seq_along(result)) {
      result[[i]] <- values[som$unit == i, ]
    }
  }
  result
}

#' Counts of the levels of a factor in the units of a map
#'
#' Currently unused (but tested).
#'
#' @param som a fitted map.
#' @param values a factor with one value per observation used to fit `som`.
#' @returns A matrix with one row per unit and one column per level, giving
#'   the number of observations of each level assigned to each unit.
#' @noRd
map_factor_to_unit <- function(som, values) {
  if (!is.factor(values)) {
    cli::cli_abort(c("{.arg values} must be a factor",
      "x" = "{.arg values} is {.obj_type_friendly {values}}."
    ))
  }
  if (length(values) != length(som$unit)) {
    cli::cli_abort(
      c("{.arg values} must have one element per observation used to
               fit {.arg som}",
        "x" = "{.arg values} has length {.val {length(values)}},
                     expected {.val {length(som$unit)}}."
      ),
      class = "yasomi_error_dimension"
    )
  }
  lv <- levels(values)
  result <- matrix(0,
    nrow = nrow(som$prototypes), ncol = length(lv),
    dimnames = list(NULL, lv)
  )
  coded <- unclass(values)
  for (i in seq_along(som$unit)) {
    result[som$unit[i], coded[i]] <- result[som$unit[i], coded[i]] + 1
  }
  result
}
