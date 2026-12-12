#' Tune the parameters of a self-organising map
#'
#' `som_tune()` selects the parameters of a self-organising map that
#' minimise an error criterion, with a grid search: it fits a map for each
#' combination of the candidate values of the arguments of [som_model()]
#' given in `...`, and keeps the best one.
#'
#' Each argument in `...` gives the candidate values of an argument of
#' [som_model()]: a vector (e.g. `max_radius = c(2, 3, 4)` or
#' `neighbourhood = c("gaussian", "linear")`) or a list (e.g. `init =
#' list(som_init_pca(), som_init_random())` or `algorithm =
#' list(som_batch("continuous"), som_batch("stepwise"))`). Each combination
#' of these values is applied to `model` with [update()][update.som_model()],
#' so that the defaults of the other arguments follow (for instance, the
#' number of radii follows the initial radius unless `steps` is set in
#' `model`). Without `...`, `model` is fitted alone, which is useful with a
#' random initialisation and `n_init > 1`.
#'
#' The configurations whose fit is random, those with a random
#' initialisation ([som_init_random()]) or trained by the online algorithm
#' ([som_online()]), are fitted `n_init` times; the other ones once, as
#' their fit is deterministic.
#'
#' The criterion is a function that takes a fitted map and returns a number:
#' `som_tune()` selects the map with the lowest value. It must not need new
#' data, e.g. [quantisation_error()] (default), [kaski_lagus_error()],
#' [topographic_error()] or a combination of them.
#' The prior structure can be tuned (with `grid = list(...)`), but most
#' quantisation-related criteria decrease with the size of the grid.
#'
#' @param model the specification of the map, created by [som_model()].
#' @param data the data to which the maps are fitted, as for [fit()]: e.g. a
#'   matrix or data frame of observations (which should be scaled), a `"dist"`
#'   object or a kernel matrix.
#' @param ... the candidate values of arguments of [som_model()], by name
#'   (see Details).
#' @param n_init the number of fits of the configurations whose fit is
#'   random: with a random initialisation or the online algorithm.
#' @param criterion the error criterion, a function (see Details).
#' @param weights optional weights of the observations, as for [fit()].
#' @param verbose whether to show a progress bar during the tuning and to
#'   report the best configuration at its end, in a message of class
#'   `"yasomi_message_training"`.
#' @param x an object of class `"som_tune"`.
#' @returns `som_tune()` returns an object of class `"som_tune"`, a list with
#'   components
#'
#'   - `best`: the best map according to the criterion;
#'   - `results`: a data frame with one row per fitted map, one column per
#'     tuned argument (the candidate values, or descriptions of them when
#'     they are not single numbers, strings or flags), `run` (the index of
#'     the fit for a configuration with a random initialisation, 1
#'     otherwise), `criterion` (the value of the criterion) and
#'     `quantisation_error`;
#'   - `best_index`: the row of `results` of the best map;
#'   - `parameters`: the names of the tuned arguments;
#'   - `criterion`: the name of the criterion, and `is_quantisation`,
#'     whether it is [quantisation_error()];
#'   - `model`: the `model` argument.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @note This function is modelled after `tune()` of the e1071 package.
#' @seealso [autoplot()][autoplot.som_tune()] to display the results.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(8, 8, topology = "hexagonal"))
#'
#' # choose the initial radius with Kaski and Lagus' error measure
#' tuned <- som_tune(model, X,
#'   max_radius = seq(2, 6, length.out = 5),
#'   criterion = kaski_lagus_error
#' )
#' tuned
#' tuned$results
#' head(u_matrix(tuned$best))
#'
#' # compare neighbourhood kernels and initialisations, with weights
#' tuned <- som_tune(model, X,
#'   neighbourhood = c("gaussian", "linear"),
#'   init = list(som_init_pca(), som_init_random()),
#'   n_init = 3,
#'   weights = c(rep(3, 50), rep(1, 100))
#' )
#' tuned$results
#' @export
som_tune <- function(model, data, ..., n_init = 1,
                     criterion = quantisation_error, weights = NULL,
                     verbose = FALSE) {
  call <- rlang::current_env()
  criterion_name <- rlang::as_label(substitute(criterion))
  validate_som_model(model)
  check_count(n_init)
  check_flag(verbose)
  if (!is.function(criterion)) {
    cli::cli_abort(
      c("{.arg criterion} must be a function",
        "x" = "{.arg criterion} is {.obj_type_friendly {criterion}}.",
        "i" = "Use for instance {.fn quantisation_error} or
          {.fn kaski_lagus_error}."
      )
    )
  }
  values <- tune_values(rlang::list2(...))
  parameters <- as.character(names(values))
  ## the configurations: one row per combination of values
  if (length(values) == 0L) {
    configurations <- data.frame(row.names = 1L)
  } else {
    configurations <- expand.grid(lapply(values, seq_along),
      KEEP.OUT.ATTRS = FALSE
    )
  }
  models <- lapply(seq_len(nrow(configurations)), function(i) {
    changes <- lapply(parameters, function(name) {
      values[[name]][[configurations[i, name]]]
    })
    names(changes) <- parameters
    rlang::try_fetch(
      rlang::exec(stats::update, model, !!!changes),
      error = function(cnd) {
        cli::cli_abort("Configuration {.val {i}} of the tuning is invalid.",
          parent = cnd, call = call
        )
      }
    )
  })
  random <- vapply(models, random_fit, logical(1))
  if (n_init > 1 && !any(random)) {
    cli::cli_warn(
      c("The fit of every configuration is deterministic: {.arg n_init} is
        ignored",
        "i" = "Use {.fn som_init_random} for several random
          initialisations, or the online algorithm {.fn som_online}."
      ),
      class = "yasomi_warning_deterministic"
    )
  }
  runs <- ifelse(random, n_init, 1L)
  fits <- rep(seq_along(models), runs)
  run <- sequence(runs)
  n_fits <- length(fits)
  scores <- double(n_fits)
  quantisation <- double(n_fits)
  best <- NULL
  best_index <- NA_integer_
  if (verbose) {
    cli::cli_progress_bar("Fitting the maps", total = n_fits, .envir = call)
  }
  for (k in seq_len(n_fits)) {
    map <- rlang::try_fetch(
      fit(models[[fits[k]]], data, weights = weights),
      error = function(cnd) {
        cli::cli_abort("Fit {.val {k}} of the tuning failed.",
          parent = cnd, call = call
        )
      }
    )
    score <- criterion(map)
    if (!(is.numeric(score) && length(score) == 1L)) {
      cli::cli_abort(
        c("{.arg criterion} must return a single number",
          "x" = "It returned {.obj_type_friendly {score}}."
        )
      )
    }
    scores[k] <- score
    quantisation[k] <- quantisation_error(map)
    if (!is.na(score) && (is.null(best) || score < scores[best_index])) {
      best <- map
      best_index <- k
    }
    if (verbose) {
      cli::cli_progress_update(.envir = call)
    }
  }
  if (verbose) {
    cli::cli_progress_done(.envir = call)
    cli::cli_inform(
      c("v" = "Best of {n_fits} fit{?s}: fit {best_index}, with
        {criterion_name} {format(scores[best_index], digits = 6)}."),
      class = "yasomi_message_training"
    )
  }
  results <- data.frame(row.names = seq_len(n_fits))
  for (name in parameters) {
    results[[name]] <- tune_column(values[[name]])[configurations[fits, name]]
  }
  results$run <- run
  results$criterion <- scores
  results$quantisation_error <- quantisation
  structure(
    list(
      best = best, results = results, best_index = best_index,
      parameters = parameters, criterion = criterion_name,
      is_quantisation = identical(criterion, quantisation_error),
      model = model
    ),
    class = "som_tune"
  )
}

#' Whether the fit of a specification is random
#'
#' @param model a map specification, created by [som_model()].
#' @returns `TRUE` when two fits of `model` to the same data can differ: with
#'   a random initialisation or the online algorithm, whose presentations are
#'   random.
#' @noRd
random_fit <- function(model) {
  inherits(model$init, "som_init_random") ||
    inherits(model$algorithm, "som_online")
}

#' Candidate values of the tuned arguments
#'
#' @param values the arguments of `som_tune()` in `...`.
#' @param call the environment of the call, for the error messages.
#' @returns A named list with, for each argument, the list of its candidate
#'   values: a vector is split into its elements, a list kept as is, and any
#'   other object (an initialisation, an algorithm, a grid, a matrix of
#'   prototypes) is a single value.
#' @noRd
tune_values <- function(values, call = rlang::caller_env()) {
  if (length(values) == 0L) {
    return(list())
  }
  if (is.null(names(values)) || any(names(values) == "")) {
    cli::cli_abort(
      c("The arguments to tune must be named",
        "i" = "For instance, {.code som_tune(model, data, max_radius = c(2,
          3))}."
      ),
      call = call
    )
  }
  unknown <- setdiff(names(values), names(formals(som_model)))
  if (length(unknown) > 0L) {
    cli::cli_abort(
      c("The arguments to tune must be arguments of {.fn som_model}",
        "x" = "Unknown argument{?s}: {.arg {unknown}}."
      ),
      call = call
    )
  }
  duplicated_names <- unique(names(values)[duplicated(names(values))])
  if (length(duplicated_names) > 0L) {
    cli::cli_abort(
      "{.arg {duplicated_names}} must be given only once.",
      call = call
    )
  }
  values <- lapply(values, function(value) {
    if (is.list(value) && !is.object(value)) {
      value
    } else if (is.atomic(value) && !is.object(value) && is.null(dim(value))) {
      as.list(value)
    } else {
      list(value)
    }
  })
  empty <- names(values)[lengths(values) == 0L]
  if (length(empty) > 0L) {
    cli::cli_abort(
      c("Every tuned argument needs at least one candidate value",
        "x" = "No value for {.arg {empty}}."
      ),
      call = call
    )
  }
  values
}

#' Column of the tuning results for a tuned argument
#'
#' @param values the list of the candidate values of the argument.
#' @returns The values themselves when they are all single numbers, strings
#'   or flags, their descriptions otherwise.
#' @noRd
tune_column <- function(values) {
  scalar <- vapply(values, function(value) {
    is.atomic(value) && !is.object(value) && length(value) == 1L &&
      is.null(dim(value))
  }, logical(1))
  if (all(scalar)) {
    unlist(values)
  } else {
    vapply(values, tune_label, character(1))
  }
}

#' Description of a candidate value of a tuned argument
#'
#' @param value a candidate value.
#' @returns A string.
#' @noRd
tune_label <- function(value) {
  if (is.null(value)) {
    "default"
  } else if (inherits(value, "som_init")) {
    init_description(value)
  } else if (inherits(value, "som_batch")) {
    robust <- if (robust_code(value) > 0) paste0(", ", value$robust)
    adaptive <- if (is_adaptive(value$adaptive)) ", adaptive"
    paste0("batch (", value$annealing, robust, adaptive, ")")
  } else if (inherits(value, "som_online")) {
    "online"
  } else if (inherits(value, "som_median")) {
    paste0("median (", value$annealing, ")")
  } else if (inherits(value, "som_grid")) {
    label <- sprintf("%d x %d %s", value$xdim, value$ydim, value$topology)
    shape <- wrap_shape(value)
    if (shape == "cylinder") {
      shape <- paste0("cylinder (wrapped ", wrap_shape_direction(value), ")")
    }
    if (shape != "sheet") {
      label <- paste(label, shape)
    }
    if (!identical(value$distance, "euclidean")) {
      label <- paste0(label, " (", value$distance, ")")
    }
    label
  } else if (is.matrix(value) || inherits(value, "som_fit")) {
    "given prototypes"
  } else if (is.atomic(value) && length(value) == 1L) {
    as.character(value)
  } else {
    class(value)[1]
  }
}

#' Axis label of a tuned parameter
#'
#' @param name the name of an argument of `som_model()`, or `"run"`.
#' @returns A label for the plots.
#' @noRd
tune_axis_label <- function(name) {
  labels <- c(
    grid = "Prior structure", neighbourhood = "Neighbourhood kernel",
    normalised = "Normalised kernel", assignment = "Assignment rule",
    max_radius = "Initial radius", min_radius = "Final radius",
    steps = "Number of radii", decrease = "Radius decrease",
    algorithm = "Algorithm", init = "Initialisation",
    run = "Initialisation run"
  )
  unname(labels[name])
}

#' @rdname som_tune
#' @export
format.som_tune <- function(x, ...) {
  best <- x$best_index
  results <- x$results
  # nolint next: object_usage_linter. Used in a cli message.
  n_fits <- nrow(results)
  values <- vapply(x$parameters, function(name) {
    value <- results[[name]][best]
    if (is.character(value)) {
      encodeString(value, quote = "\"")
    } else {
      format(value)
    }
  }, character(1))
  # nolint next: object_usage_linter. Used in a cli message.
  setting <- paste(x$parameters, "=", values, collapse = ", ")
  cli::cli_format_method({
    cli::cli_h2("Tuning of a self-organising map")
    cli::cli_ul()
    if (length(x$parameters) > 0L) {
      cli::cli_li("{.val {n_fits}} fit{?s}, tuning {.arg {x$parameters}}.")
    } else {
      cli::cli_li("{.val {n_fits}} fit{?s}.")
    }
    if (x$is_quantisation) {
      cli::cli_li("Best fit: {.val {best}}, with quantisation error
        {.val {signif(results$criterion[best], 6)}}.")
    } else {
      cli::cli_li("Best fit: {.val {best}}, with {x$criterion}
        {.val {signif(results$criterion[best], 6)}} and quantisation error
        {.val {signif(results$quantisation_error[best], 6)}}.")
    }
    if (length(x$parameters) > 0L) {
      cli::cli_li("Best setting: {.code {setting}}.")
    }
    cli::cli_end()
    cli::cli_text("Best map:")
    cli::cli_ul()
    som_cli_items(x$best$model)
    cli::cli_end()
  })
}

#' @rdname som_tune
#' @export
print.som_tune <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}
