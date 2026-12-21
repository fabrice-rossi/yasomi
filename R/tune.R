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
#' The configurations whose fit is random are fitted `n_init` times: those
#' with a random initialisation ([som_init_random()]) or trained by the
#' online algorithm ([som_online()]). The other ones are fitted once, as
#' their fit is deterministic.
#'
#' The criterion is a function that takes a fitted map and returns a number:
#' `som_tune()` selects the map with the lowest value. It must not need new
#' data, e.g. [quantisation_error()] (default), [kaski_lagus_error()],
#' [topographic_error()] or a combination of them.
#' The prior structure can be tuned (with `grid = list(...)`), but most
#' quantisation-related criteria decrease with the size of the grid.
#'
#' @section Pareto front:
#' A single criterion hides the trade-off between the quantisation of the
#' data and the organisation of the map: the final radius, for instance,
#' trades one for the other. `measures` gives other measures of the maps,
#' recorded for every fit. A fit *dominates* another one when it is at
#' least as good for the criterion and every measure, and better for one of
#' them; the fits that no other fit dominates form the *Pareto front* of the
#' tuning, the best compromises, among which the choice is left to the
#' user. Removing the front and repeating gives the following fronts, whose
#' rank is recorded for every fit (a fit with a missing value has none).
#' `som_tune()` keeps the maps of the first front.
#'
#' The measures are given by name, among:
#'
#' - `"quantisation_error"`, `"topographic_error"` and
#'   `"kaski_lagus_error"`, the errors of [quantisation_error()],
#'   [topographic_error()] and [kaski_lagus_error()], to minimise;
#' - `"organisation"`, the organisation of the prototypes, the area under
#'   the \eqn{R_{NX}(K)}{R_NX(K)} curve of their co-ranking
#'   ([co_ranking()] with `level = "prototypes"`, see
#'   [glance.som_co_ranking()]), from 0 for prototypes placed at random to
#'   1, to maximise; it does not depend on the quantisation of the data;
#' - `"size"`, the number of units of the map, to minimise, which puts the
#'   size of the map among the objectives when the prior structure is
#'   tuned: the quantisation error always decreases with the size;
#'
#' or as functions that take a fitted map and return a number to
#' minimise, named by the names of a list (e.g. `measures =
#' list("organisation", spread = function(map) ...)`). The criterion counts
#' as an objective of the front too. `autoplot()`
#' ([autoplot.som_tune()]) draws the front in the plane of two
#' objectives.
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
#' @param measures other measures of the maps, recorded for every fit, which
#'   define the Pareto front of the tuning with the criterion: a character
#'   vector of the names of known measures, or a list of these names and of
#'   named functions (see the section "Pareto front"). `NULL` (default)
#'   records none.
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
#'     they are not single numbers, strings or flags: `"principal component
#'     analysis"`, `"random (<method>)"`, `"layout of the observations in
#'     the plane (<n> neighbours)"` and `"given prototypes"` for the
#'     initialisations, `"batch (<annealing>)"` (with `robust` and
#'     `"adaptive"` when they are used), `"online"` and `"median
#'     (<annealing>)"` for the algorithms, the dimensions, topology and
#'     shape of a grid, e.g. `"8 x 6 hexagonal torus"`, `"sphere (<size>
#'     units)"`, and `"default"` for `NULL`), `run` (the index of
#'     the fit for a configuration with a random initialisation, 1
#'     otherwise), `criterion` (the value of the criterion) and
#'     `quantisation_error`; with `measures`, one column per measure (by its
#'     name), `front` (the rank of the Pareto front of the fit, `NA` with a
#'     missing value) and `pareto` (whether the fit is on the first front);
#'   - `best_index`: the row of `results` of the best map;
#'   - `parameters`: the names of the tuned arguments;
#'   - `criterion`: the name of the criterion, and `is_quantisation`,
#'     whether it is [quantisation_error()];
#'   - `model`: the `model` argument;
#'   - with `measures`, `objectives`, the directions (`"min"` or `"max"`) of
#'     the objectives of the front, named by their columns in `results`
#'     (`criterion` first), and `front_maps`, the maps of the first front,
#'     named by their rows in `results`.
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
#'
#' # the trade-off between the quantisation and the organisation along the
#' # final radius: the Pareto front
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' tuned <- som_tune(som_model(grid), X,
#'   min_radius = seq(0, 2, by = 0.25), measures = "organisation"
#' )
#' tuned$results
#' names(tuned$front_maps)
#' @export
som_tune <- function(model, data, ..., n_init = 1,
                     criterion = quantisation_error, measures = NULL,
                     weights = NULL, verbose = FALSE) {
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
  measures <- tune_measures(measures, parameters)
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
  recorded <- matrix(NA_real_, n_fits, length(measures),
    dimnames = list(NULL, names(measures))
  )
  directions <- c(criterion = "min", vapply(measures, function(measure) {
    measure$direction
  }, character(1)))
  front <- integer()
  front_maps <- list()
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
    for (name in names(measures)) {
      recorded[k, name] <- tune_measure_value(measures[[name]], map, name)
    }
    if (!is.na(score) && (is.null(best) || score < scores[best_index])) {
      best <- map
      best_index <- k
    }
    if (length(measures) > 0L) {
      ## the maps of the front so far: a new fit enters it unless a fit
      ## of the front dominates it, and removes those it dominates
      objectives <- minimised(cbind(scores, recorded), directions)
      if (!anyNA(objectives[k, ])) {
        beaten <- vapply(front, function(j) {
          dominates(objectives[j, ], objectives[k, ])
        }, logical(1))
        if (!any(beaten)) {
          kept <- !vapply(front, function(j) {
            dominates(objectives[k, ], objectives[j, ])
          }, logical(1))
          front <- c(front[kept], k)
          front_maps <- c(front_maps[kept], list(map))
        }
      }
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
  tuning <- list(
    best = best, results = results, best_index = best_index,
    parameters = parameters, criterion = criterion_name,
    is_quantisation = identical(criterion, quantisation_error),
    model = model
  )
  if (length(measures) > 0L) {
    for (name in names(measures)) {
      results[[name]] <- recorded[, name]
    }
    ranks <- pareto_ranks(minimised(cbind(scores, recorded), directions))
    results$front <- ranks
    results$pareto <- !is.na(ranks) & ranks == 1L
    names(front_maps) <- as.character(front)
    tuning$results <- results
    tuning$objectives <- directions
    tuning$front_maps <- front_maps[order(front)]
  }
  structure(tuning, class = "som_tune")
}

#' Measures known by `som_tune()`
#'
#' @returns A named list of the measures that `som_tune()` knows by name,
#'   each a list with the function computing it from a fitted map and its
#'   direction (`"min"` or `"max"`).
#' @noRd
tune_known_measures <- function() {
  list(
    quantisation_error = list(fun = quantisation_error, direction = "min"),
    topographic_error = list(fun = topographic_error, direction = "min"),
    kaski_lagus_error = list(fun = kaski_lagus_error, direction = "min"),
    organisation = list(
      fun = function(map) {
        glance(co_ranking(map, level = "prototypes"))$auc
      },
      direction = "max"
    ),
    size = list(
      fun = function(map) as.numeric(map$model$grid$size),
      direction = "min"
    )
  )
}

#' Measures recorded by the tuning
#'
#' @param measures the `measures` argument of `som_tune()`.
#' @param parameters the names of the tuned arguments.
#' @param call the environment of the call, for the error messages.
#' @returns A named list of measures, each a list with `fun` and
#'   `direction`.
#' @noRd
tune_measures <- function(measures, parameters,
                          call = rlang::caller_env()) {
  if (is.null(measures)) {
    return(list())
  }
  known <- tune_known_measures()
  valid <- is.character(measures) || (is.list(measures) && !is.object(measures))
  if (!valid || length(measures) == 0L) {
    cli::cli_abort(
      c("{.arg measures} must be a character vector or a list",
        "x" = "{.arg measures} is {.obj_type_friendly {measures}}.",
        "i" = "For instance, {.code measures = \"organisation\"}."
      ),
      call = call
    )
  }
  measures <- as.list(measures)
  labels <- names(measures) %||% rep("", length(measures))
  result <- lapply(seq_along(measures), function(i) {
    measure <- measures[[i]]
    if (is.function(measure) && labels[i] != "") {
      list(fun = measure, direction = "min")
    } else if (is.function(measure)) {
      cli::cli_abort(
        c("The functions of {.arg measures} must be named",
          "i" = "For instance, {.code measures = list(spread = f)}."
        ),
        call = call
      )
    } else if (rlang::is_string(measure) && measure %in% names(known)) {
      known[[measure]]
    } else {
      cli::cli_abort(
        c("{.arg measures} must contain names of known measures or functions",
          "x" = "Element {i} is not one of them.",
          "i" = "The known measures are {.val {names(known)}}."
        ),
        call = call
      )
    }
  })
  ## unnamed elements are names of known measures
  names(result) <- labels
  unnamed <- labels == ""
  names(result)[unnamed] <- unlist(measures[unnamed])
  ## the known quantisation error reuses its column of the results
  reserved <- c(parameters, "run", "criterion", "front", "pareto")
  own <- !vapply(result, function(measure) {
    identical(measure, known$quantisation_error)
  }, logical(1))
  # nolint next: object_usage_linter. Used in a cli message.
  bad <- unique(c(
    intersect(names(result), reserved),
    intersect(names(result)[own], "quantisation_error"),
    names(result)[duplicated(names(result))]
  ))
  if (length(bad) > 0L) {
    cli::cli_abort(
      c("The names of the measures must be distinct and free",
        "x" = "{.val {bad}} {?is/are} already used.",
        "i" = "Tuned arguments, {.val run}, {.val criterion},
          {.val quantisation_error}, {.val front} and {.val pareto} name
          columns of the results."
      ),
      call = call
    )
  }
  result
}

#' Value of a measure for a fitted map
#'
#' @param measure a measure, a list with `fun` and `direction`.
#' @param map a fitted map.
#' @param name the name of the measure, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The value, a number.
#' @noRd
tune_measure_value <- function(measure, map, name,
                               call = rlang::caller_env()) {
  value <- measure$fun(map)
  if (!(is.numeric(value) && length(value) == 1L)) {
    cli::cli_abort(
      c("The measure {.val {name}} must return a single number",
        "x" = "It returned {.obj_type_friendly {value}}."
      ),
      call = call
    )
  }
  value
}

#' Objectives to minimise
#'
#' @param values a matrix with one column per objective.
#' @param directions the directions of the objectives, `"min"` or `"max"`.
#' @returns The matrix, the columns to maximise negated.
#' @noRd
minimised <- function(values, directions) {
  values <- unname(values)
  values[, directions == "max"] <- -values[, directions == "max"]
  values
}

#' Whether a vector of objectives dominates another one
#'
#' @param a,b vectors of objectives to minimise.
#' @returns `TRUE` when `a` is at least as good as `b` for every objective
#'   and better for one.
#' @noRd
dominates <- function(a, b) {
  all(a <= b) && any(a < b)
}

#' Ranks of the Pareto fronts
#'
#' @param objectives a matrix of objectives to minimise, one row per point.
#' @returns The rank of the front of each point: 1 for the points that no
#'   other point dominates, 2 for those that only points of the first front
#'   dominate, and so on; `NA` for the points with a missing objective.
#' @noRd
pareto_ranks <- function(objectives) {
  ranks <- rep(NA_integer_, nrow(objectives))
  remaining <- which(stats::complete.cases(objectives))
  rank <- 0L
  while (length(remaining) > 0L) {
    rank <- rank + 1L
    beaten <- vapply(remaining, function(i) {
      any(vapply(remaining, function(j) {
        dominates(objectives[j, ], objectives[i, ])
      }, logical(1)))
    }, logical(1))
    ranks[remaining[!beaten]] <- rank
    remaining <- remaining[beaten]
  }
  ranks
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
  } else if (inherits(value, "som_grid") && is_sphere(value)) {
    paste0("sphere (", value$size, " units)")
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
  # nolint start: object_usage_linter. Used in cli messages.
  setting <- paste(x$parameters, "=", values, collapse = ", ")
  if (!is.null(x$objectives)) {
    objectives <- vapply(names(x$objectives), tune_measure_label,
      character(1),
      x = x
    )
    front <- which(results$pareto)
  }
  # nolint end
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
    if (!is.null(x$objectives)) {
      cli::cli_li("Pareto front of the {objectives}: {.val {length(front)}}
        of {.val {n_fits}} fit{?s} ({cli::qty(length(front))}fit{?s} {.val
        {front}}).")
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

#' Label of a measure of the tuning
#'
#' @param name the name of a column of the results: `"criterion"`,
#'   `"quantisation_error"` or a measure.
#' @param x the tuning results.
#' @returns A label for the descriptions and the plots.
#' @noRd
tune_measure_label <- function(name, x) {
  if (name == "criterion") {
    name <- x$criterion
  }
  labels <- c(
    quantisation_error = "quantisation error",
    topographic_error = "topographic error",
    kaski_lagus_error = "Kaski and Lagus' error",
    organisation = "organisation of the prototypes",
    size = "number of units"
  )
  if (name %in% names(labels)) {
    unname(labels[name])
  } else {
    gsub("_", " ", name, fixed = TRUE)
  }
}
