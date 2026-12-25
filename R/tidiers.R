#' @importFrom generics augment
#' @export
generics::augment

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' Tidy summaries of a fitted self-organising map
#'
#' These methods of the generics of the broom package describe a fitted
#' self-organising map with data frames:
#'
#' - `augment()` adds to the training observations their unit and their
#'   distance to its prototype;
#' - `tidy()` gives one row per unit, with its position in the prior
#'   structure, its number of observations and, for a map fitted to vector
#'   data, its prototype;
#' - `glance()` gives one row of quality measures.
#'
#' `augment()` uses the observations kept in a map fitted to vector data when
#' `data` is `NULL`. For relational and kernel maps, `data` gives the
#' observations in any tabular form, typically the data frame from which the
#' dissimilarities or the kernel were computed. To assign new observations
#' to the units, use [predict()][predict.som_numeric()].
#'
#' The observations kept in the map and the prototypes are given in the
#' units of the data given to [fit()][fit.som_model()], whereas the map
#' keeps them scaled and coded (`map$data` and `map$prototypes`): the
#' scaling of the map is undone (the `scaling` argument of [som_model()],
#' and the adaptive weights of [som_adaptive()]), and the variables of a
#' formula are its terms, e.g. `log(x)`. The factors (see the section
#' "Factors" of [som_model()]) are given back as factors by `augment()`. In
#' `tidy()`, a factor coded by indicators has one column per level, named
#' `<variable>_<level>`, the mean of its indicator: the proportion of the
#' level among the observations around the unit, weighted by the
#' neighbourhood. An ordered factor coded by integers has its mean code.
#' The prototypes of a map fitted to reduced data (see [reduced_data()])
#' are given in the original variables, its observations by their
#' principal coordinates.
#'
#' The distances are computed as in [predict()][predict.som_numeric()]: for
#' relational and kernel maps, negative squared distances are replaced by
#' zero, with a warning.
#'
#' For a generative topographic mapping (see [fit.gtm_model()]),
#' `augment()` also gives the position of each observation on the map and
#' its log-likelihood, and `glance()` the log-likelihood of the map and its
#' information criteria instead of the energy, which needs a
#' neighbourhood.
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param data the training observations, a data frame or a matrix with one
#'   row per observation (see Details).
#' @param ... not used.
#' @returns A data frame:
#'
#'   - `augment()`: `data` (by default the training observations in their
#'     original units, see Details) with the columns `.unit`, the unit of
#'     each observation, and `.distance`, the distance between the
#'     observation and the prototype of its unit, computed as by the map,
#'     on the scaled and coded data; for a map of a contingency table without
#'     `data`, one row per row and per column of the table, with columns
#'     `.label`, `.type` (`"row"` or `"column"`), `.unit` and `.distance`,
#'     and for a map of a disjunctive table, one row per individual and per
#'     level, `.type` being `"individual"` or `"level"`;
#'     for a GTM, also `.x` and `.y`, the posterior mean of the observation
#'     (see [posterior_means()]), and `.log_likelihood`, its log-likelihood;
#'   - `tidy()`: one row per unit, with columns `unit` (its index), `grid_x`
#'     and `grid_y` (its position in the prior structure), `size` (its
#'     number of observations) and, for a map fitted to vector data, one
#'     column per variable, or per level of a factor, with the prototype of
#'     the unit in the original units (see Details; the names are made
#'     unique if they clash with the other names);
#'   - `glance()`: one row with columns `units` (the number of units),
#'     `observations` (the number of training observations), `empty_units`
#'     (the number of units without observations), `quantisation_error`,
#'     `topographic_error`, `kaski_lagus_error` and `energy` (see
#'     [quantisation_error()], [topographic_error()], [kaski_lagus_error()]
#'     and [som_energy()]; the last three are `NA` when the training
#'     observations needed to compute them were not kept); for a GTM,
#'     `log_likelihood`, `aic` and `bic` (see [logLik()][logLik.gtm_fit()])
#'     instead of `energy`, then `beta` (the inverse of the variance of the
#'     Gaussians), `nu` (the degrees of freedom of a robust noise, see
#'     [gtm_robust()], infinite for Gaussians), `prototype_step` (the
#'     median distance between the
#'     prototypes of neighbouring units, in standard deviations of the
#'     noise: the grid samples the latent space well enough when it is
#'     about two or less, see [gtm_model()]), `iterations` and `converged`
#'     (whether the EM algorithm converged). `kaski_lagus_error` is `NA`
#'     for a GTM with multinomial factors, whose model does not define it
#'     (see [fit()][fit.gtm_model()]).
#' @family fitted map tools
#' @examples
#' map <- fit(som_model(som_grid(5, 5, topology = "hexagonal")), iris[1:4])
#' head(augment(map))
#' head(tidy(map))
#' glance(map)
#'
#' # a relational map: the observations are given to augment()
#' rmap <- fit(som_model(som_grid(5, 5)), dist(iris[1:4]))
#' with(augment(rmap, iris), table(.unit, Species))
#' @name tidiers
NULL

#' @rdname tidiers
#' @export
augment.som_fit <- function(x, data = NULL, ...) {
  rlang::check_dots_empty()
  if (inherits(x, "som_korresp") && is.null(data)) {
    return(data.frame(
      .label = names(x$unit),
      .type = korresp_types(x),
      .unit = unname(x$unit), .distance = training_distances(x),
      row.names = NULL
    ))
  }
  if (is.null(data)) {
    if (!inherits(x, "som_numeric")) {
      # nolint next: object_usage_linter. Used in a cli message.
      source <- if (inherits(x, "som_kernel")) {
        "kernel was"
      } else {
        "dissimilarities were"
      }
      cli::cli_abort(
        c("{.arg data} is required for a {som_type(x)} map",
          "i" = "Give the training observations, for instance the data frame
            from which the {source} computed."
        ),
        class = "yasomi_error_missing_data"
      )
    }
    if (is.null(x$data)) {
      abort_missing_data("{.fn augment} without {.arg data}",
        hint = "Give the training observations in {.arg data}, or fit the
          map with {.code keep_data = TRUE}."
      )
    }
    data <- training_frame(x)
  }
  not_vectors <- !(is.data.frame(data) || is.matrix(data)) ||
    inherits(data, "kernel_matrix")
  if (not_vectors) {
    cli::cli_abort(
      c("{.arg data} must be a data frame or a matrix of observations",
        "x" = "{.arg data} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_dimension(
    data, length(x$unit),
    "one row per observation used to fit the map"
  )
  data <- as.data.frame(data)
  data$.unit <- x$unit
  data$.distance <- training_distances(x)
  data
}

#' Training observations in their original units
#'
#' @param x a fitted map of vector data, with its data.
#' @returns A data frame with one row per training observation: the data
#'   kept in the map with its scaling undone, the factors of its coding
#'   decoded by `decode_frame()`, the row names kept.
#' @noRd
training_frame <- function(x) {
  data <- undo_scaling(as.matrix(x$data), x$scaling)
  if (is.null(x$coding)) {
    return(as.data.frame(data))
  }
  decoded <- decode_frame(x$coding, data)
  rownames(decoded) <- rownames(data)
  decoded
}

#' @rdname tidiers
#' @export
tidy.som_fit <- function(x, ...) {
  rlang::check_dots_empty()
  grid <- x$model$grid
  result <- data.frame(
    unit = seq_len(grid$size),
    grid_x = unname(grid$pts[, 1]),
    grid_y = unname(grid$pts[, 2]),
    size = tabulate(x$unit, grid$size)
  )
  if (inherits(x, "som_numeric")) {
    prototypes <- as.data.frame(
      undo_scaling(original_prototypes(x), x$scaling)
    )
    if (is.null(colnames(x$prototypes)) && is.null(x$reduction)) {
      names(prototypes) <- paste0("V", seq_len(ncol(prototypes)))
    }
    result <- cbind(result, prototypes)
    names(result) <- make.unique(names(result))
    rownames(result) <- NULL
  }
  result
}

#' @rdname tidiers
#' @export
glance.som_fit <- function(x, ...) {
  rlang::check_dots_empty()
  size <- x$model$grid$size
  available <- inherits(x, "som_relational") || !is.null(x$data)
  measure <- function(f) if (available) f(x) else NA_real_
  data.frame(
    units = size,
    observations = length(x$unit),
    empty_units = size - length(unique(x$unit)),
    quantisation_error = quantisation_error(x),
    topographic_error = measure(topographic_error),
    kaski_lagus_error = measure(kaski_lagus_error),
    energy = measure(som_energy)
  )
}

#' @rdname tidiers
#' @export
augment.gtm_fit <- function(x, data = NULL, ...) {
  rlang::check_dots_empty()
  result <- NextMethod()
  posterior <- gtm_responsibilities(x, NULL, call = rlang::current_env())
  means <- latent_means(x$model$grid, posterior$responsibilities)
  result$.x <- means$x
  result$.y <- means$y
  result$.log_likelihood <- posterior$log_likelihood
  result
}

#' @rdname tidiers
#' @export
glance.gtm_fit <- function(x, ...) {
  rlang::check_dots_empty()
  size <- x$model$grid$size
  likelihood <- stats::logLik(x)
  measure <- function(f) if (is.null(x$data)) NA_real_ else f(x)
  ## Kaski and Lagus' error needs distances between distant prototypes,
  ## which a GTM with multinomial factors does not define
  kaski_lagus <- if (is_multinomial(x)) {
    NA_real_
  } else {
    measure(kaski_lagus_error)
  }
  data.frame(
    units = size,
    observations = length(x$unit),
    empty_units = size - length(unique(x$unit)),
    quantisation_error = quantisation_error(x),
    topographic_error = measure(topographic_error),
    kaski_lagus_error = kaski_lagus,
    log_likelihood = as.numeric(likelihood),
    aic = stats::AIC(likelihood),
    bic = stats::BIC(likelihood),
    beta = x$beta,
    nu = x$nu %||% Inf,
    prototype_step = prototype_step(x),
    iterations = x$trace$iteration[nrow(x$trace)],
    converged = x$converged
  )
}
