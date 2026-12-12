#' @importFrom generics fit
#' @export
generics::fit

#' Fit a self-organising map to data
#'
#' `fit()` fits a self-organising map, specified by [som_model()], to data.
#' The type of the data selects the variant of the map:
#'
#' - a numeric matrix or a data frame of numeric variables (vector data): the
#'   standard self-organising map (Kohonen, 2001), whose prototypes are
#'   vectors;
#' - a `"dist"` object (dissimilarities between the observations): the
#'   *relational* self-organising map (Hammer and Hasenfuss, 2010), whose
#'   prototypes are virtual linear combinations of the observations, the
#'   dissimilarities between the observations and the prototypes being
#'   computed from the dissimilarities between the observations by the
#'   relational formula;
#' - a kernel matrix (a `"kernel_matrix"` object, see [as_kernel_matrix()]),
#'   holding all the evaluations of a positive semi-definite kernel on pairs
#'   of observations: the *kernel* self-organising map (Boulet et al., 2008),
#'   which (implicitly) fits a map in the feature space of the kernel, whose
#'   prototypes are also linear combinations of the observations.
#'
#' For dissimilarities and kernels, the prototypes are given by their
#' coefficients over the observations, one row per unit and one column per
#' observation. The coefficients of each prototype sum to one, as the
#' relational formula needs: given initial coefficients that do not sum to
#' one are taken as coefficients over the observations centred on their
#' centre of mass, and completed accordingly. Heskes' assignment rule is
#' implemented for vector data only.
#'
#' The optional `weights` of the observations act as replication counts: an
#' observation of weight 2 has the same influence on the fit as two copies of
#' this observation.
#'
#' The online algorithm ([som_online()]) presents the observations in a
#' random order: set the seed of the random number generator of R with
#' [set.seed()] to reproduce a fit. The batch algorithm is deterministic,
#' except for the random initialisations ([som_init_random()]).
#'
#' @param object a SOM specification, created by [som_model()].
#' @param data the data: a numeric matrix or data frame, a `"dist"` object or
#'   a kernel matrix (see Details).
#' @param ... not used.
#' @param weights optional weights of the observations (see Details).
#' @param keep_data whether the data are stored in the fitted map, which
#'   some functions need (e.g. [kaski_lagus_error()] without
#'   new data, the `"data"` and `"projection"` displays of
#'   [autoplot()][autoplot.som_fit()]).
#' @param keep_history whether the prototypes used by each assignment of
#'   the observations during the training are stored in the fitted map, for
#'   [training_quality()].
#' @param verbose whether to report the training at its end, in messages of
#'   class `"yasomi_message_training"`: the quantisation error reached with
#'   each radius and, with the stepwise annealing, the number of epochs and
#'   whether the partition was stable.
#' @returns A fitted map, an object of class `"som_fit"` and of a class
#'   specific to the data, `"som_numeric"`, `"som_relational"` or
#'   `"som_kernel"`: a list with components
#'
#'   - `model`: the specification of the map, with its radii (`radii`);
#'   - `prototypes`: the prototypes, one row per unit (see Details for their
#'     representation);
#'   - `unit`: the index of the best matching unit of each observation;
#'   - `trace`: the training trace, a data frame with one row per assignment
#'     of the observations to the units, with columns `step` (the index of
#'     the radius), `radius`, `iteration` (the epoch for this radius, `NA`
#'     for the final assignment; with [som_online()], the number of
#'     presentations of observations so far, the last row being the final
#'     assignment), `error` (the quantisation error of the assignment),
#'     `stable` (whether the assignment did not change) and, for
#'     dissimilarities, kernels and the online algorithm, `oscillating`
#'     (whether it came back to the previous one);
#'   - `data`: the data (a numeric matrix for vector data, scaled when the
#'     specification scales them), when `keep_data` is `TRUE`;
#'   - `weights`: the weights of the observations (`NULL` without weights);
#'   - `history`: when `keep_history` is `TRUE`, the prototypes used by each
#'     assignment, an array with one slice per row of `trace` (units x
#'     variables x assignments for vector data, units x observations x
#'     assignments for dissimilarities and kernels);
#'   - `cache`: intermediate results reused by the computations of
#'     distances to the prototypes of relational and kernel maps;
#'   - `scaling`: for vector data scaled by the specification (the
#'     `scaling` argument of [som_model()]), a list with components
#'     `centre` and `scale`, the values subtracted from and dividing the
#'     variables.
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
#'   dissimilarity data sets, *Neural Computation*, 22(9), 2229--2284.
#'
#'   Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
#'   and related Laplacian methods for social network analysis,
#'   *Neurocomputing*, 71(7--9), 1257--1273.
#' @seealso [som_model()] for the specification of the map,
#'   [autoplot()][autoplot.som_fit()] to display a fitted map,
#'   [quantisation_error()] for its quality.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(7, 7, topology = "hexagonal"))
#' map <- fit(model, X)
#' map
#' summary(map)
#'
#' # the relational SOM on the Euclidean distances
#' rmap <- fit(update(model, init = som_init_random("partition")), dist(X))
#' head(u_matrix(rmap))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(map)
#' ggplot2::autoplot(rmap, type = "u_matrix")
#' @export
fit.som_model <- function(object, data, ..., weights = NULL, keep_data = TRUE,
                          keep_history = FALSE, verbose = FALSE) {
  rlang::check_dots_empty()
  validate_som_model(object)
  check_flag(keep_data)
  check_flag(keep_history)
  check_flag(verbose)
  data <- prepare_data(data)
  check_scaling(object, data)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  fit_som(
    data, object, weights, keep_data, keep_history, verbose,
    call = rlang::current_env()
  )
}

#' Fit a self-organising map to a type of data
#'
#' The internal generic of `fit.som_model()`, with one method per type of
#' data. The arguments are already checked.
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param model the SOM specification.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_data whether to store the data.
#' @param keep_history whether to store the prototypes used by each
#'   assignment.
#' @param verbose whether to report the training.
#' @param call the environment of the call, for the error messages.
#' @returns A fitted map (see `fit.som_model()`).
#' @noRd
fit_som <- function(data, model, weights, keep_data, keep_history, verbose,
                    call) {
  UseMethod("fit_som")
}

#' Create a fitted map from its components
#'
#' @param model the SOM specification.
#' @param prototypes the matrix of the prototypes.
#' @param unit the best matching units of the observations.
#' @param trace the training trace.
#' @param data,weights the data and their weights, or `NULL`.
#' @param cache intermediate results of the variant.
#' @param history the prototypes used by each assignment, or `NULL`.
#' @param class the class specific to the type of data.
#' @returns An object of class `class` and `"som_fit"`.
#' @noRd
new_som_fit <- function(model, prototypes, unit, trace, data = NULL,
                        weights = NULL, cache = list(), history = NULL,
                        class) {
  structure(
    list(
      model = model, prototypes = prototypes, unit = as.integer(unit),
      trace = trace, data = data, weights = weights, cache = cache,
      history = history
    ),
    class = c(class, "som_fit")
  )
}

#' Prepare the data of a fit
#'
#' Checks the data and turns vector data into a numeric matrix, keeping the
#' names of the variables.
#'
#' @param data the data.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A numeric matrix, or `data` itself for a `"dist"` object or a
#'   kernel matrix.
#' @noRd
prepare_data <- function(data, arg = rlang::caller_arg(data),
                         call = rlang::caller_env()) {
  if (inherits(data, "dist") || inherits(data, "kernel_matrix")) {
    return(data)
  }
  if (is.data.frame(data)) {
    numeric <- vapply(data, is.numeric, logical(1))
    if (!all(numeric)) {
      # nolint next: object_usage_linter. Used in a cli message.
      others <- names(data)[!numeric]
      cli::cli_abort(
        c("The variables of {.arg {arg}} must be numeric",
          "x" = "{cli::qty(length(others))}Variable{?s} {.field {others}}
            {?is/are} not numeric."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    data <- as.matrix(data)
  } else if (is.numeric(data) && is.null(dim(data))) {
    data <- as.matrix(data)
  }
  if (!(is.matrix(data) && is.numeric(data))) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numeric matrix or data frame, a {.cls dist}
        object or a kernel matrix",
        "x" = "{.arg {arg}} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (anyNA(data)) {
    cli::cli_abort(
      c("{.arg {arg}} must not contain missing values",
        "x" = "{.arg {arg}} contains {.val {sum(is.na(data))}} missing
          value{?s}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  data
}

#' Number of observations and type of prepared data
#'
#' @param data the data, prepared by `prepare_data()`.
#' @returns `data_size()` returns the number of observations, `data_type()`
#'   `"numerical"`, `"relational"` or `"kernel"`.
#' @noRd
data_size <- function(data) {
  if (inherits(data, "dist")) attr(data, "Size") else nrow(data)
}

#' @rdname data_size
#' @noRd
data_type <- function(data) {
  if (inherits(data, "dist")) {
    "relational"
  } else if (inherits(data, "kernel_matrix")) {
    "kernel"
  } else {
    "numerical"
  }
}
