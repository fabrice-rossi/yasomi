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
#' observation. The coefficients of each prototype sum to one, except for
#' the initial prototypes, for instance those of the PCA initialisation: a
#' relational map then starts with the extended relational formula, which
#' handles any coefficients. Heskes' assignment rule is implemented for
#' vector data only.
#'
#' The optional `weights` of the observations act as replication counts: an
#' observation of weight 2 has the same influence on the fit as two copies of
#' this observation.
#'
#' @param object a SOM specification, created by [som_model()].
#' @param data the data: a numeric matrix or data frame, a `"dist"` object or
#'   a kernel matrix (see Details).
#' @param ... not used.
#' @param weights optional weights of the observations (see Details).
#' @param keep_data whether the data (and their weights) are stored in the
#'   fitted map, which some functions need (e.g. [kaski_lagus_error()] without
#'   new data, [plot.som_fit()] with `mode = "data"`).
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
#'     for the final assignment), `error` (the quantisation error of the
#'     assignment), `stable` (whether the assignment did not change) and,
#'     for dissimilarities and kernels, `oscillating` (whether it came back
#'     to the previous one);
#'   - `data` and `weights`: the data (a numeric matrix for vector data) and
#'     their weights (`NULL` without weights), when `keep_data` is `TRUE`;
#'   - `cache`: intermediate results reused by the computations of
#'     distances to the prototypes of relational and kernel maps.
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
#'   dissimilarity data sets, *Neural Computation*, 22(9), 2229--2284.
#'
#'   Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
#'   and related Laplacian methods for social network analysis,
#'   *Neurocomputing*, 71(7--9), 1257--1273.
#' @seealso [som_model()] for the specification of the map, [u_matrix()] and
#'   [plot.som_fit()] to display a fitted map, [quantisation_error()] for its
#'   quality.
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
#' u_matrix(rmap)
#' @export
fit.som_model <- function(object, data, ..., weights = NULL, keep_data = TRUE,
                          verbose = FALSE) {
  rlang::check_dots_empty()
  validate_som_model(object)
  check_flag(keep_data)
  check_flag(verbose)
  data <- prepare_data(data)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  fit_som(data, object, weights, keep_data, verbose, call = rlang::current_env())
}

#' Fit a self-organising map to a type of data
#'
#' The internal generic of `fit.som_model()`, with one method per type of
#' data. The arguments are already checked.
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param model the SOM specification.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_data whether to store the data and the weights.
#' @param verbose whether to report the training.
#' @param call the environment of the call, for the error messages.
#' @returns A fitted map (see `fit.som_model()`).
#' @noRd
fit_som <- function(data, model, weights, keep_data, verbose, call) {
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
#' @param class the class specific to the type of data.
#' @returns An object of class `class` and `"som_fit"`.
#' @noRd
new_som_fit <- function(model, prototypes, unit, trace, data = NULL,
                        weights = NULL, cache = list(), class) {
  structure(
    list(
      model = model, prototypes = prototypes, unit = as.integer(unit),
      trace = trace, data = data, weights = weights, cache = cache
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

#' Initial prototypes for a type of data
#'
#' `init_pca()` positions the prototypes in the plane of the first two
#' principal axes, `init_random()` draws them at random (see
#' `som_init_pca()`).
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param method the random method, in the names of yasomi 0.3:
#'   `"prototypes"`, `"random"` or `"cluster"`.
#' @returns `init_pca()` returns a list with a component `prototypes` (and,
#'   for dissimilarities, components `D` and `data_norms`, see
#'   `compute_init()`); `init_random()` returns the matrix of the
#'   prototypes.
#' @noRd
init_pca <- function(data, grid, weights) {
  UseMethod("init_pca")
}

#' @rdname init_pca
#' @noRd
init_random <- function(data, grid, method, weights) {
  UseMethod("init_random")
}

#' Report the training of a self-organising map
#'
#' Reports the quantisation error reached with each radius and, in the
#' `"stepwise"` annealing mode, the number of epochs and whether the
#' partition was stable or oscillating, as a message of class
#' `"yasomi_message_training"`.
#'
#' @param trace the training trace, a data frame with columns `step`,
#'   `radius`, `iteration`, `error`, `stable` and optionally `oscillating`.
#' @param model the SOM specification.
#' @returns `NULL`, invisibly.
#' @noRd
report_training <- function(trace, model) {
  if (is.null(trace$oscillating)) {
    trace$oscillating <- FALSE
  }
  continuous <- model$algorithm$annealing == "continuous"
  epochs <- trace[!is.na(trace$iteration), ]
  lines <- vapply(split(epochs, epochs$step), function(step) {
    last <- nrow(step)
    epochs <- sprintf("%d epoch%s", last, if (last > 1) "s" else "")
    status <- if (continuous) {
      ""
    } else if (step$stable[last]) {
      paste0(" after ", epochs, " (stable)")
    } else if (step$oscillating[last]) {
      paste0(" after ", epochs, " (oscillating)")
    } else {
      paste0(" after ", epochs, " (not stable)")
    }
    paste0(
      "Radius ", format(step$radius[1], digits = 4), ": error ",
      format(step$error[last], digits = 6), status
    )
  }, character(1))
  mode <- if (continuous) "Continuous" else "Stepwise"
  neighbourhood <- paste0(
    model$neighbourhood,
    if (model$normalised) " (normalised)" else ""
  )
  final_error <- trace$error[nrow(trace)]
  cli::cli_inform(
    c(
      "i" = "{mode} annealing over {length(model$radii)} radi{?us/i},
        {neighbourhood} neighbourhood, {model$assignment} assignment rule.",
      rlang::set_names(lines, rep("*", length(lines))),
      "v" = "Final quantisation error: {format(final_error, digits = 6)}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
