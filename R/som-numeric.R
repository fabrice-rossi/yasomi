#' Best matching units of vector data
#'
#' Calls the compiled `cpp_bmu()` (`src/bmu.cpp`); `bmu_r()` is the R
#' reference version.
#'
#' @param prototypes a matrix of prototypes, one per row.
#' @param data a matrix of observations, with the same columns.
#' @param weights optional weights of the observations (1 by default).
#' @param call the environment of the call, for the error messages.
#' @param start `NULL`, or a guess of the closest prototype of each
#'   observation (integers), from which its search starts: the result does
#'   not depend on it, a good guess only shortens the search.
#' @returns A list with components `clusters`, the index of the closest
#'   prototype of each observation, and `error`, the weighted mean of the
#'   squared distances between the observations and their closest
#'   prototypes.
#' @noRd
bmu <- function(prototypes, data, weights, call = rlang::caller_env(),
                start = NULL) {
  check_dimension(data, ncol(prototypes), "one column per variable of the map",
    rows = FALSE, call = call
  )
  if (missing(weights)) {
    weights <- rep(1, nrow(data))
  } else {
    check_weights(weights, nrow(data), call = call)
  }
  cpp_bmu(
    as.matrix(prototypes), as.matrix(data), as.double(weights),
    yasomi_threads(), start
  )
}

#' Best and second best matching units of vector data
#'
#' Calls the compiled `cpp_second_bmu()` (`src/bmu.cpp`).
#'
#' @inheritParams bmu
#' @returns A two-column matrix with the indices of the closest and second
#'   closest prototypes of each observation (indices starting at 1; `NA` for
#'   the second one when there is a single prototype).
#' @noRd
second_bmu <- function(prototypes, data, call = rlang::caller_env()) {
  check_dimension(data, ncol(prototypes), "one column per variable of the map",
    rows = FALSE, call = call
  )
  cpp_second_bmu(as.matrix(prototypes), as.matrix(data), yasomi_threads())
}

#' Best matching units of vector data with Heskes' rule
#'
#' Calls the compiled `cpp_bmu_heskes()` (`src/bmu.cpp`); `bmu_heskes_r()` is
#' the R reference version.
#'
#' @inheritParams bmu
#' @param nv the square matrix of the neighbourhood influences between the
#'   units (see `neighborhood()`).
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation according to Heskes' rule (see `som_model()`), and `error`,
#'   the weighted mean of the squared distances between the observations and
#'   the prototypes of their best matching units.
#' @noRd
bmu_heskes <- function(prototypes, data, nv, weights) {
  check_dimension(data, ncol(prototypes), "one column per variable of the map",
    rows = FALSE
  )
  check_dimension(nv, nrow(prototypes), "one row per prototype")
  check_dimension(nv, nrow(prototypes), "one column per prototype",
    rows = FALSE
  )
  if (missing(weights)) {
    weights <- rep(1, nrow(data))
  } else {
    check_weights(weights, nrow(data))
  }
  ## the compiled code reads the influences on a unit in a column
  cpp_bmu_heskes(
    as.matrix(prototypes), t(nv), as.matrix(data),
    as.double(weights), yasomi_threads()
  )
}


#' @rdname fit_som
#' @noRd
#' @export
fit_som.default <- function(data, model, weights, keep_data, keep_history,
                            verbose, call) {
  if (inherits(model$algorithm, "som_median")) {
    abort_median(data, call)
  }
  coding <- attr(data, "coding")
  attr(data, "coding") <- NULL
  control <- model_control(model, keep_history)
  scaling <- data_scaling(data, weights, model$scaling, coding)
  data <- apply_scaling(data, scaling)
  adaptive <- is_adaptive(model$algorithm$adaptive)
  if (adaptive) {
    check_adaptive(model, data, coding, call)
    warn_random_sparse(model, call)
    control$groups <- adaptive_columns(model$algorithm$adaptive, coding)
    start <- initial_weights(
      total_dispersions(data, weights), control$groups
    )
    prototypes <- adaptive_init(model$init, data, model$grid, weights, start,
      call = call
    )
  } else {
    prototypes <- compute_init(model$init, data, model$grid, weights,
      call = call
    )$prototypes
  }
  result <- if (inherits(model$algorithm, "som_online")) {
    online_som_numeric(
      model$grid, data, prototypes, weights, model, keep_history
    )
  } else if (adaptive) {
    adaptive_som(model$grid, data, prototypes, weights, control, start)
  } else {
    batchsom_lowlevel(
      model$grid, data, prototypes,
      if (is.null(weights)) rep(1, nrow(data)) else weights,
      control
    )
  }
  if (verbose) {
    report_training(result$trace, model)
  }
  phase <- NULL
  if (adaptive && isTRUE(model$algorithm$adaptive$sparse)) {
    phase <- result
    if (model$algorithm$adaptive$refit) {
      result <- refit_vectors(
        model, data, weights, phase, keep_history,
        verbose
      )
    }
  }
  if (adaptive) {
    # the map lives in the space of the weighted variables
    root <- sqrt(result$variable_weights)
    data <- sweep(data, 2, root, "*")
    result$prototypes <- sweep(result$prototypes, 2, root, "*")
    if (!is.null(result$history)) {
      result$history <- sweep(result$history, 2, root, "*")
    }
    scaling <- fold_variable_weights(scaling, result$variable_weights)
  }
  map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
    data = if (keep_data) data, weights = weights,
    history = result$history, class = "som_numeric"
  )
  map$scaling <- scaling
  map$coding <- coding
  map$robust_weights <- result$robust_weights
  map$variable_weights <- result$variable_weights
  map$weight_history <- result$weight_history
  if (!is.null(phase)) {
    map$weight_history <- phase$weight_history
    map$sparse <- sparse_component(map, phase, phase$variable_weights)
  }
  map
}


#' Batch SOM training loop for vector data
#'
#' Calls the compiled `cpp_batch_som()` (`src/som.cpp`), in the annealing
#' mode given by `control$mode`; `batch_som_r()` is the R reference
#' version of the `"stepwise"` mode.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param data a matrix of observations.
#' @param prototypes the matrix of initial prototypes.
#' @param weights the weights of the observations.
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes`, `unit` (the best matching
#'   units), `trace` (the training trace, see `fit.som_model()`),
#'   `history` (the prototypes used by each assignment, when
#'   `control$keep_history` is `TRUE`, `NULL` otherwise) and
#'   `robust_weights` (the robust weights of the observations with robust
#'   updates, `NULL` otherwise).
#' @noRd
batchsom_lowlevel <- function(somgrid, data, prototypes, weights, control) {
  data <- as.matrix(data)
  result <- cpp_batch_som(
    as.matrix(prototypes), data, as.double(weights),
    as.integer(control$assignment.int),
    somgrid$dist, as.double(control$radii),
    as.integer(control$max.iter),
    as.integer(control$kernel.int),
    as.logical(control$normalised),
    as.double(control$cut),
    control$mode == "continuous",
    isTRUE(control$keep_history),
    yasomi_threads(),
    as.integer(control$robust.int),
    as.double(control$tuning),
    control$kmeans
  )
  prototypes <- result$prototypes
  dimnames(prototypes) <- list(NULL, dimnames(data)[[2]])
  history <- result$history
  if (!is.null(history)) {
    dimnames(history) <- list(NULL, dimnames(data)[[2]], NULL)
  }
  list(
    prototypes = prototypes, unit = result$classif, trace = result$trace,
    history = history, robust_weights = result$robust_weights
  )
}
