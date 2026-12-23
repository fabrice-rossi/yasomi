#' Batch SOM with adaptive weights of the variables
#'
#' Runs the batch algorithm on vector data with the squared distances
#' \eqn{\sum_j \lambda_j (x_j - m_j)^2}, with one weight \eqn{\lambda_j} per
#' variable. The weights have a product of 1. They start from
#' `initial_weights()` (standardised variables), and are updated after each
#' update of the prototypes by the closed form of de Carvalho et al. (2016):
#' \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] = prod(S)^(1/p) /
#' S[j]}, where \eqn{S_j} is the sum over the observations and the units of
#' the influences times the squared differences on the variable \eqn{j}. The
#' assignments use the compiled search of the best matching units on the
#' data multiplied by \eqn{\sqrt{\lambda_j}}{sqrt(lambda[j])}.
#'
#' @param somgrid the prior structure.
#' @param data a numeric matrix without missing values.
#' @param prototypes the initial prototypes.
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @param start the initial weights of the variables.
#' @returns A list with components `prototypes` (in the space of the
#'   data), `unit`, `trace`, `history` (as for `batchsom_lowlevel()`) and
#'   `variable_weights`, the final weights of the variables.
#' @noRd
adaptive_som <- function(somgrid, data, prototypes, weights, control,
                         start) {
  n <- nrow(data)
  units <- somgrid$size
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  squares <- data^2
  groups <- adaptive_groups(control$adaptive)
  assign <- function(state) {
    root <- sqrt(state$lambda)
    winners <- cpp_bmu(
      sweep(state$prototypes, 2, root, "*"), sweep(data, 2, root, "*"),
      weights, yasomi_threads()
    )
    list(
      unit = as.integer(winners$clusters), error = winners$error,
      prototypes = state$prototypes
    )
  }
  update <- function(state, radius) {
    nv <- neighborhood(somgrid, radius, control$kernel.fun,
      normalised = control$normalised
    )
    sums <- nv %*% weighted_unit_sums(data, state$unit, weights, units)
    norms <- drop(nv %*% weighted_counts(state$unit, weights, units))
    updated <- norms > control$cut
    state$prototypes[updated, ] <- (sums / norms)[updated, ]
    # the weights of the variables, for the new prototypes
    m <- state$prototypes
    dispersion <- colSums(
      nv %*% weighted_unit_sums(squares, state$unit, weights, units) -
        2 * m * sums + norms * m^2
    )
    state$lambda <- adaptive_weights(dispersion, state$lambda, groups)
    state
  }
  prototypes <- as.matrix(prototypes)
  result <- batch_schedule(
    control,
    list(
      unit = rep(1L, n), prototypes = prototypes,
      lambda = start
    ),
    assign, update
  )
  prototypes <- result$state$prototypes
  dimnames(prototypes) <- list(NULL, colnames(data))
  history <- result$history
  if (!is.null(history)) {
    dimnames(history) <- list(NULL, colnames(data), NULL)
  }
  lambda <- result$state$lambda
  names(lambda) <- colnames(data)
  list(
    prototypes = prototypes, unit = result$state$unit,
    trace = result$trace, history = history, variable_weights = lambda
  )
}

#' Weights of product one adapted to dispersions
#'
#' The weights \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] =
#' prod(S)^(1/p) / S[j]} that minimise \eqn{\sum_j \lambda_j S_j}{sum_j
#' lambda[j] S[j]} under the constraint that their product is one (de
#' Carvalho et al., 2016). A null dispersion would give an infinite weight:
#' the dispersions are bounded below by `1e-10` times the largest one.
#'
#' With groups, the dispersions of a group are summed, and its weight
#' given to each of its members.
#'
#' @param dispersion the dispersions \eqn{S_j}{S[j]}.
#' @param previous the current weights, kept when all the dispersions are
#'   null.
#' @param groups the groups (integers from 1), or `NULL` for one weight per
#'   dispersion.
#' @returns The weights, one per dispersion.
#' @noRd
adaptive_weights <- function(dispersion, previous, groups = NULL) {
  largest <- max(dispersion)
  if (!(largest > 0)) {
    return(previous)
  }
  if (!is.null(groups)) {
    total <- as.vector(tapply(dispersion, groups, sum))
    return(adaptive_weights(total, previous)[groups])
  }
  dispersion <- pmax(dispersion, 1e-10 * largest)
  exp(mean(log(dispersion))) / dispersion
}

#' Initial adaptive weights
#'
#' The adaptive weights start from the weights that the closed form of
#' `adaptive_weights()` gives to the total dispersions of the views, which
#' are the dispersions of a map of a single unit: inversely proportional to
#' the total dispersions, with a product of 1. The views (variables, groups
#' of variables or dissimilarities) then start standardised, and the map
#' does not depend on their units: neither the closed form nor this start
#' change when a view is multiplied by a constant.
#'
#' @param dispersion the total dispersions of the variables or of the
#'   dissimilarities, given by `total_dispersions()` or
#'   `total_dissimilarity()`.
#' @param groups the groups (integers from 1), or `NULL` for one weight per
#'   dispersion.
#' @returns The initial weights, one per dispersion.
#' @noRd
initial_weights <- function(dispersion, groups = NULL) {
  adaptive_weights(dispersion, rep(1, length(dispersion)), groups)
}

#' Total dispersions of the variables
#'
#' @param data a numeric matrix without missing values.
#' @param weights the weights of the observations, or `NULL`.
#' @returns The weighted mean squared deviation of each variable from its
#'   weighted mean, \eqn{\sum_i w_i (x_{ij} - \bar x_j)^2 / \sum_i w_i}.
#' @noRd
total_dispersions <- function(data, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  centre <- colSums(weights * data) / sum(weights)
  colSums(weights * sweep(data, 2, centre)^2) / sum(weights)
}

#' Total dispersion of a dissimilarity
#'
#' @param squared the matrix of the squared dissimilarities.
#' @param weights the weights of the observations, or `NULL`.
#' @returns Half the weighted mean of the squared dissimilarities,
#'   \eqn{\sum_{i,k} w_i w_k d_{ik}^2 / (2 (\sum_i w_i)^2)}: the total
#'   dispersion of `total_dispersions()`, summed over the variables, when
#'   the dissimilarity is the Euclidean distance between vectors.
#' @noRd
total_dissimilarity <- function(squared, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(squared))
  }
  drop(weights %*% squared %*% weights) / (2 * sum(weights)^2)
}

#' Initial prototypes of a map with adaptive weights
#'
#' The initialisation of the model computed on the data whose variables are
#' multiplied by the square roots of the initial weights (the standardised
#' views), its prototypes given back in the units of the data, so that they
#' do not depend on the units of the views either. Given prototypes are
#' kept as they are.
#'
#' @param init the initialisation of the model.
#' @param data a numeric matrix without missing values.
#' @param grid the prior structure.
#' @param weights the weights of the observations, or `NULL`.
#' @param start the initial weights of the variables.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the initial prototypes.
#' @noRd
adaptive_init <- function(init, data, grid, weights, start, call) {
  if (inherits(init, "som_init_given")) {
    return(compute_init(init, data, grid, weights, call = call)$prototypes)
  }
  root <- sqrt(start)
  prototypes <- compute_init(init, sweep(data, 2, root, "*"), grid, weights,
    call = call
  )$prototypes
  sweep(prototypes, 2, root, "/")
}

#' Adaptive weights of an algorithm
#'
#' @param adaptive the `adaptive` argument of [som_batch()]: `FALSE`,
#'   `TRUE` or a vector of groups.
#' @returns `is_adaptive()` returns whether weights are adapted,
#'   `adaptive_groups()` the groups as integers, or `NULL` for one weight
#'   per variable (or without adaptive weights).
#' @noRd
is_adaptive <- function(adaptive) {
  !is.null(adaptive) && !isFALSE(adaptive)
}

#' @rdname is_adaptive
#' @noRd
adaptive_groups <- function(adaptive) {
  if (is.logical(adaptive)) NULL else as.integer(factor(adaptive))
}

#' Check the `adaptive` argument of `som_batch()`
#'
#' @param adaptive `TRUE`, `FALSE` or a vector of groups (character,
#'   factor or numeric, without missing values).
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_adaptive_argument <- function(adaptive, call = rlang::caller_env()) {
  flag <- rlang::is_bool(adaptive)
  vector <- is.character(adaptive) || is.factor(adaptive) ||
    is.numeric(adaptive)
  groups <- vector && length(adaptive) > 0L && !anyNA(adaptive)
  if (!flag && !groups) {
    cli::cli_abort(
      c("{.arg adaptive} must be {.code TRUE}, {.code FALSE} or a vector
         giving the group of each variable",
        "x" = "It is {.obj_type_friendly {adaptive}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check that the groups of adaptive weights match the data
#'
#' @param groups the groups given by `adaptive_groups()`, or `NULL`.
#' @param count the number of variables or of dissimilarities.
#' @param what what is grouped, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_groups <- function(groups, count, what, call) {
  if (!is.null(groups) && length(groups) != count) {
    cli::cli_abort(
      c("The adaptive weights must give the group of each of the {what}",
        "x" = "{.arg adaptive} has length {length(groups)}, for {count}
               {what}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  invisible(NULL)
}

#' Check that a map with adaptive weights of the variables can be fitted
#'
#' @param model the SOM specification.
#' @param data the (scaled) numeric matrix.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`: the groups are then given per variable of the user, not per
#'   column.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_adaptive <- function(model, data, coding, call) {
  if (model$assignment != "single") {
    abort_assignment(model$assignment, "the adaptive weights of the
      variables", call = call)
  }
  if (anyNA(data)) {
    cli::cli_abort(
      c("The adaptive weights of the variables need data without missing
        values",
        "i" = "Impute the missing values first, e.g. with
               {.fn som_impute}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  count <- if (is.null(coding)) ncol(data) else length(coding$variables)
  check_groups(adaptive_groups(model$algorithm$adaptive), count,
    "variables",
    call = call
  )
  invisible(NULL)
}

#' Groups of the columns sharing an adaptive weight
#'
#' @param adaptive the `adaptive` argument of [som_batch()]: `TRUE` or a
#'   vector giving the group of each variable.
#' @param coding the coding of the variables (see `new_coding()`), or
#'   `NULL`.
#' @returns `adaptive` without a coding; with one, the group of each column
#'   of the coded data: the columns of a variable (the indicators of a
#'   factor) share its group, each variable being its own group with
#'   `adaptive = TRUE`.
#' @noRd
adaptive_columns <- function(adaptive, coding) {
  if (is.null(coding)) {
    return(adaptive)
  }
  groups <- adaptive_groups(adaptive) %||% seq_along(coding$variables)
  groups[coding$assign]
}

#' Fold the weights of the variables into the scaling of the data
#'
#' A distance weighted by \eqn{\lambda_j} is the Euclidean distance between
#' vectors whose variables are multiplied by \eqn{\sqrt{\lambda_j}}: the
#' fitted map keeps its prototypes and its data in this space, the scales
#' of the scaling being divided by \eqn{\sqrt{\lambda_j}}, so that new data
#' are transformed in the same way.
#'
#' @param scaling the scaling of the data (see `data_scaling()`), or
#'   `NULL`.
#' @param lambda the weights of the variables.
#' @returns The scaling, a list with components `centre` and `scale`.
#' @noRd
fold_variable_weights <- function(scaling, lambda) {
  if (is.null(scaling)) {
    scaling <- list(
      centre = stats::setNames(rep(0, length(lambda)), names(lambda)),
      scale = stats::setNames(rep(1, length(lambda)), names(lambda))
    )
  }
  scaling$scale <- scaling$scale / sqrt(lambda)
  scaling
}
