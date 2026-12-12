#' Batch SOM with adaptive weights of the variables
#'
#' Runs the batch algorithm on vector data with the squared distances
#' \eqn{\sum_j \lambda_j (x_j - m_j)^2}, whose weights \eqn{\lambda_j}
#' (one per variable, of product 1) are updated after each update of the
#' prototypes by the closed form of de Carvalho et al. (2016): with
#' \eqn{S_j} the sum over the observations and the units of the influences
#' times the squared differences on the variable \eqn{j}, \eqn{\lambda_j =
#' (\prod_l S_l)^{1/p} / S_j}{lambda[j] = prod(S)^(1/p) / S[j]}. The
#' assignments use the compiled search of the best matching units on the
#' data multiplied by \eqn{\sqrt{\lambda_j}}{sqrt(lambda[j])}.
#'
#' @param somgrid the prior structure.
#' @param data a numeric matrix without missing values.
#' @param prototypes the initial prototypes.
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes` (in the space of the
#'   data), `unit`, `trace`, `history` (as for `batchsom_lowlevel()`) and
#'   `variable_weights`, the final weights of the variables.
#' @noRd
adaptive_som <- function(somgrid, data, prototypes, weights, control) {
  n <- nrow(data)
  units <- somgrid$size
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  squares <- data^2
  unit_sums <- function(values, unit) {
    sums <- matrix(0, units, ncol(values))
    grouped <- rowsum(weights * values, unit)
    sums[as.integer(rownames(grouped)), ] <- grouped
    sums
  }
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
    sums <- nv %*% unit_sums(data, state$unit)
    norms <- drop(nv %*% weighted_counts(state$unit, weights, units))
    updated <- norms > control$cut
    state$prototypes[updated, ] <- (sums / norms)[updated, ]
    # the weights of the variables, for the new prototypes
    m <- state$prototypes
    dispersion <- colSums(
      nv %*% unit_sums(squares, state$unit) - 2 * m * sums + norms * m^2
    )
    state$lambda <- adaptive_weights(dispersion, state$lambda)
    state
  }
  prototypes <- as.matrix(prototypes)
  result <- batch_schedule(
    control,
    list(
      unit = rep(1L, n), prototypes = prototypes,
      lambda = rep(1, ncol(data))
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
#' @param dispersion the dispersions \eqn{S_j}{S[j]}.
#' @param previous the current weights, kept when all the dispersions are
#'   null.
#' @returns The weights.
#' @noRd
adaptive_weights <- function(dispersion, previous) {
  largest <- max(dispersion)
  if (!(largest > 0)) {
    return(previous)
  }
  dispersion <- pmax(dispersion, 1e-10 * largest)
  exp(mean(log(dispersion))) / dispersion
}

#' Check that a map with adaptive weights of the variables can be fitted
#'
#' @param model the SOM specification.
#' @param data the (scaled) numeric matrix.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_adaptive <- function(model, data, call) {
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
  invisible(NULL)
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
