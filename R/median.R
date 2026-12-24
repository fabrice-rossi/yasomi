#' Median training algorithm of a self-organising map
#'
#' `som_median()` gives the median training algorithm of a self-organising
#' map of dissimilarities, for [som_model()]: the prototypes are
#' observations (Kohonen and Somervuo, 1998, 2002). It is a batch algorithm:
#' at each epoch, every observation is assigned to the unit of its least
#' dissimilar prototype, then the prototype of every unit \eqn{u} becomes
#' the *generalised median* of the observations weighted by the influences
#' of their units on \eqn{u}, the observation \eqn{x_j} that minimises
#' \deqn{\sum_{i=1}^n w_i h(c(i), u) d(x_i, x_j),}{sum_i w_i h(c(i), u)
#' d(x_i, x_j),}
#' where \eqn{w_i} is the weight of the observation \eqn{x_i}, \eqn{c(i)}
#' its unit, \eqn{h} the neighbourhood kernel and \eqn{d} the dissimilarity.
#' Grouping the observations by unit, these sums are computed in
#' \eqn{O(n^2 + n K^2)}{O(n^2 + n K^2)} operations for \eqn{n} observations
#' and \eqn{K} units (Conan-Guez et al., 2006).
#'
#' The median algorithm needs no property of the dissimilarities: unlike the
#' relational map (see [fit()]), it applies to dissimilarities that are not
#' Euclidean, and its prototypes are actual observations, which is easier to
#' interpret. As in the batch algorithm ([som_batch()]), the annealing is
#' `"continuous"` (one epoch per radius) or `"stepwise"`, and the training
#' ends with an assignment. The initial prototypes are the observations
#' closest to those of the initialisation of the specification (by the
#' relational formula, see [fit()]); with `som_init_random("observations")`
#' or `som_init_random("kmeans++")`, they are observations drawn at
#' random.
#'
#' A fitted median map is a relational map (class `"som_relational"`)
#' whose prototypes have a single coefficient equal to one, that of their
#' observation, so that the squared dissimilarities between the
#' observations and the prototypes given by the relational formula are the
#' squared dissimilarities to these observations: [predict()], the quality
#' measures and the displays of relational maps apply to it. The fitted map
#' has an additional component, `medians`, the indices of the observations
#' that are the prototypes.
#'
#' @inheritParams som_batch
#' @param max_iter the maximum number of epochs for one radius in the
#'   `"stepwise"` annealing (75 by default; 1, its only meaningful value, in
#'   the `"continuous"` annealing).
#' @param cut the minimal total influence of the observations on a unit for
#'   its prototype to be updated.
#' @returns An object of class `"som_median"` and `"som_algorithm"`, a list
#'   with components `annealing`, `max_iter` and `cut`.
#' @references Kohonen, T. and Somervuo, P. (1998) Self-organizing maps of
#'   symbol strings, *Neurocomputing*, 21(1--3), 19--30.
#'
#'   Kohonen, T. and Somervuo, P. (2002) How to make large self-organizing
#'   maps for nonvectorial data, *Neural Networks*, 15(8--9), 945--952.
#'
#'   Conan-Guez, B., Rossi, F. and El Golli, A. (2006) Fast algorithm and
#'   implementation of dissimilarity self-organizing maps, *Neural
#'   Networks*, 19(6--7), 855--863.
#' @family SOM fitting
#' @examples
#' model <- som_model(som_grid(4, 3), algorithm = som_median())
#' cities <- fit(model, eurodist)
#' # the prototypes are cities
#' matrix(labels(eurodist)[cities$medians], 3, byrow = TRUE)
#' @export
som_median <- function(annealing = c("continuous", "stepwise"),
                       max_iter = NULL, cut = 1e-7) {
  annealing <- rlang::arg_match(annealing)
  if (is.null(max_iter)) {
    max_iter <- switch(annealing,
      stepwise = 75,
      continuous = 1
    )
  }
  check_count(max_iter)
  check_number(cut)
  structure(list(annealing = annealing, max_iter = max_iter, cut = cut),
    class = c("som_median", "som_algorithm")
  )
}

#' @export
format.som_median <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text(algorithm_description(x))
  })
}

#' @export
print.som_median <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Abort on the median algorithm for data that are not dissimilarities
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param call the environment of the call, for the error message.
#' @returns Does not return.
#' @noRd
abort_median <- function(data, call) {
  cli::cli_abort(
    c("The median algorithm needs dissimilarities",
      "x" = "The data are {type_description(data_type(data))}.",
      "i" = "Give a {.cls dist} object, such as {.code dist(data)}."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Median SOM training loop
#'
#' Runs the median algorithm (see `som_median()`) in the annealing mode
#' given by `control$mode`, with the same sequence of assignments and
#' updates as the compiled batch loop of the numerical SOM.
#'
#' @param somgrid the prior structure.
#' @param data the dissimilarities, a `"dist"` object.
#' @param prototypes the coefficients of the initial prototypes (one row
#'   per unit).
#' @param weights the weights of the observations, or `NULL`.
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes` (the coefficients of the
#'   prototypes, one per row, a single one being non zero), `medians`,
#'   `unit`, `trace`, `history` and `cache` (as for the relational SOM).
#' @noRd
median_som <- function(somgrid, data, prototypes, weights, control) {
  d <- as.matrix(data)
  n <- nrow(d)
  units <- somgrid$size
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  one_hot <- function(medians) {
    coefficients <- matrix(0, units, n)
    coefficients[cbind(seq_len(units), medians)] <- 1
    coefficients
  }
  # assigns the observations to the units of the current medians
  assign <- function(state) {
    distances <- d[, state$medians, drop = FALSE]
    unit <- max.col(-distances, ties.method = "first")
    list(
      unit = unit,
      error = sum(weights * distances[cbind(seq_len(n), unit)]^2) /
        sum(weights),
      prototypes = one_hot(state$medians)
    )
  }
  # the generalised medians for the current assignment
  update <- function(state, radius) {
    nv <- neighborhood(somgrid, radius, control$kernel.fun,
      normalised = control$normalised
    )
    sums <- cpp_partial_sums(state$unit, units, d, weights)$ps
    norms <- nv %*% weighted_counts(state$unit, weights, units)
    candidates <- max.col(-(nv %*% sums), ties.method = "first")
    updated <- norms > control$cut
    state$medians[updated] <- candidates[updated]
    state
  }
  result <- batch_schedule(
    control,
    list(unit = rep(1L, n), medians = closest_observations(prototypes, d^2)),
    assign, update
  )
  medians <- result$state$medians
  coefficients <- one_hot(medians)
  colnames(coefficients) <- colnames(prototypes)
  list(
    prototypes = coefficients, medians = medians, unit = result$state$unit,
    trace = result$trace, history = result$history,
    cache = list(Dalpha = d[, medians, drop = FALSE]^2, nf = double(units))
  )
}

#' Observations closest to relational prototypes
#'
#' @param prototypes the coefficients of the prototypes (one row per unit).
#' @param diss the squared dissimilarities.
#' @returns The index of the observation closest to each prototype by the
#'   relational formula (the first one in case of ties).
#' @noRd
closest_observations <- function(prototypes, diss) {
  d_alpha <- tcrossprod(diss, prototypes)
  nf <- 0.5 * rowSums((prototypes %*% diss) * prototypes)
  distances <- sweep(d_alpha, 2, nf)
  max.col(-t(distances), ties.method = "first")
}
