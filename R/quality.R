#' Quantisation error of a self-organising map
#'
#' `quantisation_error()` computes the quantisation error of a fitted
#' self-organising map on a data set: the mean of the squared distances
#' between each observation and the prototype of its best matching unit. The
#' distances are Euclidean distances for vector data, are given by the
#' relational formula for dissimilarities and are computed in the feature
#' space for kernels, so that the three definitions agree when the
#' dissimilarities are Euclidean distances and the kernel is the linear one.
#'
#' Without `new_data`, the result is the quantisation error at the end of the
#' training, weighted by the weights of the observations: the last error of
#' the `trace` component of a fitted map, or of the `errors` component of a
#' k-means clustering (which does not handle new data). With `new_data`, the
#' best matching units are given by [predict()][predict.som_numeric()],
#' whose documentation describes the representation of new data for each
#' type of map.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   or a k-means clustering, an object of class `"kmeans_fit"` (see
#'   [fit.kmeans_model()]).
#' @param new_data optional new observations, represented as for
#'   [predict()][predict.som_numeric()].
#' @param weights optional weights of the observations of `new_data`, which
#'   act as replication counts, as in [fit()]. Without `new_data`, the
#'   weights of the training data are used.
#' @param ... additional arguments passed to
#'   [predict()][predict.som_numeric()] with `new_data`: `new_data_norms` for
#'   a kernel map.
#' @returns The quantisation error (a single number) of the map on the data
#'   used to fit it if `new_data` is `NULL`, on `new_data` otherwise.
#' @seealso [som_tune()] to use it as a tuning criterion.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' model <- som_model(som_grid(6, 6, topology = "hexagonal"))
#' map <- fit(model, X[train, ])
#' quantisation_error(map)
#' quantisation_error(map, X[-train, ])
#'
#' # a larger grid gives in general a lower quantisation error
#' map <- fit(update(model, grid = som_grid(12, 12, topology = "hexagonal")), X)
#' quantisation_error(map)
#'
#' # the relational SOM, on new data
#' rmap <- fit(model, dist(X[train, ]))
#' quantisation_error(rmap, as.matrix(dist(X))[train, -train])
#' @export
quantisation_error <- function(object, new_data = NULL, weights = NULL,
                               ...) {
  UseMethod("quantisation_error")
}

#' @export
quantisation_error.som_fit <- function(object, new_data = NULL,
                                       weights = NULL, ...) {
  if (is.null(new_data)) {
    rlang::check_dots_empty()
    check_new_data_weights(weights, new_data)
    object$trace$error[nrow(object$trace)]
  } else {
    units <- new_data_units(object, new_data, ..., call = rlang::current_env())
    check_new_data_weights(weights, new_data, nrow(units))
    weighted_average(units$.distance^2, weights)
  }
}

#' Kaski and Lagus' error measure of a self-organising map
#'
#' `kaski_lagus_error()` computes the error measure of a fitted
#' self-organising map defined by Kaski and Lagus (1996). It combines the
#' quantisation error with a measure of continuity: close observations in the
#' original space should be mapped to close units in the prior structure.
#'
#' For each observation, the error is the distance between the observation
#' and the prototype of its best matching unit, plus the length of the
#' shortest path from this unit to the second best matching unit of the
#' observation, in the graph whose nodes are the units, whose edges link
#' direct neighbours in the prior structure, and whose edge lengths are the
#' distances between the corresponding prototypes (see
#' [prototype_distances()]). The measure is the mean of these errors over
#' the observations, weighted by the weights of the observations (those of
#' the training data, or `weights` with `new_data`).
#'
#' The distances are computed as for [quantisation_error()]. For a relational
#' map, negative squared dissimilarities given by the relational formula are
#' replaced by zero, with a warning.
#'
#' @inheritParams quantisation_error
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @returns The error measure (a single number) of the map on the data used
#'   to fit it if `new_data` is `NULL` (those data must have been kept in the
#'   fitted map, with `keep_data = TRUE` in [fit()], except for a relational
#'   map), on `new_data` otherwise.
#' @seealso [som_tune()] to use it as a tuning criterion.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' grid <- som_grid(8, 8, topology = "hexagonal")
#'
#' # random initialisation (generally of medium quality)
#' map <- fit(som_model(grid, init = som_init_random()), X)
#' quantisation_error(map)
#' kaski_lagus_error(map)
#'
#' # PCA initialisation (generally better)
#' map <- fit(som_model(grid), X)
#' quantisation_error(map)
#' kaski_lagus_error(map)
#'
#' # the same map on the Euclidean distances
#' kaski_lagus_error(fit(som_model(grid), dist(X)))
#' @export
kaski_lagus_error <- function(object, new_data = NULL, weights = NULL,
                              ...) {
  UseMethod("kaski_lagus_error")
}

#' @export
kaski_lagus_error.som_fit <- function(object, new_data = NULL,
                                      weights = NULL, ...) {
  if (is.null(new_data)) {
    rlang::check_dots_empty()
    check_new_data_weights(weights, new_data)
    terms <- kaski_lagus_training_terms(object)
    weights <- object$weights
  } else {
    pred <- new_data_units(object, new_data, ...,
      second_unit = TRUE,
      call = rlang::current_env()
    )
    check_new_data_weights(weights, new_data, nrow(pred))
    terms <- list(
      quant = pred$.distance,
      winners = cbind(pred$.unit, pred$.second_unit)
    )
  }
  pdist <- as.matrix(prototype_distances(object), path = TRUE)
  weighted_average(terms$quant + pdist[terms$winners], weights)
}

#' Terms of Kaski and Lagus' error measure on the training data
#'
#' @param object a fitted map.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `quant`, the distance between each
#'   training observation and the prototype of its best matching unit, and
#'   `winners`, a two-column matrix with its best and second best matching
#'   units.
#' @noRd
kaski_lagus_training_terms <- function(object, call = rlang::caller_env()) {
  if (inherits(object, "som_relational")) {
    ## the relational formula with the cached products
    second <- relational_second_bmu(object$cache$Dalpha, object$cache$nf)
    return(list(quant = sqrt(second$error), winners = second$winners))
  }
  if (is.null(object$data)) {
    abort_missing_data(
      "Kaski and Lagus' error measure without {.arg new_data}",
      call = call
    )
  }
  if (inherits(object, "som_kernel")) {
    second <- kernelsomsecondbmu(object$prototypes, object$data)
    list(quant = sqrt(second$error), winners = second$winners)
  } else {
    pred <- new_data_units(object, object$data, second_unit = TRUE, call = call)
    list(quant = pred$.distance, winners = cbind(pred$.unit, pred$.second_unit))
  }
}
