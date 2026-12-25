#' Quantisation error of a self-organising map
#'
#' `quantisation_error()` computes the quantisation error of a fitted
#' self-organising map, or of a k-means clustering, on a data set: the mean
#' of the squared distances between each observation and the prototype of
#' its best matching unit, or of its cluster. The distances are Euclidean
#' distances for vector data, are given by the relational formula for
#' dissimilarities and are computed in the feature space for kernels, so
#' that the three definitions agree when the dissimilarities are Euclidean
#' distances and the kernel is the linear one.
#'
#' Without `new_data`, the result is the quantisation error at the end of the
#' training, weighted by the weights of the observations: the last error of
#' the `trace` component of a fitted map or of a k-means clustering. With
#' `new_data`, the best matching units are given by
#' [predict()][predict.som_numeric()], whose documentation describes the
#' representation of new data for each type of map, and the clusters by
#' [predict()][predict.kmeans_numeric()].
#'
#' `weights` weights the observations of `new_data` or, without `new_data`,
#' replaces the weights of the training observations, for instance to
#' measure the error on a part of them: zero weights leave observations
#' out.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   or a k-means clustering, an object of class `"kmeans_fit"` (see
#'   [fit.kmeans_model()]).
#' @param new_data optional new observations, represented as for
#'   [predict()][predict.som_numeric()].
#' @param weights optional weights of the observations, which act as
#'   replication counts, as in [fit()]: weights of the observations of
#'   `new_data` or, without `new_data`, of the training observations,
#'   replacing those used to fit the map (by default, the weights of the
#'   training data are used).
#' @param ... additional arguments passed to
#'   [predict()][predict.som_numeric()] with `new_data`: `new_data_norms` for
#'   a kernel.
#' @returns The quantisation error (a single number) of the map on the data
#'   used to fit it if `new_data` is `NULL`, on `new_data` otherwise. With
#'   `weights`, those data must have been kept in the fitted map, with
#'   `keep_data = TRUE` in [fit()], except for a relational map.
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
  prototype_error(object, new_data, weights, ...)
}

#' @export
quantisation_error.kmeans_fit <- function(object, new_data = NULL,
                                          weights = NULL, ...) {
  prototype_error(kmeans_map(object), new_data, weights, ...)
}

#' Mean squared distance between observations and their prototypes
#'
#' @param object a fitted map (that of a k-means is given by
#'   `kmeans_map()`).
#' @param new_data,weights,... the arguments of `quantisation_error()`.
#' @param call the environment of the call, for the error messages.
#' @returns The quantisation error.
#' @noRd
prototype_error <- function(object, new_data, weights, ...,
                            call = rlang::caller_env()) {
  if (is.null(new_data)) {
    rlang::check_dots_empty(call = call)
    if (is.null(weights)) {
      return(object$trace$error[nrow(object$trace)])
    }
    weights <- measure_weights(object, weights, NULL, call = call)
    distances <- observation_distances(object,
      what = "The quantisation error with {.arg weights}", call = call
    )
    index <- cbind(seq_along(object$unit), object$unit)
    weighted_average(relational_keep_positive(distances[index]), weights)
  } else {
    units <- new_data_units(object, new_data, ..., call = call)
    weights <- measure_weights(object, weights, new_data, nrow(units),
      call = call
    )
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
#' neighbouring units in the prior structure, and whose edge lengths are
#' the distances between the corresponding prototypes (see
#' [prototype_distances()]). The neighbours are those of
#' [topographic_error()]: the four direct neighbours of a unit in a
#' rectangular grid, eight with `diagonals = TRUE`, and six in a hexagonal
#' grid, whatever the distance of the grid (the diagonal edges shorten the
#' paths). The measure is the mean of these errors over
#' the observations, weighted by the weights of the observations (`weights`,
#' or those of the training data by default). A map with a single unit has
#' no second best matching unit: its paths have no length, and the measure
#' is the mean distance between the observations and the prototype.
#'
#' The distances are computed as for [quantisation_error()]. For a relational
#' map, negative squared dissimilarities given by the relational formula are
#' replaced by zero, with a warning. For a map of a contingency table
#' (KORRESP), the rows are compared with the prototypes on the part of the
#' row profiles, and the lengths of the paths between their units are
#' measured on that part too; likewise for the columns.
#'
#' @inheritParams quantisation_error
#' @inheritParams topographic_error
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @returns The error measure (a single number) of the map on the data used
#'   to fit it if `new_data` is `NULL`, on `new_data` otherwise. Those data
#'   must have been kept in the fitted map, with `keep_data = TRUE` in
#'   [fit()], except for a relational map.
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
                              diagonals = FALSE, ...) {
  UseMethod("kaski_lagus_error")
}

#' @export
kaski_lagus_error.som_fit <- function(object, new_data = NULL,
                                      weights = NULL, diagonals = FALSE,
                                      ...) {
  check_flag(diagonals)
  check_model_metric(object, "Kaski and Lagus' error needs")
  if (is.null(new_data)) {
    rlang::check_dots_empty()
    weights <- measure_weights(object, weights, NULL)
    terms <- kaski_lagus_training_terms(object)
  } else {
    pred <- new_data_units(object, new_data, ...,
      second_unit = TRUE,
      call = rlang::current_env()
    )
    weights <- measure_weights(object, weights, new_data, nrow(pred))
    terms <- list(
      quant = pred$.distance,
      winners = cbind(pred$.unit, pred$.second_unit)
    )
  }
  if (inherits(object, "som_korresp")) {
    ## the rows (columns) and their units are compared on the part of the
    ## row (column) profiles: so are the paths between the units
    lengths <- korresp_path_lengths(object, terms$winners, diagonals)
  } else {
    lengths <- prototype_path_lengths(
      prototype_distances(object),
      terms$winners, diagonals
    )
  }
  ## a single unit has no second best matching unit, hence no path
  if (object$model$grid$size == 1L) {
    lengths <- 0
  }
  weighted_average(terms$quant + lengths, weights)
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
  if (inherits(object, "som_kernel")) {
    if (is.null(object$data)) {
      abort_missing_data(
        "Kaski and Lagus' error measure without {.arg new_data}",
        call = call
      )
    }
    second <- kernelsomsecondbmu(object$prototypes, object$data)
    return(list(quant = sqrt(second$error), winners = second$winners))
  }
  # the data kept in the map are already scaled: they are not new data
  distances <- observation_distances(object,
    what = "Kaski and Lagus' error measure", call = call
  )
  winners <- winning_units(distances)
  list(
    quant = sqrt(distances[cbind(seq_len(nrow(winners)), winners[, 1])]),
    winners = winners
  )
}

#' Topographic error of a self-organising map
#'
#' `topographic_error()` computes the topographic error of a fitted
#' self-organising map (Kiviluoto, 1996): the proportion of the observations
#' whose best and second best matching units are not neighbours in the prior
#' structure. It measures the continuity of the mapping from the data to the
#' grid: a well organised map, whose neighbouring units have close
#' prototypes, has a low topographic error; a folded or twisted map a high
#' one.
#'
#' Two units are neighbours when they are adjacent in the lattice of the
#' prior structure (see [som_grid()]), across the edges of a cylinder or a
#' torus too: a unit has six neighbours in a hexagonal grid and four in a
#' rectangular one (the diagonal units are not neighbours), as in the SOM
#' Toolbox (Vesanto et al., 2000), eight with `diagonals = TRUE`; fewer on
#' the edges of a grid that do not wrap. The neighbours do not depend on
#' the distance of the grid, so that maps trained with different distances
#' are compared on the same neighbours. With the maximum distance or
#' Letrémy's, the diagonal units are at distance 1: `diagonals = TRUE` then
#' counts as neighbours all the units at distance at most 1.
#' [connectivity()], [topographic_function()] and [kaski_lagus_error()]
#' use the same neighbours.
#'
#' The best and second best matching units are those of the distances
#' between the observations and all the prototypes, as for
#' [kaski_lagus_error()]. The proportion is weighted by the weights of the
#' observations (`weights`, or those of the training data by default).
#' A map with a single unit has no topographic error.
#'
#' @inheritParams quantisation_error
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours: eight neighbours per unit instead of the four direct ones
#'   (`FALSE`, default). No effect on a hexagonal grid, whose units have six
#'   neighbours.
#' @returns The topographic error, a proportion between 0 and 1, of the map
#'   on the data used to fit it if `new_data` is `NULL`, on `new_data`
#'   otherwise. Those data must have been kept in the fitted map, with
#'   `keep_data = TRUE` in [fit()], except for a relational map.
#' @references Kiviluoto, K. (1996) Topology preservation in self-organizing
#'   maps, in: *Proceedings of the International Conference on Neural
#'   Networks (ICNN'96)*, IEEE, vol. 1, pp. 294--299.
#'
#'   Pölzlbauer, G. (2004) Survey and comparison of quality measures for
#'   self-organizing maps, in: J. Paralič, G. Pölzlbauer and A. Rauber
#'   (eds.), *Proceedings of the Fifth Workshop on Data Analysis (WDA'04)*,
#'   Elfa Academic Press, pp. 67--82.
#'
#'   Vesanto, J., Himberg, J., Alhoniemi, E. and Parhankangas, J. (2000) *SOM
#'   Toolbox for Matlab 5*, Report A57, Helsinki University of Technology.
#' @family quality measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#'
#' # with a final radius of 0, the last steps of the training ignore the
#' # neighbourhoods: the quantisation error is low, the topographic error high
#' map <- fit(som_model(grid), X)
#' c(quantisation_error(map), topographic_error(map))
#'
#' # a larger final radius keeps the map organised
#' map <- fit(som_model(grid, min_radius = 1), X)
#' c(quantisation_error(map), topographic_error(map))
#'
#' # on a rectangular grid, the diagonal units can count as neighbours
#' map <- fit(som_model(som_grid(8, 6, distance = "maximum")), X)
#' c(topographic_error(map), topographic_error(map, diagonals = TRUE))
#' @export
topographic_error <- function(object, new_data = NULL, weights = NULL,
                              diagonals = FALSE, ...) {
  UseMethod("topographic_error")
}

#' @export
topographic_error.som_fit <- function(object, new_data = NULL, weights = NULL,
                                      diagonals = FALSE, ...) {
  call <- rlang::current_env()
  check_flag(diagonals)
  if (is.null(new_data)) {
    weights <- measure_weights(object, weights, NULL)
  }
  distances <- observation_distances(object, new_data, ...,
    what = "The topographic error", call = call
  )
  if (!is.null(new_data)) {
    weights <- measure_weights(object, weights, new_data, nrow(distances))
  }
  winners <- winning_units(distances)
  if (anyNA(winners[, 2])) {
    return(0)
  }
  neighbours <- neighbour_matrix(object$model$grid, diagonals)
  weighted_average(!neighbours[winners], weights)
}

#' Energy of a self-organising map
#'
#' `som_energy()` computes the energy of a fitted self-organising map,
#' Heskes' (1999) criterion: the weighted mean over the observations of
#' \deqn{\min_j \sum_k h_{jk} \|x_i - m_k\|^2,}{min_j sum_k h_jk ||x_i -
#' m_k||^2,} where \eqn{m_k}{m_k} is the prototype of unit `k` and
#' \eqn{h_{jk}}{h_jk} the influence of unit `k` on unit `j` at the given
#' radius, computed with the neighbourhood kernel and the normalisation of
#' the map (see the section "Neighbourhood kernels" of [som_model()]). The
#' energy is a quantisation error in which each observation is represented
#' by the neighbourhood of a unit rather than by a single prototype: it
#' accounts both for the quantisation and for the organisation of the map.
#' The distortion of [distortion_decomposition()] (Vesanto, Sulkava and
#' Hollmén, 2003) keeps instead the best matching unit of each observation,
#' the unit of its closest prototype: it is never smaller than the energy.
#'
#' The unit `j` that minimises the sum is the best matching unit of Heskes'
#' assignment rule (`assignment = "heskes"` in [som_model()]): with this
#' rule and unnormalised influences (`normalised = FALSE`), the batch
#' algorithm minimises the energy at a fixed radius, which decreases from
#' an assignment to the next (Heskes, 1999); with normalised influences, the
#' batch update is not the one that minimises the energy, which can then
#' increase slightly (see the section "Neighbourhood kernels" of
#' [som_model()]). With unnormalised influences, the sums of the units of
#' the border of the grid, which have fewer neighbours, have fewer terms:
#' these units minimise the sum more often than those of the centre.
#' Normalised influences (the default) avoid this border effect: their sums
#' are weighted means of the squared distances. The energy
#' depends on the radius: when the neighbourhood of each unit reduces to the
#' unit itself (radius 0 with the `"linear"` and `"zero_one"` kernels), it
#' is the quantisation error of the best matching units (that of
#' [quantisation_error()] with `new_data`). The distances are computed as for
#' [quantisation_error()]; negative squared distances are replaced by zero,
#' with a warning. They are given by the relational formula or by a kernel
#' that is not positive semi-definite.
#'
#' @inheritParams quantisation_error
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param radius the radius of the neighbourhood (by default, the last
#'   radius of the training).
#' @returns The energy (a single number) of the map on the data used to fit
#'   it if `new_data` is `NULL`, on `new_data` otherwise. Those data must
#'   have been kept in the fitted map, with `keep_data = TRUE` in [fit()],
#'   except for a relational map.
#' @references Heskes, T. (1999) Energy functions for self-organizing maps,
#'   in: E. Oja and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#'
#'   Vesanto, J., Sulkava, M. and Hollmén, J. (2003) On the decomposition
#'   of the self-organizing map distortion measure, in: *Proceedings of the
#'   Workshop on Self-Organizing Maps (WSOM'03)*, Hibikino, Kitakyushu,
#'   Japan, pp. 11--16.
#' @family quality measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' model <- som_model(som_grid(8, 6, topology = "hexagonal"),
#'   neighbourhood = "linear", assignment = "heskes", min_radius = 1
#' )
#' map <- fit(model, X)
#' som_energy(map)
#'
#' # the energy decreases with the radius, down to the quantisation error
#' sapply(c(3, 2, 1, 0), function(radius) som_energy(map, radius = radius))
#' quantisation_error(map, X)
#' @export
som_energy <- function(object, new_data = NULL, weights = NULL,
                       radius = NULL, ...) {
  UseMethod("som_energy")
}

#' @export
som_energy.som_fit <- function(object, new_data = NULL, weights = NULL,
                               radius = NULL, ...) {
  call <- rlang::current_env()
  radius <- energy_radius(object, radius)
  if (is.null(new_data)) {
    weights <- measure_weights(object, weights, NULL)
  }
  distances <- observation_distances(object, new_data, ...,
    what = "The energy", call = call
  )
  if (!is.null(new_data)) {
    weights <- measure_weights(object, weights, new_data, nrow(distances))
  }
  weighted_average(local_energies(object$model, distances, radius), weights)
}

#' Contributions of the observations to the energy of a map
#'
#' @param model the specification of the map.
#' @param distances the squared distances between the observations and the
#'   prototypes (see `observation_distances()`).
#' @param radius the radius of the neighbourhood.
#' @returns The contribution of each observation to the energy (see
#'   `som_energy()`): its smallest sum of squared distances weighted by the
#'   influences of a unit.
#' @noRd
local_energies <- function(model, distances, radius) {
  sums <- energy_sums(distances, energy_influences(model, radius))
  sums[cbind(seq_len(nrow(sums)), max.col(-sums, ties.method = "first"))]
}

#' Radius of the energy of a map
#'
#' @param object a fitted map.
#' @param radius `NULL` or the radius given by the user.
#' @param call the environment of the call, for the error messages.
#' @returns The radius: by default, the last radius of the training.
#' @noRd
energy_radius <- function(object, radius, call = rlang::caller_env()) {
  if (is.null(radius)) {
    return(object$model$radii[length(object$model$radii)])
  }
  check_number(radius, call = call)
  radius
}

#' Influences between the units of the energy of a map
#'
#' @param model the specification of the map.
#' @param radius the radius of the neighbourhood.
#' @returns The square matrix of the influences, row `j` giving the
#'   influences of the units on unit `j`, normalised as in the map.
#' @noRd
energy_influences <- function(model, radius) {
  neighborhood(model$grid, radius, model_control(model)$kernel.fun,
    normalised = model$normalised
  )
}

#' Local energies of the observations at every unit
#'
#' @param distances the squared distances between the observations and the
#'   prototypes (see `observation_distances()`).
#' @param influences the influences between the units (see
#'   `energy_influences()`).
#' @returns A matrix with one row per observation and one column per unit:
#'   the sum of the squared distances of the observation to the prototypes
#'   weighted by the influences on the unit, the negative squared distances
#'   being replaced by zero (with a warning).
#' @noRd
energy_sums <- function(distances, influences) {
  relational_keep_positive(distances) %*% t(influences)
}
