#' Smoothed data histogram of a self-organising map
#'
#' `smoothed_hits()` computes the smoothed data histogram of a fitted
#' self-organising map (Pampalk, Rauber and Merkl, 2002): each observation
#' votes for its `smoothing` closest prototypes, the closest one getting
#' `smoothing` votes, the next one `smoothing - 1`, down to one vote, and
#' the votes of each observation are normalised to sum to its weight (one
#' without weights). The value of a unit is the sum of its votes. With
#' `smoothing = 1`, it is the (weighted) number of observations whose
#' closest prototype is that of the unit, the hit map of the standard
#' assignment rule; larger values spread each observation over several
#' units, which shows the clusters of the data as islands of high values,
#' less sensitive than the hit map to the exact positions of the
#' prototypes.
#'
#' The distances between the observations and the prototypes are those of
#' the training (see [predict.som_numeric()]): Euclidean distances for vector
#' data, the relational formula for dissimilarities, distances in the
#' feature space for kernels. Ties are broken in favour of the first unit.
#'
#' A GTM has no smoothed hits: it shares each observation among its
#' latent points by its responsibilities (see [responsibilities()] and the
#' `"mass"` display of [autoplot()][autoplot.gtm_fit()]), and
#' `smoothed_hits()` stops with an error of class
#' `"yasomi_error_unsupported"`.
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   whose training data were kept (`keep_data = TRUE` in [fit()], not
#'   needed for dissimilarities).
#' @param smoothing the number of units each observation votes for, between
#'   1 and the number of units (3 by default).
#' @returns A data frame with one row per unit and columns `unit`, `x` and
#'   `y` (the position of the unit in the coordinates of the prior
#'   structure) and `hits`, the sum of its votes.
#' @references Pampalk, E., Rauber, A. and Merkl, D. (2002) Using smoothed
#'   data histograms for cluster visualization in self-organizing maps, in:
#'   *Artificial Neural Networks --- ICANN 2002*, Lecture Notes in Computer
#'   Science 2415, Springer, pp. 871--876.
#' @seealso [autoplot.som_fit()] to display it (`type = "smoothed_hits"`).
#' @family plotting data
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' head(smoothed_hits(map))
#' # one vote: the numbers of observations of the units
#' all.equal(smoothed_hits(map, smoothing = 1)$hits, tabulate(map$unit, 30))
#' @export
smoothed_hits <- function(x, smoothing = 3) {
  check_som_fit(x)
  check_no_gtm(x, "smoothed hits", "mass")
  unit_values_frame(x$model$grid,
    hits = smoothed_hit_values(x, smoothing, "{.fn smoothed_hits}")
  )
}

#' Values of the smoothed data histogram
#'
#' @param object a fitted map.
#' @param smoothing the number of units each observation votes for.
#' @param what the function or display that needs them, for the error
#'   messages, a cli template.
#' @param call the environment of the call, for the error messages.
#' @returns The sum of the votes of each unit (see `smoothed_hits()`).
#' @noRd
smoothed_hit_values <- function(object, smoothing, what,
                                call = rlang::caller_env()) {
  size <- object$model$grid$size
  check_count(smoothing, call = call)
  if (smoothing > size) {
    cli::cli_abort(
      c("{.arg smoothing} must be at most the number of units",
        "x" = "{.arg smoothing} is {smoothing}, the map has {size}
               unit{?s}."
      ),
      call = call
    )
  }
  distances <- density_distances(object, what, call)
  weights <- object$weights %||% rep(1, nrow(distances))
  total <- smoothing * (smoothing + 1) / 2
  rows <- seq_len(nrow(distances))
  hits <- double(size)
  for (k in seq_len(smoothing)) {
    best <- max.col(-distances, ties.method = "first")
    hits <- hits +
      weighted_counts(best, weights * (smoothing + 1 - k) / total, size)
    distances[cbind(rows, best)] <- Inf
  }
  hits
}

#' P-matrix and U*-matrix of a self-organising map
#'
#' `p_matrix()` computes the P-matrix of a fitted self-organising map
#' (Ultsch, 2003a): the density of the data at each prototype, the
#' (weighted) number of observations whose distance to the prototype is at
#' most `radius`. `u_star_matrix()` computes the U*-matrix (Ultsch, 2003b),
#' the u-matrix (see [u_matrix()]) corrected by the density: inside a
#' cluster, where the density is high, the distances between neighbouring
#' prototypes are reduced, so that the borders between clusters stand out.
#' With \eqn{U} the u-matrix and \eqn{P} the P-matrix of the units, the
#' U*-matrix is
#' \deqn{U^* = U \left(\frac{P - \bar{P}}{\bar{P} - \max P} + 1\right),}{
#' U* = U ((P - mean(P)) / (mean(P) - max(P)) + 1),}
#' equal to \eqn{U} at the mean density, to 0 at the largest one and larger
#' than \eqn{U} in the sparse regions (the u-matrix itself when the density
#' is constant).
#'
#' The distances between the observations and the prototypes are those of
#' the training (see [predict.som_numeric()]): Euclidean distances for vector
#' data, the relational formula for dissimilarities, distances in the
#' feature space for kernels. Maps fitted to contingency tables are not
#' supported: their rows and columns are in two different spaces. Nor is
#' a GTM, whose model is a density: its magnification factors (see
#' [magnification()]) and its posterior mass (the `"mass"` display of
#' [autoplot()][autoplot.gtm_fit()]) tell where the data are. Both
#' functions stop with an error of class `"yasomi_error_unsupported"` for
#' these maps.
#'
#' The default radius is the Pareto radius of Ultsch (2005): the 18th
#' percentile of the distances between pairs of distinct observations
#' (each pair weighted by the product of the weights of its observations),
#' or the smallest positive distance when this percentile is 0. It is
#' computed on the training data, which must have been kept in the map
#' (`keep_data = TRUE` in [fit()]), on 2000 observations evenly spaced in
#' the data when there are more.
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   whose training data were kept (`keep_data = TRUE` in [fit()], not
#'   needed for dissimilarities when `radius` is given).
#' @param radius `NULL` (default, the Pareto radius, see Details) or the
#'   radius of the spheres around the prototypes, in the space of the data
#'   (the scaled data for maps fitted with `scaling`, see [som_model()]).
#' @returns A data frame with one row per unit and columns `unit`, `x` and
#'   `y` (the position of the unit in the coordinates of the prior
#'   structure) and `density` (`p_matrix()`) or `distance`
#'   (`u_star_matrix()`), with the radius as attribute `"radius"`.
#' @references Ultsch, A. (2003a) Maps for the visualization of
#'   high-dimensional data spaces, in: *Proceedings of the Workshop on
#'   Self-Organizing Maps (WSOM 2003)*, Kitakyushu, Japan, pp. 225--230.
#'
#'   Ultsch, A. (2003b) U*-matrix: a tool to visualize clusters in high
#'   dimensional data, Technical Report 36, Department of Mathematics and
#'   Computer Science, University of Marburg, Germany.
#'
#'   Ultsch, A. (2005) Pareto density estimation: a density estimation for
#'   knowledge discovery, in: *Innovations in Classification, Data Science,
#'   and Information Systems*, Springer, pp. 91--100.
#' @seealso [autoplot.som_fit()] to display them (`type = "p_matrix"` and
#'   `type = "u_star_matrix"`).
#' @family plotting data
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' density <- p_matrix(map)
#' attr(density, "radius")
#' head(density)
#' head(u_star_matrix(map))
#' @export
p_matrix <- function(x, radius = NULL) {
  check_som_fit(x)
  check_no_gtm(x, "P-matrix", "density")
  density <- data_density(x, radius, "{.fn p_matrix}")
  frame <- unit_values_frame(x$model$grid, density = density$values)
  attr(frame, "radius") <- density$radius
  frame
}

#' @rdname p_matrix
#' @export
u_star_matrix <- function(x, radius = NULL) {
  check_som_fit(x)
  check_no_gtm(x, "U*-matrix", "density")
  density <- data_density(x, radius, "{.fn u_star_matrix}")
  frame <- unit_values_frame(x$model$grid,
    distance = u_star_values(x, density$values)
  )
  attr(frame, "radius") <- density$radius
  frame
}

#' Values of the U*-matrix
#'
#' @param object a fitted map.
#' @param density the density of the data at each prototype (see
#'   `data_density()`).
#' @returns The u-matrix of the units scaled by the density (see
#'   `u_star_matrix()`).
#' @noRd
u_star_values <- function(object, density) {
  mean_density <- mean(density)
  max_density <- max(density)
  ## the u-matrix where the density is constant
  scale <- if (max_density > mean_density) {
    (density - mean_density) / (mean_density - max_density) + 1
  } else {
    rep(1, length(density))
  }
  u_matrix(object)$distance * scale
}

#' Values of the units in a data frame
#'
#' @param grid a prior structure.
#' @param ... one named vector of values, one per unit.
#' @returns A data frame with one row per unit and columns `unit`, `x`, `y`
#'   and the values.
#' @noRd
unit_values_frame <- function(grid, ...) {
  data.frame(
    unit = seq_len(grid$size),
    x = unname(grid$pts[, 1]),
    y = unname(grid$pts[, 2]),
    ...
  )
}

#' Squared distances between the training observations and the prototypes
#'
#' @param object a fitted map.
#' @param what the function that needs them, for the error messages, a cli
#'   template.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of `observation_distances()`, one row per training
#'   observation and one column per unit; an error when the training data
#'   are needed but were not kept.
#' @noRd
density_distances <- function(object, what, call) {
  kept <- inherits(object, c("som_relational", "som_korresp")) ||
    !is.null(object$data)
  if (!kept) {
    abort_missing_data(what,
      hint = "Fit the map with {.code keep_data = TRUE}.", call = call
    )
  }
  observation_distances(object, what = what, call = call)
}

#' Density of the data at the prototypes
#'
#' @param object a fitted map.
#' @param radius `NULL` (the Pareto radius) or the radius of the spheres.
#' @param what the function or display that needs it, for the error
#'   messages, a cli template.
#' @param arg the name of the argument of the map, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `values`, the weighted number of observations at
#'   distance at most `radius` from each prototype, and `radius`.
#' @noRd
data_density <- function(object, radius, what, arg = "x",
                         call = rlang::caller_env()) {
  if (inherits(object, "som_korresp")) {
    cli::cli_abort(
      c("{.arg {arg}} must not be a map of a contingency table",
        "x" = "The rows and the columns of a contingency table are in two
               different spaces, where the density of the data is not
               defined."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (!is.null(radius)) {
    check_number(radius, call = call)
  }
  distances <- sqrt(pmax(density_distances(object, what, call), 0))
  if (is.null(radius)) {
    radius <- default_radius(object, call)
  }
  weights <- object$weights %||% rep(1, nrow(distances))
  list(values = colSums(weights * (distances <= radius)), radius = radius)
}

#' Pareto radius of the training data of a map
#'
#' @param object a fitted map, not of a contingency table.
#' @param call the environment of the call, for the error messages.
#' @param max_observations the largest number of observations whose
#'   distances are computed: evenly spaced observations are taken from
#'   larger data.
#' @returns The 18th weighted percentile of the distances between the pairs
#'   of distinct observations of positive weights (see `pareto_radius()`).
#' @noRd
default_radius <- function(object, call, max_observations = 2000L) {
  data <- object$data
  if (is.null(data)) {
    abort_missing_data("The default radius",
      hint = "Give {.arg radius}, or fit the map with
              {.code keep_data = TRUE}.",
      call = call
    )
  }
  weights <- object$weights %||% rep(1, length(object$unit))
  kept <- which(weights > 0)
  if (length(kept) > max_observations) {
    kept <- kept[round(seq(1, length(kept), length.out = max_observations))]
  }
  pairs <- which(upper.tri(diag(length(kept))), arr.ind = TRUE)
  first <- kept[pairs[, 1]]
  second <- kept[pairs[, 2]]
  distances <- if (inherits(data, "dist")) {
    ## the position of the pair (first < second) in the dist object
    n <- attr(data, "Size")
    unclass(data)[n * (first - 1) - first * (first - 1) / 2 + second - first]
  } else if (inherits(object, "som_kernel")) {
    gram <- unclass(data)
    norms <- diag(gram)
    sqrt(pmax(norms[first] + norms[second] - 2 * gram[cbind(first, second)], 0))
  } else {
    points <- data[kept, , drop = FALSE]
    ## the missing values are skipped, as in the training
    between <- if (anyNA(points)) {
      cross_distances(points, points)
    } else {
      as.matrix(stats::dist(points))
    }
    between[pairs]
  }
  pareto_radius(distances, weights[first] * weights[second])
}

#' Pareto radius of distances
#'
#' @param distances the distances between pairs of observations.
#' @param weights the weights of the pairs.
#' @returns The 18th weighted percentile of `distances` (the smallest
#'   distance whose cumulated weight reaches 18% of the total weight), or
#'   the smallest positive distance when this percentile is 0 (0 without
#'   positive distance).
#' @noRd
pareto_radius <- function(distances, weights) {
  if (length(distances) == 0L) {
    return(0)
  }
  sorted <- order(distances)
  cumulated <- cumsum(weights[sorted]) / sum(weights)
  ## tolerance for the rounding errors of the cumulated weights
  radius <- distances[sorted][which(cumulated >= 0.18 - 1e-10)[1L]]
  if (radius == 0) {
    positive <- distances[distances > 0]
    radius <- if (length(positive) > 0L) min(positive) else 0
  }
  radius
}
