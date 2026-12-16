## The landscape of the u-matrix of a map on a sphere (see som_sphere()), a
## globe, shared by the 3D displays of plotly
## (som_plotly(type = "surface"), R/plotly.R) and rgl (som_rgl(),
## R/rgl.R), as landscape_data() (R/landscape.R) for the flat grids.

#' Data of the globe of the u-matrix
#'
#' The globe is a geodesic sphere finer than the grid of the map, whose
#' vertices carry the u-matrix smoothed over the sphere (see
#' `globe_smoother()`); the training observations are spread around their
#' units. Everything is turned so that the centre of the map of the sphere
#' (see [with_projection()]) is on the first axis and its north on the
#' third one.
#'
#' @param object a fitted map on a sphere.
#' @param values `NULL` or the values of the training observations.
#' @param call the environment of the call, for the error messages.
#' @returns A list: `vertices`, the directions of the vertices of the
#'   globe (a three-column matrix of unit vectors); `triangles`, a
#'   three-column matrix of the indices of their triangles, turned
#'   outwards; `value`, the smoothed u-matrix at each vertex; `radius`, the
#'   radius of the sphere on which neighbouring units are at distance 1 on
#'   average; `unit`, the unit of each training observation; `positions`,
#'   their directions around their units; `height`, the smoothed u-matrix
#'   at these directions; and `values`, checked (see
#'   `check_observation_colours()`).
#' @noRd
globe_data <- function(object, values, call) {
  grid <- object$model$grid
  unit <- unname(object$unit)
  if (!is.null(values)) {
    values <- check_observation_colours(values, length(unit), call)
  }
  radius <- grid$diam / pi
  geodesic <- geodesic_points(min(6L * grid$subdivisions, 64L))
  smooth <- globe_smoother(object)
  positions <- spread_on_sphere(unit, grid$sphere, 0.35 / radius)
  turn <- t(grid$projection$rotation)
  list(
    vertices = geodesic$points %*% turn,
    triangles = outward_triangles(geodesic$points, geodesic$triangles),
    value = smooth(geodesic$points), radius = radius, unit = unit,
    positions = positions %*% turn, height = smooth(positions),
    values = values
  )
}

#' Smoother of the u-matrix of a map on a sphere
#'
#' The values of the u-matrix at the units (see [u_matrix()]), as for the
#' landscape of a flat grid, are smoothed by a Gaussian kernel on the
#' sphere (Nadaraya-Watson), whose standard deviation is `bandwidth` times
#' the mean distance between neighbouring units: close to an
#' interpolation at the units, smooth between them.
#'
#' @param object a fitted map on a sphere.
#' @param bandwidth the standard deviation of the kernel, as a fraction of
#'   the mean distance between neighbouring units.
#' @returns A function of a three-column matrix of points of the unit
#'   sphere, which gives the smoothed u-matrix at these points.
#' @noRd
globe_smoother <- function(object, bandwidth = 0.4) {
  grid <- object$model$grid
  points <- grid$sphere
  values <- u_matrix(object)$distance
  bandwidth <- bandwidth * pi / grid$diam
  function(targets) {
    n <- nrow(targets)
    result <- numeric(n)
    ## by blocks, to keep the matrices of weights small
    for (rows in split(seq_len(n), (seq_len(n) - 1L) %/% 2000L)) {
      ## squared chords, close to the squared angles at this scale
      cosines <- tcrossprod(targets[rows, , drop = FALSE], points)
      chords <- pmax(2 - 2 * cosines, 0)
      weights <- exp(-chords / (2 * bandwidth^2))
      result[rows] <- drop(weights %*% values) / rowSums(weights)
    }
    result
  }
}

#' Positions of the observations around their units on a sphere
#'
#' The observations of a unit are spread on a sunflower spiral around it
#' (see `spread_positions()`), in the plane tangent to the sphere, then
#' brought back onto the sphere.
#'
#' @param unit the unit of each observation.
#' @param centres the directions of the units, a three-column matrix of
#'   unit vectors.
#' @param angle the angular radius of the discs, in radians.
#' @returns A three-column matrix: the direction of each observation.
#' @noRd
spread_on_sphere <- function(unit, centres, angle) {
  flat <- spread_positions(unit, matrix(0, nrow(centres), 2), angle)
  basis <- tangent_basis(centres[unit, , drop = FALSE])
  distance <- sqrt(rowSums(flat^2))
  points <- centres[unit, , drop = FALSE] * cos(distance) +
    (basis$e1 * flat[, 1] + basis$e2 * flat[, 2]) *
      ifelse(distance > 0, sin(distance) / distance, 1)
  points / sqrt(rowSums(points^2))
}

#' Bases of the planes tangent to a sphere
#'
#' @param points a three-column matrix of points of the unit sphere.
#' @returns A list with `e1` and `e2`, three-column matrices: two
#'   orthonormal vectors tangent to the sphere at each point, `e1` along
#'   the parallel (eastwards), except near the poles, and `e2 = p x e1`.
#' @noRd
tangent_basis <- function(points) {
  polar <- abs(points[, 3]) >= 0.9
  reference <- matrix(c(0, 0, 1), nrow(points), 3, byrow = TRUE)
  reference[polar, ] <- matrix(c(1, 0, 0), sum(polar), 3, byrow = TRUE)
  e1 <- cross_products(reference, points)
  e1 <- e1 / sqrt(rowSums(e1^2))
  list(e1 = e1, e2 = cross_products(points, e1))
}

#' Triangles of a sphere turned outwards
#'
#' @param points a three-column matrix of points of the unit sphere.
#' @param triangles a three-column matrix of indices of points.
#' @returns `triangles`, with the last two corners swapped where needed so
#'   that each triangle is anticlockwise seen from outside the sphere.
#' @noRd
outward_triangles <- function(points, triangles) {
  a <- points[triangles[, 1], , drop = FALSE]
  b <- points[triangles[, 2], , drop = FALSE]
  c <- points[triangles[, 3], , drop = FALSE]
  inwards <- rowSums(cross_products(b - a, c - a) * (a + b + c)) < 0
  triangles[inwards, 2:3] <- triangles[inwards, 3:2]
  triangles
}

#' Mesh of a globe in relief
#'
#' @param globe the data of the globe (see `globe_data()`).
#' @param relief the height of the relief, as a fraction of the radius.
#' @returns A list: `points`, the coordinates of the vertices (a
#'   three-column matrix), on a sphere of radius `globe$radius` in the
#'   valleys, `relief` times higher on the highest ridge; and `elevation`,
#'   a function that turns values of the u-matrix and directions into
#'   coordinates on the globe.
#' @noRd
globe_mesh <- function(globe, relief) {
  scale <- landscape_scale(globe$value, relief)
  elevation <- function(values, directions) {
    globe$radius * (1 + scale(values)) * directions
  }
  list(
    points = elevation(globe$value, globe$vertices), elevation = elevation
  )
}
