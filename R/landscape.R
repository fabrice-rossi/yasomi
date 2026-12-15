## The landscape of the u-matrix, shared by the 3D displays of plotly
## (som_plotly(type = "surface"), R/plotly.R) and rgl (som_rgl(),
## R/rgl.R): the smooth u-matrix of distance_surface() on a regular grid,
## and the training observations spread around their units on it.

#' Data of the landscape of the u-matrix
#'
#' @param object a fitted map.
#' @param values `NULL` or the values of the training observations.
#' @param call the environment of the call, for the error messages.
#' @returns A list: `surface`, the smooth u-matrix (see
#'   `surface_matrix()`), ten points per unit along each side of the grid;
#'   `unit`, the unit of each training observation; `positions`, their
#'   positions around their units (see `spread_positions()`); `height`, the
#'   height of the surface at these positions; and `values`, checked (see
#'   `check_observation_colours()`).
#' @noRd
landscape_data <- function(object, values, call) {
  grid <- object$model$grid
  unit <- unname(object$unit)
  if (!is.null(values)) {
    values <- check_observation_colours(values, length(unit), call)
  }
  if (is_sphere(grid)) {
    cli::cli_abort(
      c("The landscape of the u-matrix is not drawn on a sphere yet.",
        "i" = "Draw the smooth u-matrix with {.code autoplot(object, type =
               \"u_matrix\", form = \"smooth\")}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  surface <- surface_matrix(distance_surface(object,
    nx = 10 * grid$xdim + 1, ny = 10 * grid$ydim + 1
  ))
  positions <- spread_positions(unit, grid$pts, radius = 0.35)
  list(
    surface = surface, unit = unit, positions = positions,
    height = surface_heights(surface, positions), values = values
  )
}

#' A surface as a matrix
#'
#' @param surface a data frame with columns `x`, `y` and `distance`, on a
#'   regular grid, `x` varying first (see [distance_surface()]).
#' @returns A list with `x` and `y`, the coordinates of the grid, and `z`,
#'   the matrix of the distances, one row per value of `y`.
#' @noRd
surface_matrix <- function(surface) {
  x <- unique(surface$x)
  y <- unique(surface$y)
  list(
    x = x, y = y,
    z = matrix(surface$distance, nrow = length(y), byrow = TRUE)
  )
}

#' Positions of the observations around their units
#'
#' The observations of a unit are spread on a sunflower spiral (Vogel 1979)
#' around its position, the first one at the centre, evenly within a disc.
#'
#' @param unit the unit of each observation.
#' @param centres the positions of the units, a two-column matrix.
#' @param radius the radius of the discs.
#' @returns A two-column matrix: the position of each observation.
#' @noRd
spread_positions <- function(unit, centres, radius) {
  rank <- stats::ave(seq_along(unit), unit, FUN = seq_along)
  count <- tabulate(unit, nrow(centres))[unit]
  distance <- radius * sqrt((rank - 1) / count)
  angle <- (rank - 1) * pi * (3 - sqrt(5))
  unname(cbind(
    centres[unit, 1] + distance * cos(angle),
    centres[unit, 2] + distance * sin(angle)
  ))
}

#' Heights of points on a surface
#'
#' @param surface a surface (see `surface_matrix()`).
#' @param positions a two-column matrix of positions, clamped to the grid
#'   of the surface.
#' @returns The height of the surface at each position, by bilinear
#'   interpolation.
#' @noRd
surface_heights <- function(surface, positions) {
  across <- grid_interval(surface$x, positions[, 1])
  along <- grid_interval(surface$y, positions[, 2])
  z <- surface$z
  (1 - across$w) * (1 - along$w) * z[cbind(along$i, across$i)] +
    across$w * (1 - along$w) * z[cbind(along$i, across$j)] +
    (1 - across$w) * along$w * z[cbind(along$j, across$i)] +
    across$w * along$w * z[cbind(along$j, across$j)]
}

#' Intervals of a regular grid containing points
#'
#' @param grid the increasing coordinates of the grid.
#' @param p the coordinates of the points.
#' @returns A list with `i` and `j`, the indices of the ends of the interval
#'   of each point (clamped to the grid), and `w`, the weight of `j`.
#' @noRd
grid_interval <- function(grid, p) {
  m <- length(grid)
  if (m < 2L) {
    ones <- rep(1L, length(p))
    return(list(i = ones, j = ones, w = numeric(length(p))))
  }
  p <- pmin(pmax(p, grid[1L]), grid[m])
  i <- findInterval(p, grid, all.inside = TRUE)
  list(i = i, j = i + 1L, w = (p - grid[i]) / (grid[i + 1L] - grid[i]))
}

#' Check the values that colour the observations
#'
#' @param values the values.
#' @param n the number of training observations.
#' @param call the environment of the call, for the error messages.
#' @returns `values`, a character or logical vector turned into a factor.
#' @noRd
check_observation_colours <- function(values, n, call) {
  if (!is.atomic(values) || is.matrix(values)) {
    cli::cli_abort(
      c("{.arg values} must be a vector with one value per training
         observation",
        "x" = "{.arg values} is {.obj_type_friendly {values}}."
      ),
      call = call
    )
  }
  if (length(values) != n) {
    cli::cli_abort(
      c("{.arg values} must have one value per training observation",
        "x" = "{.arg values} has length {.val {length(values)}}, expected
               {.val {n}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (is.character(values) || is.logical(values)) {
    values <- factor(values)
  }
  values
}
