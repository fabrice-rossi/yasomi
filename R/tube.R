## The landscape of the u-matrix of a map on a cylinder or a torus (see the
## argument `wrap` of som_grid()), drawn on a tube or a torus in space
## (#92), shared by the 3D displays of plotly (som_plotly(type =
## "surface"), R/plotly.R) and rgl (som_rgl(), R/rgl.R), as globe_data()
## (R/globe.R) for the spheres and landscape_data() (R/landscape.R) for the
## flat grids.

#' Whether the landscape of a map is a tube or a torus
#'
#' @param grid a prior structure.
#' @returns Whether its landscape is drawn on a tube or a torus in space:
#'   a cylinder or a torus of at least two rows and two columns (a ring,
#'   a single row, keeps the flat landscape).
#' @noRd
is_tube <- function(grid) {
  !is_sphere(grid) && is_wrapped(grid) && grid$xdim > 1L && grid$ydim > 1L
}

#' Shape of the tube or the torus of a map
#'
#' A cylinder is drawn on a tube whose circumference is the period of the
#' grid around it, without distortion: around a vertical axis when the
#' left and right edges are glued (the rows go up), a horizontal one when
#' the top and bottom edges are (the columns go to the right). A torus is
#' drawn on a ring torus: the longer period goes around its central circle,
#' the shorter one around the tube, whose radius is at most half the radius
#' of the circle, so that the torus keeps a hole. The centre of the layout
#' of the grid faces the viewer, on the side of the negative second axis;
#' the third axis goes up.
#'
#' @param grid a prior structure of a cylinder or a torus.
#' @returns A list: `place`, a function of a two-column matrix of positions
#'   in the coordinates of the grid, which gives their `points` in space and
#'   the unit `normals` of the surface there (three-column matrices); and
#'   `thickness`, the radius of the tube.
#' @noRd
tube_shape <- function(grid) {
  periods <- grid_periods(grid)
  centre <- c(mean(range(grid$pts[, 1])), mean(range(grid$pts[, 2])))
  angle <- function(positions, k) {
    2 * pi * (positions[, k] - centre[k]) / periods[k]
  }
  ## the direction from the axis, facing the viewer at angle 0
  around <- function(u) cbind(sin(u), -cos(u), 0)
  if (all(is.finite(periods))) {
    main <- if (periods[2] > periods[1]) 2L else 1L
    radius <- periods[main] / (2 * pi)
    thickness <- min(periods[3L - main] / (2 * pi), radius / 2)
    place <- function(positions) {
      outwards <- around(angle(positions, main))
      v <- angle(positions, 3L - main)
      normals <- cos(v) * outwards + cbind(0, 0, sin(v))
      list(
        points = radius * outwards + thickness * normals, normals = normals
      )
    }
  } else {
    circle <- which(is.finite(periods))
    thickness <- periods[circle] / (2 * pi)
    place <- function(positions) {
      u <- angle(positions, circle)
      along <- positions[, 3L - circle] - centre[3L - circle]
      if (circle == 1L) {
        normals <- around(u)
        axis <- cbind(0, 0, along)
      } else {
        normals <- cbind(0, -cos(u), sin(u))
        axis <- cbind(along, 0, 0)
      }
      list(points = thickness * normals + axis, normals = normals)
    }
  }
  list(place = place, thickness = thickness)
}

#' Data of the tube or the torus of the u-matrix
#'
#' The u-matrix of the units (see [u_matrix()]) is interpolated as the
#' smooth u-matrix of the flat displays (see [distance_surface()]), with
#' its values continued across the edges, at about ten nodes per unit
#' spacing over a whole period along each direction that wraps (and the
#' range of the units along the axis of a cylinder); the nodes are placed
#' on the tube or the torus of `tube_shape()`, the training observations
#' around their units.
#'
#' @param object a fitted map on a cylinder or a torus.
#' @param values `NULL` or the values of the training observations.
#' @param call the environment of the call, for the error messages.
#' @returns A list: `vertices` and `normals`, the points of the surface and
#'   its unit normals there (three-column matrices); `triangles`, a
#'   three-column matrix of the indices of their triangles, turned outwards,
#'   joined across the edges that wrap; `value`, the smooth u-matrix at
#'   each vertex; `thickness`, the radius of the tube; `unit`, the unit of
#'   each training observation; `positions` and `position_normals`, their
#'   points around their units (see `spread_positions()`) and the normals
#'   there; `height`, the smooth u-matrix at these points; `values`,
#'   checked (see `check_observation_colours()`); and `torus`, whether the
#'   map is a torus rather than a cylinder.
#' @noRd
tube_data <- function(object, values, call) {
  grid <- object$model$grid
  unit <- unname(object$unit)
  if (!is.null(values)) {
    values <- check_observation_colours(values, length(unit), call)
  }
  periods <- grid_periods(grid)
  nodes <- function(k) {
    limits <- range(grid$pts[, k])
    if (is.finite(periods[k])) {
      n <- ceiling(10 * periods[k])
      limits[1] + (seq_len(n) - 1) * periods[k] / n
    } else {
      seq(limits[1], limits[2], length.out = ceiling(10 * diff(limits)) + 1)
    }
  }
  xo <- nodes(1L)
  yo <- nodes(2L)
  um <- u_matrix(object)
  continued <- periodic_values(grid, cbind(um$x, um$y), um$distance)
  ## the interpolation of the smooth u-matrix of distance_surface()
  model <- terrain_interp(
    continued$points, continued$values,
    choose_depth(nrow(continued$points)), 1.1
  )
  positions <- as.matrix(expand.grid(xo, yo))
  shape <- tube_shape(grid)
  surface <- shape$place(positions)
  triangles <- tube_triangles(
    length(xo), length(yo), is.finite(periods)
  )
  spread <- spread_positions(unit, grid$pts, radius = 0.35)
  placed <- shape$place(spread)
  list(
    vertices = surface$points, normals = surface$normals,
    triangles = facing_triangles(surface$points, surface$normals, triangles),
    value = as.vector(stats::predict(model, positions)),
    thickness = shape$thickness, unit = unit, positions = placed$points,
    position_normals = placed$normals,
    height = as.vector(stats::predict(model, spread)), values = values,
    torus = all(is.finite(periods))
  )
}

#' Triangles of the grid of a surface that wraps
#'
#' @param nx,ny the numbers of columns and rows of the grid.
#' @param wrap whether the columns and the rows wrap: the last column (row)
#'   is then joined to the first one.
#' @returns A three-column matrix: two triangles per cell, the vertex of
#'   column `i` and row `j` being `(j - 1) * nx + i`, as `grid_triangles()`.
#' @noRd
tube_triangles <- function(nx, ny, wrap) {
  columns <- if (wrap[1]) nx else nx - 1L
  rows <- if (wrap[2]) ny else ny - 1L
  vertex <- function(i, j) {
    ((j - 1L) %% ny) * nx + (i - 1L) %% nx + 1L
  }
  i <- rep(seq_len(columns), times = rows)
  j <- rep(seq_len(rows), each = columns)
  rbind(
    cbind(vertex(i, j), vertex(i + 1L, j), vertex(i + 1L, j + 1L)),
    cbind(vertex(i, j), vertex(i + 1L, j + 1L), vertex(i, j + 1L))
  )
}

#' Triangles turned outwards
#'
#' @param points the coordinates of the vertices, a three-column matrix.
#' @param normals the outward normals of the surface at the vertices.
#' @param triangles a three-column matrix of indices of vertices.
#' @returns `triangles`, with the last two corners swapped where needed so
#'   that each triangle is anticlockwise seen from the side of the normals.
#' @noRd
facing_triangles <- function(points, normals, triangles) {
  a <- points[triangles[, 1], , drop = FALSE]
  b <- points[triangles[, 2], , drop = FALSE]
  c <- points[triangles[, 3], , drop = FALSE]
  outwards <- normals[triangles[, 1], , drop = FALSE] +
    normals[triangles[, 2], , drop = FALSE] +
    normals[triangles[, 3], , drop = FALSE]
  inwards <- rowSums(cross_products(b - a, c - a) * outwards) < 0
  triangles[inwards, 2:3] <- triangles[inwards, 3:2]
  triangles
}

#' Mesh of a tube or a torus in relief
#'
#' @param tube the data of the tube (see `tube_data()`).
#' @param relief the height of the relief, as a fraction of the radius of
#'   the tube.
#' @returns A list: `points`, the coordinates of the vertices (a
#'   three-column matrix), on the surface in the valleys, raised along the
#'   normals by `relief` times the radius of the tube on the highest
#'   ridge; and `elevation`, a function that turns values of the u-matrix,
#'   points and normals into coordinates on the relief.
#' @noRd
tube_mesh <- function(tube, relief) {
  scale <- landscape_scale(tube$value, relief * tube$thickness)
  elevation <- function(values, points, normals) {
    points + scale(values) * normals
  }
  list(
    points = elevation(tube$value, tube$vertices, tube$normals),
    elevation = elevation
  )
}
