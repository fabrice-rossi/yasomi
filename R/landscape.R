## The landscape of the u-matrix, shared by the 3D displays of plotly
## (som_plotly(type = "surface"), R/plotly.R) and rgl (som_rgl(),
## R/rgl.R): the smooth u-matrix of distance_surface() on a regular grid,
## and the training observations spread around their units on it. For a
## GTM, the landscape of its magnification factors, on a logarithmic scale,
## and the observations at their posterior means.

#' What the landscape of a map shows
#'
#' @param object a fitted map.
#' @param sigma the standard deviation of the kernel of the smooth
#'   u-matrix, in unit spacings (see [distance_surface()]).
#' @param call the environment of the call, for the error messages.
#' @returns A list: `at`, a function of points of the map (positions in the
#'   coordinates of the displays, a two-column matrix, or on a sphere unit
#'   vectors, a three-column matrix) giving the heights of the landscape
#'   there, the smooth u-matrix or, for a GTM, the decimal logarithm of the
#'   magnification factors; `positions`, the points of the training
#'   observations: around their units or, for a GTM, their posterior means;
#'   `levels`, a function of the heights giving the levels of the contour
#'   lines; `log`, whether the heights are logarithms; and `per_unit`, the
#'   number of nodes per unit spacing of the surfaces in space (a tube, a
#'   torus or a globe): the latent grid of a GTM is fine, and its factors
#'   are smooth.
#' @noRd
landscape_source <- function(object, sigma, call = rlang::caller_env()) {
  grid <- object$model$grid
  sphere <- is_sphere(grid)
  if (inherits(object, "gtm_fit")) {
    posterior <- gtm_responsibilities(object, NULL, call = call)$
      responsibilities
    ## a factor of zero has no logarithm
    lowest <- max(1e-6 * max(magnification(object)), .Machine$double.xmin)
    return(list(
      at = function(points) {
        points <- if (sphere) points else latent_at(grid, points)
        log10(pmax(magnification_at(object, points), lowest))
      },
      positions = if (sphere) {
        sphere_means(grid, posterior)
      } else {
        unname(as.matrix(latent_means(grid, posterior)))
      },
      levels = magnification_levels, log = TRUE, per_unit = 5L
    ))
  }
  unit <- unname(object$unit)
  list(
    at = edge_smoother(prototype_distances(object), sigma),
    positions = if (sphere) {
      spread_on_sphere(unit, grid$sphere, 0.35 / (grid$diam / pi))
    } else {
      spread_positions(unit, grid$pts, radius = 0.35)
    },
    levels = landscape_levels, log = FALSE, per_unit = 10L
  )
}

#' Levels of the contour lines of the magnification factors
#'
#' @param value the decimal logarithms of the factors.
#' @returns The logarithms of the breaks of the bands of the flat display
#'   (see `magnification_breaks()`) strictly inside the range of `value`.
#' @noRd
magnification_levels <- function(value) {
  limits <- range(value)
  if (limits[1] == limits[2]) {
    return(numeric())
  }
  breaks <- magnification_breaks(10^value)
  breaks <- log10(breaks[breaks > 0])
  breaks[breaks > limits[1] & breaks < limits[2]]
}

#' Data of the landscape of the u-matrix
#'
#' @param object a fitted map.
#' @param values `NULL` or the values of the training observations.
#' @param call the environment of the call, for the error messages.
#' @param sigma the standard deviation of the kernel of the smooth
#'   u-matrix, in unit spacings (see [distance_surface()]).
#' @returns A list: `surface`, the smooth u-matrix (see
#'   `surface_matrix()`), ten points per unit along each side of the grid,
#'   or the magnification factors of a GTM; `unit`, the unit of each
#'   training observation; `positions`, their positions (see
#'   `landscape_source()`); `height`, the height of the surface at these
#'   positions; `values`, checked (see `check_observation_colours()`);
#'   `levels`, the levels of the contour lines; and `log`, whether the
#'   heights are logarithms.
#' @noRd
landscape_data <- function(object, values, call, sigma = 0.3) {
  grid <- object$model$grid
  unit <- unname(object$unit)
  if (!is.null(values)) {
    values <- check_observation_colours(values, length(unit), call)
  }
  source <- landscape_source(object, sigma, call)
  surface <- if (inherits(object, "gtm_fit")) {
    nodes <- surface_grid(grid, magnification_nodes(grid))
    list(x = nodes$x, y = nodes$y, z = matrix(source$at(nodes$positions),
      nrow = length(nodes$y), byrow = TRUE
    ))
  } else {
    surface_matrix(distance_surface(object,
      nx = 10 * grid$xdim + 1, ny = 10 * grid$ydim + 1, sigma = sigma
    ))
  }
  list(
    surface = surface, unit = unit, positions = source$positions,
    height = surface_heights(surface, source$positions), values = values,
    levels = source$levels(surface$z), log = source$log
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

#' Levels of the contour lines of a landscape
#'
#' @param value the values of the surface.
#' @returns The breaks of [pretty()] strictly inside the range of `value`,
#'   about ten, as the bands of the smooth u-matrix: at least two, as
#'   [pretty()] makes three intervals at least, except on a flat surface,
#'   which has none.
#' @noRd
landscape_levels <- function(value) {
  breaks <- pretty(range(value), 10)
  breaks[breaks > min(value) & breaks < max(value)]
}

#' Colours of the vertices of a landscape
#'
#' @param value the values of the surface at its vertices.
#' @param grey whether the surface is grey, when the observations take the
#'   viridis scale.
#' @returns The colour of each vertex: the viridis scale, as the u-matrix
#'   of the flat displays, or from light grey in the valleys to dark grey
#'   on the ridges.
#' @noRd
vertex_colours <- function(value, grey) {
  if (grey) {
    span <- diff(range(value))
    level <- if (span > 0) (value - min(value)) / span else 0 * value
    grDevices::grey(0.95 - 0.65 * level)
  } else {
    scale_colours(value, scale_limits(value))
  }
}

#' Contour lines on a mesh of triangles
#'
#' Marching triangles: a triangle whose corners are not all on the same
#' side of a level holds one segment of its contour line, between the two
#' sides that cross it, at the points interpolated linearly. The segment
#' lies in the plane of the triangle.
#'
#' @param points the coordinates of the vertices, a three-column matrix.
#' @param triangles a three-column matrix of indices of vertices.
#' @param value the value of the surface at each vertex.
#' @param levels the levels of the lines.
#' @returns A list with `start` and `end`, three-column matrices of the
#'   ends of the segments, and `level`, the level of each segment.
#' @noRd
mesh_contours <- function(points, triangles, value, levels) {
  sides <- list(c(1L, 2L), c(2L, 3L), c(3L, 1L))
  pieces <- lapply(levels, function(level) {
    above <- matrix(value[triangles] >= level, ncol = 3)
    crossed <- rowSums(above) %in% 1:2
    corners <- triangles[crossed, , drop = FALSE]
    above <- above[crossed, , drop = FALSE]
    ends <- lapply(sides, function(side) {
      a <- corners[, side[1]]
      b <- corners[, side[2]]
      t <- (level - value[a]) / (value[b] - value[a])
      points[a, , drop = FALSE] +
        t * (points[b, , drop = FALSE] - points[a, , drop = FALSE])
    })
    cuts <- matrix(
      vapply(sides, function(side) {
        above[, side[1]] != above[, side[2]]
      }, logical(nrow(corners))),
      ncol = 3
    )
    ## each crossed triangle has two sides cut
    pick <- function(which) {
      result <- ends[[1]]
      for (k in 2:3) {
        result[which == k, ] <- ends[[k]][which == k, ]
      }
      result
    }
    list(
      start = pick(max.col(cuts, ties.method = "first")),
      end = pick(max.col(cuts, ties.method = "last")),
      level = rep(level, nrow(corners))
    )
  })
  part <- function(name) {
    do.call(rbind, c(
      list(matrix(numeric(), 0L, 3L)), lapply(pieces, `[[`, name)
    ))
  }
  list(
    start = part("start"), end = part("end"),
    level = as.numeric(unlist(lapply(pieces, `[[`, "level")))
  )
}

#' Triangles of the grid of a surface
#'
#' @param nx,ny the numbers of columns and rows of the grid.
#' @returns A three-column matrix: two triangles per cell, anticlockwise
#'   seen from above, the vertex of column `i` and row `j` being `(j - 1)
#'   * nx + i`, as in `landscape_mesh()`.
#' @noRd
grid_triangles <- function(nx, ny) {
  top <- function(i, j) (j - 1L) * nx + i
  i <- rep(seq_len(nx - 1L), times = ny - 1L)
  j <- rep(seq_len(ny - 1L), each = nx - 1L)
  rbind(
    cbind(top(i, j), top(i + 1L, j), top(i + 1L, j + 1L)),
    cbind(top(i, j), top(i + 1L, j + 1L), top(i, j + 1L))
  )
}
