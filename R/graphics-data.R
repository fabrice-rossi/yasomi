## Data layer of the graphics: plain data frames describing the cells of the
## prior structure, the edges between neighbouring units, the u-matrix and
## the smoothed surface of the distances between prototypes. The autoplot()
## methods draw them; they need no ggplot2.

#' Cells of the prior structure of a self-organising map
#'
#' `grid_cells()` gives the polygons of the cells of a prior structure:
#' squares for rectangular grids and regular hexagons for hexagonal grids,
#' centred on the positions of the units (see [som_grid()]). Neighbouring
#' cells share an edge. Joined with the description of the units given by
#' [tidy()][tidy.som_fit()] (by `unit`), they display any quantity attached to
#' the units, e.g. with [ggplot2::geom_polygon()].
#'
#' `scale` shrinks the cells around their centres: a cell of scale `s` has
#' sides `s` times as long as a full cell, hence an area `s^2` times as large.
#' A scale of `NA` omits the cell.
#'
#' @param x a prior structure, an object of class `"som_grid"` (see
#'   [som_grid()]), or a fitted map, an object of class `"som_fit"` (see
#'   [fit()]).
#' @param scale the scale of the cells (see Details), one value or one per
#'   unit, non-negative.
#' @returns A data frame with one row per vertex of each cell (four for a
#'   square, six for a hexagon, in anticlockwise order) and columns `unit`
#'   (the index of the unit), `x` and `y` (the coordinates of the vertex).
#' @family plotting data
#' @examples
#' grid <- som_grid(3, 2, topology = "hexagonal")
#' head(grid_cells(grid))
#'
#' # cells whose areas are proportional to the numbers of observations
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), iris[1:4])
#' sizes <- tidy(map)$size
#' cells <- grid_cells(map, scale = sqrt(sizes / max(sizes)))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' ggplot(cells, aes(x, y, group = unit)) +
#'   geom_polygon() +
#'   coord_equal()
#' @export
grid_cells <- function(x, scale = 1) {
  grid <- data_layer_grid(x)
  scale <- check_cell_scale(scale, grid$size)
  cells <- cell_polygons(grid$pts, grid$topology, scale)
  names(cells)[1] <- "unit"
  cells
}

#' Polygons of cells around given centres
#'
#' @param centres a two-column matrix of the centres of the cells.
#' @param topology `"rectangular"` (squares) or `"hexagonal"` (hexagons).
#' @param scale the scales of the cells, one value or one per centre; `NA`
#'   omits the cell.
#' @returns A data frame with one row per vertex and columns `cell` (the
#'   index of the centre), `x` and `y`.
#' @noRd
cell_polygons <- function(centres, topology, scale = 1) {
  scale <- rep_len(scale, nrow(centres))
  if (topology == "rectangular") {
    dx <- c(-0.5, 0.5, 0.5, -0.5)
    dy <- c(-0.5, -0.5, 0.5, 0.5)
  } else {
    dx <- c(0.5, 0, -0.5, -0.5, 0, 0.5)
    dy <- c(1, 2, 1, -1, -2, -1) / (2 * sqrt(3))
  }
  kept <- which(!is.na(scale))
  n_vertices <- length(dx)
  cell_scale <- rep(scale[kept], each = n_vertices)
  data.frame(
    cell = rep(kept, each = n_vertices),
    x = rep(centres[kept, 1], each = n_vertices) + cell_scale * dx,
    y = rep(centres[kept, 2], each = n_vertices) + cell_scale * dy
  )
}

#' Edges between neighbouring units of a self-organising map
#'
#' `grid_edges()` gives the segments joining the direct neighbours of a
#' prior structure: horizontal and vertical neighbours in a rectangular grid,
#' the six neighbours of each unit in a hexagonal grid, i.e. the units at
#' distance 1 (see [som_grid()]).
#'
#' By default, the segments join the positions of the units in the grid.
#' `positions` gives other coordinates of the units, e.g. their prototypes
#' for a map fitted to two-dimensional data, or a projection of the
#' prototypes (see the examples): the segments then show how the grid folds
#' in that space.
#'
#' @inheritParams grid_cells
#' @param positions `NULL` (default) or the coordinates of the units, a
#'   matrix or a data frame with one row per unit and two numerical columns.
#' @returns A data frame with one row per pair of neighbouring units and
#'   columns `from` and `to` (the indices of the two units, `from < to`), `x`
#'   and `y` (the coordinates of `from`) and `xend` and `yend` (those of
#'   `to`), as expected by [ggplot2::geom_segment()].
#' @family plotting data
#' @examples
#' grid_edges(som_grid(3, 2))
#'
#' # a map fitted to two-dimensional data, in the data space
#' X <- cbind(rnorm(500), rnorm(500))
#' map <- fit(som_model(som_grid(7, 7)), X)
#' edges <- grid_edges(map, positions = map$prototypes)
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' ggplot(edges, aes(x, y, xend = xend, yend = yend)) +
#'   geom_point(
#'     data = as.data.frame(X), aes(V1, V2), inherit.aes = FALSE,
#'     colour = "grey70"
#'   ) +
#'   geom_segment() +
#'   coord_equal()
#' @export
grid_edges <- function(x, positions = NULL) {
  grid <- data_layer_grid(x)
  if (is.null(positions)) {
    positions <- grid$pts
  } else {
    positions <- check_positions(positions, grid$size)
  }
  pairs <- neighbour_pairs(grid)
  data.frame(
    from = pairs[, 1],
    to = pairs[, 2],
    x = unname(positions[pairs[, 1], 1]),
    y = unname(positions[pairs[, 1], 2]),
    xend = unname(positions[pairs[, 2], 1]),
    yend = unname(positions[pairs[, 2], 2])
  )
}

#' Borders between groups of units of a self-organising map
#'
#' `grid_borders()` gives the sides shared by the cells of neighbouring units
#' that belong to different groups, e.g. different super-clusters (see
#' [super_cluster()]): drawn over a display of the map, they delimit the
#' regions of the groups.
#'
#' @inheritParams grid_cells
#' @param groups the group of each unit, a vector with one value per unit.
#' @returns A data frame with one row per side between cells of different
#'   groups and columns `from` and `to` (the indices of the two units, `from
#'   < to`), `x`, `y`, `xend` and `yend` (the ends of the side), as expected
#'   by [ggplot2::geom_segment()].
#' @family plotting data
#' @examples
#' grid <- som_grid(4, 3)
#' grid_borders(grid, groups = rep(1:2, each = 6))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' groups <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3, 3, 2)
#' ggplot(grid_cells(grid), aes(x, y)) +
#'   geom_polygon(aes(group = unit, fill = factor(groups[unit]))) +
#'   geom_segment(aes(xend = xend, yend = yend),
#'     data = grid_borders(grid, groups), linewidth = 1
#'   ) +
#'   coord_equal()
#' @export
grid_borders <- function(x, groups) {
  grid <- data_layer_grid(x)
  groups <- check_unit_values(groups, grid$size)
  pairs <- neighbour_pairs(grid)
  pairs <- pairs[groups[pairs[, 1]] != groups[pairs[, 2]], , drop = FALSE]
  from <- grid$pts[pairs[, 1], , drop = FALSE]
  to <- grid$pts[pairs[, 2], , drop = FALSE]
  middle <- (from + to) / 2
  ## the shared side is perpendicular to the segment between the centres,
  ## of length 1 (squares) or 1 / sqrt(3) (hexagons)
  half <- if (grid$topology == "rectangular") 0.5 else 1 / (2 * sqrt(3))
  normal <- cbind(-(to[, 2] - from[, 2]), to[, 1] - from[, 1]) * half
  data.frame(
    from = pairs[, 1],
    to = pairs[, 2],
    x = unname(middle[, 1] - normal[, 1]),
    y = unname(middle[, 2] - normal[, 2]),
    xend = unname(middle[, 1] + normal[, 1]),
    yend = unname(middle[, 2] + normal[, 2])
  )
}

#' Pairs of neighbouring units
#'
#' @param grid a prior structure.
#' @param diagonals whether the diagonal neighbours of a rectangular grid (at
#'   distance \eqn{\sqrt{2}}{sqrt(2)}) are included, as in the u-matrix.
#' @returns A two-column integer matrix with one row per pair of
#'   neighbouring units `i < j`, sorted by `i` then `j`.
#' @noRd
neighbour_pairs <- function(grid, diagonals = FALSE) {
  distances <- as.matrix(stats::dist(grid$pts))
  near <- abs(distances - 1) < 1e-8
  if (diagonals && grid$topology == "rectangular") {
    near <- near | abs(distances - sqrt(2)) < 1e-8
  }
  pairs <- which(near & upper.tri(distances), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  matrix(as.integer(pairs), ncol = 2)
}

#' U-matrix of a self-organising map
#'
#' `u_matrix()` computes the u-matrix of a fitted self-organising map (Ultsch
#' and Siemon, 1990), in one of its simplest forms: the mean distance between
#' the prototype of each unit and the prototypes of its neighbours. Low
#' values are found inside groups of similar units, high values on the
#' borders between groups.
#'
#' The neighbours are the direct neighbours of the prior structure: the six
#' neighbours of a unit in a hexagonal grid, the eight neighbours (diagonals
#' included) in a rectangular grid. The distances between the prototypes are
#' those of [prototype_distances()], in the space of the prototypes: the
#' scaled (and weighted, for adaptive weights) data, the dissimilarity (the
#' weighted combination of several dissimilarities), the feature space of a
#' kernel, or the space of the row and column profiles of a contingency
#' table (see [prototype_distances()]).
#'
#' There are two forms:
#'
#' - `"mean"` (default): one value per unit, the mean distance at the
#'   position of the unit.
#' - `"full"`: the values of `"mean"`, plus the distance between the
#'   prototypes of each pair of neighbouring units, at the middle of the
#'   segment joining them. In a rectangular grid, the two diagonals of a
#'   square cross at the same point, which gets the mean of their two
#'   distances. The values lie on a grid twice as fine as the prior
#'   structure: they are displayed by cells of half size (see
#'   [autoplot.som_prototype_dist()]).
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]), or the
#'   distances between its prototypes, an object of class
#'   `"som_prototype_dist"` returned by [prototype_distances()].
#' @param form `"mean"` or `"full"` (see Details).
#' @returns A data frame with one row per value and columns `unit` (the index
#'   of the unit, `NA` for the values between units), `x` and `y` (the
#'   position of the value in the coordinates of the prior structure) and
#'   `distance`.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#' @seealso [distance_surface()] for a smooth version, and
#'   [autoplot.som_prototype_dist()] to display them.
#' @family plotting data
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' head(u_matrix(map))
#' um <- u_matrix(map, form = "full")
#' table(is.na(um$unit))
#' @export
u_matrix <- function(x, form = c("mean", "full")) {
  pd <- data_layer_distances(x)
  form <- match.arg(form)
  grid <- attr(pd, "grid")
  pairs <- neighbour_pairs(grid, diagonals = TRUE)
  pair_distances <- as.matrix(pd)[pairs]
  ends <- c(pairs[, 1], pairs[, 2])
  both_ends <- c(pair_distances, pair_distances)
  means <- vapply(seq_len(grid$size), function(unit) {
    mean(both_ends[ends == unit])
  }, numeric(1))
  units <- data.frame(
    unit = seq_len(grid$size),
    x = unname(grid$pts[, 1]),
    y = unname(grid$pts[, 2]),
    distance = means
  )
  if (form == "mean" || nrow(pairs) == 0L) {
    return(units)
  }
  middle_x <- (grid$pts[pairs[, 1], 1] + grid$pts[pairs[, 2], 1]) / 2
  middle_y <- (grid$pts[pairs[, 1], 2] + grid$pts[pairs[, 2], 2]) / 2
  ## the diagonals of a square of a rectangular grid share their middle
  key <- paste(round(middle_x, 6), round(middle_y, 6))
  key <- factor(key, levels = unique(key))
  first <- !duplicated(key)
  between <- data.frame(
    unit = NA_integer_,
    x = unname(middle_x[first]),
    y = unname(middle_y[first]),
    distance = as.vector(tapply(pair_distances, key, mean))
  )
  rbind(units, between)
}

#' Smooth surface of the distances between the prototypes of a map
#'
#' `distance_surface()` turns the u-matrix of a fitted self-organising map
#' (see [u_matrix()]) into a surface sampled on a regular grid, for displays
#' such as [ggplot2::geom_raster()] or [ggplot2::geom_contour_filled()].
#'
#' The values of the u-matrix are given at the positions of the units and, in
#' the `"full"` form, between neighbouring units. In a rectangular grid, they
#' lie on a regular grid, which is returned as is unless `nx`, `ny` or
#' `outer` asks for another one. Hexagonal grids are not regular grids: their
#' surface is always interpolated, by default on a grid with about twice
#' (`"mean"`) or four times (`"full"`) as many lines as the prior structure.
#'
#' The interpolation uses radial basis functions on a decomposition of the
#' set of points into overlapping boxes, which avoids solving large linear
#' systems: this is a simplified version of the algorithm of Pouderoux et al.
#' (2004).
#'
#' @inheritParams u_matrix
#' @param nx,ny `NULL` (default) or the number of vertical and horizontal
#'   lines of the regular grid of the interpolated surface (see Details).
#' @param outer whether the surface extends half a unit beyond the positions
#'   of the units on every side, by extrapolation (default `FALSE`).
#' @returns A data frame with one row per node of the regular grid, ordered
#'   by `y` then `x`, and columns `x`, `y` (in the coordinates of the prior
#'   structure) and `distance`.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#'
#'   Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
#'   hierarchical RBF interpolation for creating smooth digital elevation
#'   models, in: *Proceedings of the Twelfth ACM International Symposium on
#'   Advances in Geographical Information Systems 2004*, pp. 232--240.
#' @seealso [autoplot.som_prototype_dist()] to display it.
#' @family plotting data
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' surface <- distance_surface(map, nx = 30, ny = 30)
#' head(surface)
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' ggplot(surface, aes(x, y, z = distance)) +
#'   geom_contour_filled() +
#'   coord_equal()
#' @export
distance_surface <- function(x, form = c("mean", "full"), nx = NULL,
                             ny = NULL, outer = FALSE) {
  pd <- data_layer_distances(x)
  form <- match.arg(form)
  if (!is.null(nx)) {
    check_count(nx)
  }
  if (!is.null(ny)) {
    check_count(ny)
  }
  check_flag(outer)
  grid <- attr(pd, "grid")
  values <- u_matrix(pd, form = form)
  if (grid$topology == "rectangular") {
    lattice_x <- sort(unique(values$x))
    lattice_y <- sort(unique(values$y))
    if (is.null(nx) && is.null(ny) && !outer) {
      values <- values[order(values$y, values$x), ]
      return(data.frame(
        x = values$x, y = values$y, distance = values$distance,
        row.names = NULL
      ))
    }
    xo <- if (is.null(nx)) {
      lattice_x
    } else {
      seq(min(lattice_x), max(lattice_x), length.out = nx)
    }
    yo <- if (is.null(ny)) {
      lattice_y
    } else {
      seq(min(lattice_y), max(lattice_y), length.out = ny)
    }
  } else {
    refinement <- if (form == "mean") 2 else 4
    if (is.null(nx)) {
      nx <- refinement * grid$xdim + 1
    }
    if (is.null(ny)) {
      ny <- refinement * grid$ydim + 1
    }
    xlim <- range(grid$pts[, 1])
    ylim <- range(grid$pts[, 2])
    xo <- seq(xlim[1], xlim[2], length.out = nx)
    yo <- seq(ylim[1], ylim[2], length.out = ny)
  }
  if (outer) {
    xo <- c(min(xo) - 0.5, xo, max(xo) + 0.5)
    yo <- c(min(yo) - 0.5, yo, max(yo) + 0.5)
  }
  points <- cbind(values$x, values$y)
  surface <- interpolate_surface(points, values$distance, xo, yo,
    delta = if (form == "mean") 1.1 else 0.6,
    depth = choose_depth(nrow(points))
  )
  data.frame(
    x = rep(xo, times = length(yo)),
    y = rep(yo, each = length(xo)),
    distance = surface
  )
}

#' Interpolate a surface on a regular grid
#'
#' @param points a two-column matrix of the points where the surface is
#'   known.
#' @param values the values of the surface at `points`.
#' @param xo,yo the positions of the vertical and horizontal lines of the
#'   regular grid.
#' @param delta the overlap of the boxes of `terrain_interp()`.
#' @param depth the subdivision depth of `terrain_interp()`.
#' @returns The interpolated values at the nodes of the regular grid, `x`
#'   varying fastest.
#' @noRd
interpolate_surface <- function(points, values, xo, yo, delta, depth) {
  model <- terrain_interp(points, values, depth, delta)
  nodes <- as.matrix(expand.grid(xo, yo))
  as.vector(stats::predict(model, nodes))
}

#' Subdivision depth of the interpolation of a surface
#'
#' @param size the number of points to interpolate.
#' @returns The depth used by `terrain_interp()`, 1 up to 40 points, then
#'   about \eqn{\log_4(size / 10)}{log4(size / 10)}, so that the boxes hold
#'   about ten points each.
#' @noRd
choose_depth <- function(size) {
  if (size > 40) {
    ceiling(log(size / 10, base = 4))
  } else {
    1
  }
}

#' Prior structure of a grid or a fitted map
#'
#' @param x a prior structure or a fitted map.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns The prior structure, an object of class `"som_grid"`.
#' @noRd
data_layer_grid <- function(x, arg = rlang::caller_arg(x),
                            call = rlang::caller_env()) {
  if (inherits(x, "som_grid")) {
    return(x)
  }
  if (inherits(x, "som_fit")) {
    return(x$model$grid)
  }
  cli::cli_abort(
    c("{.arg {arg}} must be a prior structure or a fitted map",
      "x" = "{.arg {arg}} is {.obj_type_friendly {x}}.",
      "i" = "Create a prior structure with {.fn som_grid} or fit a map with
             {.fn fit}."
    ),
    call = call
  )
}

#' Prototype distances of a fitted map
#'
#' @param x a fitted map or the distances between its prototypes.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns An object of class `"som_prototype_dist"`.
#' @noRd
data_layer_distances <- function(x, arg = rlang::caller_arg(x),
                                 call = rlang::caller_env()) {
  if (inherits(x, "som_prototype_dist")) {
    return(x)
  }
  if (inherits(x, "som_fit")) {
    return(prototype_distances(x))
  }
  cli::cli_abort(
    c("{.arg {arg}} must be a fitted map or the distances between its
       prototypes",
      "x" = "{.arg {arg}} is {.obj_type_friendly {x}}.",
      "i" = "Fit a map with {.fn fit}, or compute the distances with
             {.fn prototype_distances}."
    ),
    call = call
  )
}

#' Check the scales of the cells
#'
#' @param value the value to check.
#' @param size the number of units.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `value`, as a double vector.
#' @noRd
check_cell_scale <- function(value, size, arg = rlang::caller_arg(value),
                             call = rlang::caller_env()) {
  invalid <- !is.numeric(value) || any(value < 0, na.rm = TRUE) ||
    any(is.infinite(value))
  if (invalid) {
    cli::cli_abort(
      c("{.arg {arg}} must contain non-negative numbers",
        "x" = wrong_value_bullet(value)
      ),
      call = call
    )
  }
  if (length(value) != 1L && length(value) != size) {
    cli::cli_abort(
      c("{.arg {arg}} must have one value or one value per unit",
        "x" = "{.arg {arg}} has length {.val {length(value)}}, expected
               {.val {1L}} or {.val {size}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  as.double(value)
}

#' Check the coordinates of the units
#'
#' @param positions the value to check.
#' @param size the number of units.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `positions`, as a numerical matrix.
#' @noRd
check_positions <- function(positions, size,
                            arg = rlang::caller_arg(positions),
                            call = rlang::caller_env()) {
  if (is.data.frame(positions)) {
    positions <- as.matrix(positions)
  }
  if (!is.matrix(positions) || !is.numeric(positions)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numerical matrix or data frame",
        "x" = "{.arg {arg}} is {.obj_type_friendly {positions}}."
      ),
      call = call
    )
  }
  check_dimension(positions, size, "one row per unit", arg = arg, call = call)
  check_dimension(positions, 2, "two columns",
    rows = FALSE, arg = arg,
    call = call
  )
  positions
}
