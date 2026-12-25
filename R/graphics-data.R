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
  cells <- if (is_sphere(grid)) {
    sphere_cells(grid, scale)
  } else {
    cell_polygons(grid$pts, grid$topology, scale)
  }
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
#' The neighbours of a cylinder or a torus include the units across the
#' edges of the map that are glued (see [som_grid()]): their segments,
#' marked by `wrap`, cross the whole map in the positions of the grid, but
#' join neighbouring prototypes in the space of the data, where they show
#' how the grid closes.
#'
#' @inheritParams grid_cells
#' @param positions `NULL` (default) or the coordinates of the units, a
#'   matrix or a data frame with one row per unit and two numerical columns.
#' @returns A data frame with one row per pair of neighbouring units and
#'   columns `from` and `to` (the indices of the two units, `from < to`), `x`
#'   and `y` (the coordinates of `from`), `xend` and `yend` (those of
#'   `to`), as expected by [ggplot2::geom_segment()], and `wrap`, whether
#'   the units are neighbours across the edges of a cylinder or a torus.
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
    yend = unname(positions[pairs[, 2], 2]),
    wrap = rowSums(abs(attr(pairs, "shift"))) > 0
  )
}

#' Borders between groups of units of a self-organising map
#'
#' `grid_borders()` gives the sides shared by the cells of neighbouring units
#' that belong to different groups, e.g. different super-clusters (see
#' [super_cluster()]): drawn over a display of the map, they delimit the
#' regions of the groups. The side shared by neighbours across the edges of
#' a cylinder or a torus (see [som_grid()]) is drawn twice, on the edge of
#' the map next to each of the two cells.
#'
#' @inheritParams grid_cells
#' @param groups the group of each unit, a vector with one value per unit,
#'   `NA` for a unit of no group: the sides between a group and a unit of
#'   no group are borders, not those between two units of no group.
#' @returns A data frame with one row per side between cells of different
#'   groups (two for the neighbours across the edges of a cylinder or a
#'   torus) and columns
#'   `from` and `to` (the indices of the two units, `from < to`), `x`, `y`,
#'   `xend` and `yend` (the ends of the side), as expected by
#'   [ggplot2::geom_segment()].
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
  first <- groups[pairs[, 1]]
  second <- groups[pairs[, 2]]
  ## a unit of no group (NA) is in a group of its own
  different <- ifelse(is.na(first) | is.na(second),
    is.na(first) != is.na(second), first != second
  )
  if (is_sphere(grid)) {
    pairs <- pairs[different, , drop = FALSE]
    sides <- sphere_sides(grid, pairs)
    return(data.frame(
      from = pairs[sides$pair, 1], to = pairs[sides$pair, 2],
      x = sides$x, y = sides$y, xend = sides$xend, yend = sides$yend
    ))
  }
  shift <- attr(pairs, "shift")[different, , drop = FALSE]
  pairs <- pairs[different, , drop = FALSE]
  from <- grid$pts[pairs[, 1], , drop = FALSE]
  to <- grid$pts[pairs[, 2], , drop = FALSE] + shift
  ## the side shared with a neighbour across the edges of a cylinder or a
  ## torus is on the edge of the map, next to each of the two units
  wrap <- which(rowSums(abs(shift)) > 0)
  index <- c(seq_len(nrow(pairs)), wrap)
  back <- grid$pts[pairs[wrap, 1], , drop = FALSE] -
    shift[wrap, , drop = FALSE]
  from <- rbind(from, back)
  to <- rbind(to, grid$pts[pairs[wrap, 2], , drop = FALSE])
  middle <- (from + to) / 2
  ## the shared side is perpendicular to the segment between the centres,
  ## of length 1 (squares) or 1 / sqrt(3) (hexagons)
  half <- if (grid$topology == "rectangular") 0.5 else 1 / (2 * sqrt(3))
  normal <- cbind(-(to[, 2] - from[, 2]), to[, 1] - from[, 1]) * half
  borders <- data.frame(
    from = pairs[index, 1],
    to = pairs[index, 2],
    x = unname(middle[, 1] - normal[, 1]),
    y = unname(middle[, 2] - normal[, 2]),
    xend = unname(middle[, 1] + normal[, 1]),
    yend = unname(middle[, 2] + normal[, 2])
  )
  borders <- borders[order(index), ]
  rownames(borders) <- NULL
  borders
}

#' Pairs of neighbouring units
#'
#' The neighbours of a unit are the units at distance 1 of its position, or
#' of the position of one of its copies for a cylinder or a torus (see
#' `grid_shifts()`): the neighbours across the edges that are glued. They
#' are found in linear time: the positions of the units and of their
#' copies are keyed by their coordinates on the lattice, and each unit
#' looks up the positions one step away from its own (six directions on a
#' hexagonal grid, four on a rectangular one, eight with the diagonals).
#'
#' @param grid a prior structure.
#' @param diagonals whether the diagonal neighbours of a rectangular grid (at
#'   distance \eqn{\sqrt{2}}{sqrt(2)}) are included, as in the u-matrix.
#' @returns A two-column integer matrix with one row per pair of
#'   neighbouring units `i < j`, sorted by `i` then `j` (then by copy, when
#'   `j` is next to `i` through several copies, on a small cylinder or
#'   torus), with an attribute `shift`: a two-column matrix whose rows give
#'   the translation of the copy of `j` next to `i` (zero, except across the
#'   edges of a cylinder or a torus).
#' @noRd
neighbour_pairs <- function(grid, diagonals = FALSE) {
  if (is_sphere(grid)) {
    return(sphere_pairs(grid))
  }
  shifts <- grid_shifts(grid)
  hexagonal <- grid$topology == "hexagonal"
  ## the rows are sqrt(3) / 2 apart on a hexagonal grid, and its positions
  ## are on a lattice of half units across
  height <- if (hexagonal) sqrt(3) / 2 else 1
  steps <- if (hexagonal) {
    rbind(
      c(1, 0), c(-1, 0), c(0.5, height), c(-0.5, height),
      c(0.5, -height), c(-0.5, -height)
    )
  } else {
    rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1))
  }
  if (diagonals && !hexagonal) {
    steps <- rbind(steps, c(1, 1), c(-1, 1), c(1, -1), c(-1, -1))
  }
  key <- function(points) {
    paste(round(2 * points[, 1]), round(points[, 2] / height))
  }
  size <- grid$size
  pts <- unname(grid$pts)
  ## the copy k of unit j at row (k - 1) * size + j
  copies <- key(do.call(rbind, lapply(seq_len(nrow(shifts)), function(k) {
    pts + rep(shifts[k, ], each = size)
  })))
  found <- do.call(rbind, lapply(seq_len(nrow(steps)), function(k) {
    row <- match(key(pts + rep(steps[k, ], each = size)), copies)
    i <- which(!is.na(row))
    row <- row[i] - 1L
    cbind(i, row %% size + 1L, row %/% size + 1L)
  }))
  found <- found[found[, 1] < found[, 2], , drop = FALSE]
  found <- found[order(found[, 1], found[, 2], found[, 3]), , drop = FALSE]
  pairs <- matrix(as.integer(found[, 1:2]), ncol = 2)
  attr(pairs, "shift") <- shifts[found[, 3], , drop = FALSE]
  pairs
}

#' Segments between units, across the edges of a cylinder or a torus
#'
#' The segment between two units joins the first unit to the nearest copy
#' of the second one (see `grid_shifts()`). When this copy is not the unit
#' itself, the segment crosses the edges of a cylinder or a torus: it is
#' drawn as two parts, from each unit towards the nearest copy of the other
#' one, up to the edge of the map (see `wrap_box()`).
#'
#' @param grid a prior structure.
#' @param from,to the indices of the units at the ends of the segments.
#' @returns A data frame with one row per drawn segment and columns `pair`
#'   (the index of the segment in `from` and `to`), `x`, `y`, `xend` and
#'   `yend`; a segment across the wrap gives two rows.
#' @noRd
wrapped_segments <- function(grid, from, to) {
  if (is_sphere(grid)) {
    return(sphere_segments(grid, from, to))
  }
  start <- grid$pts[from, , drop = FALSE]
  end <- grid$pts[to, , drop = FALSE]
  shift <- nearest_shifts(grid, from, to)
  wrap <- rowSums(abs(shift)) > 0
  direct <- data.frame(
    pair = seq_along(from),
    x = unname(start[, 1]), y = unname(start[, 2]),
    xend = unname(end[, 1]), yend = unname(end[, 2])
  )
  if (!any(wrap)) {
    return(direct)
  }
  box <- wrap_box(grid)
  there <- clip_to_box(
    start[wrap, , drop = FALSE], end[wrap, , drop = FALSE] +
      shift[wrap, , drop = FALSE], box
  )
  back <- clip_to_box(
    end[wrap, , drop = FALSE], start[wrap, , drop = FALSE] -
      shift[wrap, , drop = FALSE], box
  )
  direct$xend[wrap] <- there[, 1]
  direct$yend[wrap] <- there[, 2]
  across <- data.frame(
    pair = which(wrap),
    x = unname(end[wrap, 1]), y = unname(end[wrap, 2]),
    xend = unname(back[, 1]), yend = unname(back[, 2])
  )
  result <- rbind(direct, across)
  result <- result[order(result$pair), ]
  rownames(result) <- NULL
  result
}

#' The period of a cylinder or a torus around its units
#'
#' @param grid a prior structure that wraps.
#' @returns A list with components `x` and `y`, the ranges of a rectangle
#'   centred on the units, whose sides are the periods of the grid (see
#'   `grid_shifts()`), infinite in a direction in which it does not wrap:
#'   it holds each unit once, and none of their copies.
#' @noRd
wrap_box <- function(grid) {
  shifts <- grid_shifts(grid)
  periods <- c(max(shifts[, 1]), max(shifts[, 2]))
  periods[periods == 0] <- Inf
  centre <- c(mean(range(grid$pts[, 1])), mean(range(grid$pts[, 2])))
  list(
    x = centre[1] + c(-1, 1) * periods[1] / 2,
    y = centre[2] + c(-1, 1) * periods[2] / 2
  )
}

#' Clip segments at the edge of a rectangle
#'
#' @param start a two-column matrix of points in the rectangle.
#' @param end a two-column matrix of points out of it.
#' @param box a list with the ranges `x` and `y` of the rectangle.
#' @returns A two-column matrix: the points where the segments from `start`
#'   to `end` leave the rectangle.
#' @noRd
clip_to_box <- function(start, end, box) {
  direction <- end - start
  exit_time <- function(position, step, range) {
    ifelse(step > 0, (range[2] - position) / step,
      ifelse(step < 0, (range[1] - position) / step, Inf)
    )
  }
  time <- pmin(
    exit_time(start[, 1], direction[, 1], box$x),
    exit_time(start[, 2], direction[, 2], box$y),
    1
  )
  unname(start + direction * time)
}

#' Translations of the nearest copies of units
#'
#' @param grid a prior structure.
#' @param from,to the indices of pairs of units.
#' @returns A two-column matrix whose rows give the translation of the copy
#'   of `to` nearest to `from` (see `grid_shifts()`): zero for a grid that
#'   does not wrap, and for the units closer on the sheet than across the
#'   wrap.
#' @noRd
nearest_shifts <- function(grid, from, to) {
  shifts <- grid_shifts(grid)
  if (length(from) == 0L) {
    return(shifts[0, , drop = FALSE])
  }
  step <- grid$pts[to, , drop = FALSE] - grid$pts[from, , drop = FALSE]
  lengths <- vapply(seq_len(nrow(shifts)), function(k) {
    (step[, 1] + shifts[k, 1])^2 + (step[, 2] + shifts[k, 2])^2
  }, numeric(length(from)))
  lengths <- matrix(lengths, nrow = length(from))
  ## the null translation wins the ties, within rounding errors
  null <- which(rowSums(abs(shifts)) == 0)
  best <- apply(lengths, 1, function(l) {
    if (l[null] <= min(l) + 1e-8) null else which.min(l)
  })
  shifts[best, , drop = FALSE]
}

#' U-matrix of a self-organising map
#'
#' `u_matrix()` computes the u-matrix of a fitted self-organising map (Ultsch
#' and Siemon, 1990), in one of its simplest forms: the mean distance between
#' the prototype of each unit and the prototypes of its neighbours. Low
#' values are found inside groups of similar units, high values on the
#' borders between groups.
#'
#' A GTM has no u-matrix: its magnification factors take its place (see
#' [magnification()]), and `u_matrix()` stops with an error of class
#' `"yasomi_error_unsupported"` for a GTM, or for the distances between
#' its prototypes.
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
#'   [autoplot.som_prototype_dist()]). The middles between neighbours across
#'   the edges of a cylinder or a torus (see [som_grid()]) are on the edges
#'   of the map: their values are given on both edges (and at the four
#'   corners of a torus).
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
  if (is_sphere(grid)) {
    ## the values between neighbours are at the points of the sphere twice
    ## as fine
    finer <- sphere_finer(grid)
    between <- data.frame(
      unit = NA_integer_,
      x = unname(finer$grid$pts[finer$pairs, 1]),
      y = unname(finer$grid$pts[finer$pairs, 2]),
      distance = pair_distances
    )
    return(rbind(units, between))
  }
  shift <- attr(pairs, "shift")
  ends <- grid$pts[pairs[, 2], , drop = FALSE] + shift
  middles <- (grid$pts[pairs[, 1], , drop = FALSE] + ends) / 2
  if (is_wrapped(grid)) {
    ## the middle between neighbours across the edges of a cylinder or a
    ## torus is on an edge of the map: it is drawn on every edge where a
    ## copy of it falls, next to each of the two units (at the four corners
    ## of the map of a torus)
    height <- if (grid$topology == "hexagonal") sqrt(3) / 2 else 1
    copies <- wrap_copies(grid, middles, margin = c(0.5, height / 2))
    middles <- rbind(middles, copies$points)
    pair_distances <- c(pair_distances, pair_distances[copies$index])
  }
  middle_x <- middles[, 1]
  middle_y <- middles[, 2]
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
#' `distance_surface()` turns the distances between neighbouring
#' prototypes of a fitted self-organising map into a smooth surface sampled
#' on a regular grid, the smooth form of its u-matrix (see [u_matrix()]),
#' for displays such as [ggplot2::geom_raster()] or
#' [ggplot2::geom_contour_filled()].
#'
#' Each distance between the prototypes of two neighbouring units is placed
#' at the middle of the segment joining them, as in the `"full"` form of
#' [u_matrix()] (the diagonals of a square of a rectangular grid sharing
#' their middle and their mean distance). The surface smooths these
#' distances by a Gaussian kernel of standard deviation `sigma`, in unit
#' spacings (Nadaraya, 1964; Watson, 1964): its value at a point is the
#' mean of the distances weighted by the Gaussian of their distance to the
#' point. The surface thus stays within the range of the distances
#' around each point. With the default `sigma`, its value at a unit is
#' close to the mean distance to its neighbours, the `"mean"` form of the
#' u-matrix, and its ridges lie between the units whose prototypes are far
#' apart; a smaller `sigma` sharpens the ridges, a larger one smooths the
#' variations of the distances between neighbours.
#'
#' The surface of a cylinder or a torus (see [som_grid()]) uses the
#' copies of the distances across the edges of the map, so that it
#' continues across them, and that of a sphere (see [som_sphere()]) is
#' smoothed on the sphere, with the chords of the sphere on which
#' neighbouring units are one apart on average; its nodes outside the
#' outline of the map are `NA`. A single row of units (a line or a ring,
#' see [som_grid()]) has no height: the surface repeats its values along
#' the row over the height of a unit, half a unit on each side of the row
#' (on `ny` horizontal lines, three by default). A map with a single unit
#' has no surface, nor has a GTM, as it has no u-matrix (see [u_matrix()]).
#'
#' @inheritParams u_matrix
#' @param nx,ny `NULL` (default) or the number of vertical and horizontal
#'   lines of the regular grid of the surface: by default, about four per
#'   distance between neighbouring units, over the range of the positions
#'   of the units (see Details for a single row).
#' @param outer whether the surface extends half a unit beyond the positions
#'   of the units on every side (default `FALSE`).
#' @param sigma the standard deviation of the Gaussian kernel, in unit
#'   spacings (0.3 by default).
#' @returns A data frame with one row per node of the regular grid, ordered
#'   by `y` then `x`, and columns `x`, `y` (in the coordinates of the prior
#'   structure) and `distance`.
#' @references Nadaraya, E. A. (1964) On estimating regression. *Theory of
#'   Probability and Its Applications*, 9(1), 141--142.
#'
#'   Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
#'   maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#'
#'   Watson, G. S. (1964) Smooth regression analysis. *Sankhya, Series A*,
#'   26(4), 359--372.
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
distance_surface <- function(x, nx = NULL, ny = NULL, outer = FALSE,
                             sigma = 0.3) {
  pd <- data_layer_distances(x)
  if (!is.null(nx)) {
    check_count(nx)
  }
  if (!is.null(ny)) {
    check_count(ny)
  }
  check_flag(outer)
  check_number(sigma, positive = TRUE)
  grid <- attr(pd, "grid")
  if (grid$size < 2L) {
    cli::cli_abort(
      c("The surface of the distances needs a map with at least two units",
        "x" = "The map has a single unit."
      ),
      class = "yasomi_error_dimension"
    )
  }
  if (is_sphere(grid)) {
    surface <- sphere_surface(pd, nx, ny, sigma)
    surface$distance[!surface$inside] <- NA
    surface$inside <- NULL
    return(surface)
  }
  nodes <- surface_nodes(grid, 4)
  xlim <- range(grid$pts[, 1])
  ylim <- range(grid$pts[, 2])
  xo <- seq(xlim[1], xlim[2], length.out = nx %||% nodes[1])
  yo <- seq(ylim[1], ylim[2], length.out = ny %||% nodes[2])
  if (outer) {
    xo <- c(min(xo) - 0.5, xo, max(xo) + 0.5)
    yo <- c(min(yo) - 0.5, yo, max(yo) + 0.5)
  }
  smooth <- edge_smoother(pd, sigma)
  ## a single row of units (a line or a ring, a column being laid out as a
  ## row) has no height: its values along the row, repeated
  if (all(grid$pts[, 2] == grid$pts[1, 2])) {
    rows <- if (is.null(ny)) 3L else ny
    yo <- grid$pts[1, 2] +
      if (rows > 1L) seq(-0.5, 0.5, length.out = rows) else 0
    profile <- smooth(cbind(xo, grid$pts[1, 2]))
    surface <- rep(profile, times = length(yo))
  } else {
    surface <- smooth(as.matrix(expand.grid(xo, yo)))
  }
  data.frame(
    x = rep(xo, times = length(yo)),
    y = rep(yo, each = length(xo)),
    distance = surface
  )
}

#' Standard deviation of the kernel of a smooth u-matrix
#'
#' @param sigma `NULL` or the standard deviation given to a display, in unit
#'   spacings.
#' @param call the environment of the call, for the error messages.
#' @returns `sigma`, checked, or 0.3, the default of [distance_surface()].
#' @noRd
surface_sigma <- function(sigma, call = rlang::caller_env()) {
  if (is.null(sigma)) {
    return(0.3)
  }
  check_number(sigma, positive = TRUE, call = call)
  sigma
}

#' Smoother of the distances between neighbouring prototypes
#'
#' The distances between the prototypes of neighbouring units, at the
#' middles of their segments (see [distance_surface()]), smoothed by a
#' Gaussian kernel (see `kernel_smooth()`).
#'
#' @param pd the distances between the prototypes.
#' @param sigma the standard deviation of the Gaussian, in unit spacings.
#' @returns A function of points, which gives the smoothed distances at
#'   them: positions on a flat map (a two-column matrix), at most one unit
#'   spacing away from the range of the positions of the units, with the
#'   copies of the middles across the edges of a cylinder or a torus (see
#'   `periodic_values()`) as far as the kernel reaches; points of the unit
#'   sphere (a three-column matrix) for a sphere, whose middles are those
#'   of the arcs between neighbouring units, with the chords of the sphere
#'   on which neighbouring units are one apart on average.
#' @noRd
edge_smoother <- function(pd, sigma) {
  grid <- attr(pd, "grid")
  if (is_sphere(grid)) {
    pairs <- neighbour_pairs(grid)
    middles <- grid$sphere[pairs[, 1], , drop = FALSE] +
      grid$sphere[pairs[, 2], , drop = FALSE]
    middles <- middles / sqrt(rowSums(middles^2))
    distances <- matrix(as.matrix(pd)[pairs])
    scale <- grid$diam / pi
    return(function(points) {
      as.vector(
        kernel_smooth(points * scale, middles * scale, distances, sigma)
      )
    })
  }
  um <- u_matrix(pd, form = "full")
  between <- is.na(um$unit)
  continued <- periodic_values(
    grid, cbind(um$x, um$y)[between, , drop = FALSE], um$distance[between],
    margin = 1 + 6 * sigma
  )
  function(points) {
    as.vector(kernel_smooth(
      points, continued$points, matrix(continued$values), sigma
    ))
  }
}

#' Copies of points around a cylinder or a torus
#'
#' @param grid a prior structure that wraps.
#' @param points a two-column matrix of positions on the map.
#' @param margin the width of the band around the units in which the
#'   copies are kept, horizontally and vertically (a single value for
#'   both).
#' @returns A list with components `points`, the copies of `points`
#'   translated by the periods of the grid (see `grid_shifts()`) that fall
#'   within `margin` of the positions of the units (up to rounding errors),
#'   and `index`, the index of the original of each copy.
#' @noRd
wrap_copies <- function(grid, points, margin) {
  shifts <- grid_shifts(grid)
  shifts <- shifts[rowSums(abs(shifts)) > 0, , drop = FALSE]
  margin <- rep_len(margin, 2) + 1e-8
  xlim <- range(grid$pts[, 1]) + c(-margin[1], margin[1])
  ylim <- range(grid$pts[, 2]) + c(-margin[2], margin[2])
  copies <- lapply(seq_len(nrow(shifts)), function(k) {
    moved <- sweep(points, 2, shifts[k, ], "+")
    inside <- moved[, 1] >= xlim[1] & moved[, 1] <= xlim[2] &
      moved[, 2] >= ylim[1] & moved[, 2] <= ylim[2]
    list(points = moved[inside, , drop = FALSE], index = which(inside))
  })
  list(
    points = do.call(rbind, lapply(copies, `[[`, "points")),
    index = unlist(lapply(copies, `[[`, "index"))
  )
}

#' Values continued across the edges of a map that wraps
#'
#' @param grid a flat prior structure.
#' @param points a two-column matrix of positions in the coordinates of the
#'   grid, such as those of the values of the u-matrix.
#' @param values the value at each position.
#' @param margin the distance from the positions of the units within which
#'   the copies are kept (2 by default).
#' @returns A list with `points` and `values`: on a cylinder or a torus, the
#'   positions and the values plus their copies translated by the periods
#'   of the grid within `margin` of it (see `wrap_copies()`), each position
#'   once (the values on the edges of the `"full"` form of the u-matrix are
#'   already copied); otherwise, `points` and `values` unchanged.
#' @noRd
periodic_values <- function(grid, points, values, margin = 2) {
  if (!is_wrapped(grid)) {
    return(list(points = points, values = values))
  }
  copies <- wrap_copies(grid, points, margin = margin)
  points <- rbind(points, copies$points)
  values <- c(values, values[copies$index])
  unique_points <- !duplicated(round(points, 6))
  list(
    points = points[unique_points, , drop = FALSE],
    values = values[unique_points]
  )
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
  check_no_gtm(x, "u-matrix", call = call)
  if (inherits(x, "som_prototype_dist")) {
    return(x)
  }
  if (inherits(x, "som_fit")) {
    ## between neighbouring units only: defined for every map
    return(all_prototype_distances(x))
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
