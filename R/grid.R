#' Prior structure of a self-organising map
#'
#' `som_grid()` creates the prior structure (the grid) of a self-organising
#' map: a set of units at positions in the plane, on a rectangular or
#' hexagonal lattice. The distances between these positions define the
#' neighbourhood relations between the units (see [som_model()]).
#'
#' The units are laid out row by row, from the top left corner. In a
#' hexagonal grid, the rows are \eqn{\sqrt{3}/2}{sqrt(3)/2} apart and every
#' other row is shifted by one half, so that each unit is at distance 1 from
#' its six direct neighbours. A grid with `xdim = 1` is transposed into a
#' single row.
#'
#' The distances between the units are, by default, the Euclidean distances
#' between their positions. With `distance = "manhattan"`, the distance
#' between two units is the number of steps between direct neighbours that
#' lead from one to the other: the sum of the absolute differences of their
#' coordinates in a rectangular grid, where each unit has four direct
#' neighbours, the length of the shortest path on the lattice in a
#' hexagonal grid, where each unit has six. With `distance = "maximum"`
#' (rectangular grids only), it is the largest absolute difference of their
#' coordinates: the units at distance 1 from a unit are its eight neighbours,
#' diagonals included, and the units within a distance \eqn{r}{r} form a
#' square. Letrémy's distance (`distance = "letremy"`, rectangular grids
#' only) comes from his SAS programs (Letrémy, 2005) and SOMbrero. It is the
#' maximum distance, except between direct neighbours (in the same row or
#' column), at distance 1/2: with the zero-one kernel, the radius 1/2
#' selects a unit and its four direct neighbours, between the unit alone
#' (radius 0) and the square of its eight neighbours (radius 1). Meant for
#' the zero-one kernel and Letrémy's annealing (`decrease = "letremy"` in
#' [som_model()]), it is not a metric: two steps along a row are at distance
#' 2, not 1. The neighbourhood kernels of the training (see [som_model()])
#' use these distances, as do the measures based on the distances of the
#' grid ([trustworthiness()], [topographic_product()], the neighbourhood
#' frequencies of [som_reliability()]). The displays and the measures based
#' on the neighbours of the units use the direct neighbours of the lattice,
#' whatever the distance (and the diagonal units with `diagonals = TRUE`,
#' see [topographic_error()]). These displays and measures are the
#' topographic error, the error of Kaski and Lagus, the connectivity, the
#' topographic function, the u-matrix and the contiguous super-clusters.
#'
#' By default, the grid is a sheet, with edges. `wrap` glues opposite edges
#' of the map. With `wrap = "horizontal"`, the left and right edges are
#' glued: the last unit of each row is a direct neighbour of the first one,
#' each row is a ring and the grid is a cylinder. With `wrap = "vertical"`,
#' the top and bottom edges are glued: the last row is a neighbour of the
#' first row, each column is a ring and the grid is a cylinder too. With
#' `wrap = "both"`, the grid is a torus. A side of a single unit does not
#' wrap: a single row that wraps horizontally (or in both directions) is a
#' ring, and a single column is laid out as a row, with its wrap. Along a
#' direction in which the grid wraps, every unit has the same neighbourhood:
#' the units on the edges of the map are not pulled towards its inside, as
#' the units on the edges of a sheet are. The distance between two units is
#' the shortest distance between the first one and the copies of the second
#' one translated by the periods of the grid, `xdim` horizontally and the
#' height of the `ydim` rows vertically, with any of the distances above. A
#' grid that wraps horizontally has at least three units per row; a
#' rectangular grid that wraps vertically has at least three rows, a
#' hexagonal one an even number of rows, at least four (its rows are
#' shifted alternately): the neighbours across the edges of the map are
#' then not direct neighbours too. A cylinder or a torus is drawn as the
#' sheet obtained by cutting it along the edges that are glued. What lies
#' between neighbours across these edges is drawn on the edges, next to each
#' of the two units: borders between super-clusters, connections, values of
#' the full u-matrix (see [grid_edges()] and [u_matrix()]). The PCA
#' initialisation lays a torus on a flat torus and a cylinder on an
#' elliptic cylinder in the space of the data (see [som_init_pca()]).
#' [som_sphere()] creates a closed prior structure without edges, a sphere.
#'
#' The size of the grid, `diam`, sets the default radii of the training.
#' For a rectangular grid, it is the distance between the corners of the
#' rectangle covered by the cells of the units:
#' \eqn{\sqrt{xdim^2 + ydim^2}}{sqrt(xdim^2 + ydim^2)} with the Euclidean
#' distance, \eqn{xdim + ydim} with the Manhattan distance and
#' \eqn{\max(xdim, ydim)}{max(xdim, ydim)} with the maximum distance and
#' Letrémy's. For a
#' hexagonal grid, it is the distance between the first and the last unit.
#' The size of a rectangular grid that wraps is computed with its sides
#' halved in the directions in which it wraps: the largest distance between
#' two points of the continuous cylinder or torus. That of a hexagonal grid
#' that wraps is the largest distance between two of its units.
#'
#' The print and summary methods describe the grid;
#' [autoplot()][autoplot.som_grid()] draws it with ggplot2.
#'
#' @param xdim the horizontal dimension of the grid (number of units per
#'   row), a positive integer.
#' @param ydim the vertical dimension of the grid (number of rows), a
#'   positive integer.
#' @param topology the topology of the grid, `"rectangular"` (default) or
#'   `"hexagonal"`.
#' @param distance the distance between the units, `"euclidean"` (default),
#'   `"manhattan"`, `"maximum"` or `"letremy"` (the last two on rectangular
#'   grids only); see Details.
#' @param wrap the edges of the map that are glued: `"none"` (default, a
#'   sheet), `"horizontal"` (the left and right edges, a cylinder),
#'   `"vertical"` (the top and bottom edges, a cylinder) or `"both"` (a
#'   torus); see Details.
#' @param x,object an object of class `"som_grid"`.
#' @param ... not used.
#' @returns `som_grid()` returns an object of class `"som_grid"`, a list with
#'   components
#'
#'   - `pts`: a two-column matrix of the positions of the units, with
#'     columns `x` and `y`: the first unit at the top left corner, at `x =
#'     1`, the bottom row at `y = 1`, neighbouring units at a distance of 1
#'     (on a hexagonal grid, every other row, from the second one from the
#'     top, shifted by half a unit to the right);
#'   - `xdim`, `ydim`, `topology`, `distance`: as in the arguments (with
#'     `xdim` and `ydim` exchanged for a single column);
#'   - `wrap`: the directions in which the grid wraps, as in the arguments
#'     but without the sides of a single unit (`"horizontal"` for a ring);
#'   - `size`: the number of units, `xdim * ydim`;
#'   - `diam`: the size of the grid (see Details);
#'   - `dist`: the matrix of the distances between the units.
#'
#'   `print()` returns `x` invisibly, `format()` a character vector and
#'   `summary()` the grid itself, which `print()` then describes.
#' @references Letrémy, P. (2005) Programmes basés sur l'algorithme de
#'   Kohonen et dédiés à l'analyse des données, SAS/IML programs.
#'
#'   Villa-Vialaneix, N. et al. SOMbrero: SOM bound to realize Euclidean
#'   and relational outputs, R package,
#'   <https://CRAN.R-project.org/package=SOMbrero>.
#' @family SOM fitting
#' @examples
#' # a rectangular grid
#' sg <- som_grid(10, 7)
#' sg
#'
#' # a hexagonal one
#' som_grid(9, 11, topology = "hexagonal")
#'
#' # square neighbourhoods
#' som_grid(10, 7, distance = "maximum")$dist[1:4, 1:4]
#'
#' # Letrémy's distance: the direct neighbours at distance 1/2
#' som_grid(10, 7, distance = "letremy")$dist[1:4, c(1:4, 11:14)]
#'
#' # a torus: the first unit is a neighbour of the last unit of its row
#' # (10) and of the first unit of the last row (61)
#' torus <- som_grid(10, 7, wrap = "both")
#' torus
#' torus$dist[1, c(2, 10, 11, 61)]
#'
#' # a cylinder: each row is a ring, but the first and last rows are apart
#' cylinder <- som_grid(10, 7, wrap = "horizontal")
#' cylinder
#' cylinder$dist[1, c(2, 10, 11, 61)]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
#' @export
som_grid <- function(xdim, ydim, topology = c("rectangular", "hexagonal"),
                     distance = c(
                       "euclidean", "manhattan", "maximum", "letremy"
                     ),
                     wrap = c("none", "horizontal", "vertical", "both")) {
  check_count(xdim)
  check_count(ydim)
  topology <- match.arg(topology)
  distance <- match.arg(distance)
  wrap <- match.arg(wrap)
  if (topology == "hexagonal" && distance %in% c("maximum", "letremy")) {
    cli::cli_abort(
      c("The distance {.val {distance}} is not available on a hexagonal
         grid",
        "i" = "Use {.code distance = \"euclidean\"} or
               {.code distance = \"manhattan\"}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_wrap(xdim, ydim, topology, wrap)
  grid_layout(xdim, ydim, topology, distance, wrap)
}

#' Shape of a prior structure
#'
#' A single column is laid out as a single row, with its wrap, and a side
#' of a single unit does not wrap (see [som_grid()]).
#'
#' @param xdim,ydim the dimensions of the grid, as given to [som_grid()].
#' @param wrap the edges that are glued, as given to [som_grid()].
#' @returns A list with components `xdim` and `ydim`, the dimensions of the
#'   grid as laid out, `wrap`, the directions in which it wraps, and
#'   `transposed`, whether a single column was laid out as a row.
#' @noRd
grid_shape <- function(xdim, ydim, wrap) {
  horizontal <- wrap %in% c("horizontal", "both")
  vertical <- wrap %in% c("vertical", "both")
  transposed <- xdim == 1 && ydim > 1
  if (transposed) {
    sides <- c(ydim, xdim)
    directions <- c(vertical, horizontal)
  } else {
    sides <- c(xdim, ydim)
    directions <- c(horizontal, vertical)
  }
  directions <- directions & sides > 1
  list(
    xdim = sides[1], ydim = sides[2],
    wrap = c("none", "horizontal", "vertical", "both")[
      1L + directions[1] + 2L * directions[2]
    ],
    transposed = transposed
  )
}

#' Check the dimensions of a grid that wraps
#'
#' The neighbours of a unit across the edges of a cylinder or a torus must
#' not also be its direct neighbours: a grid that wraps horizontally has at
#' least three units per row, a rectangular grid that wraps vertically at
#' least three rows. The rows of a hexagonal grid are shifted alternately,
#' so that a hexagonal grid that wraps vertically has an even number of
#' rows, at least four. A single column is laid out as a single row, and a
#' side of a single unit does not wrap (see `grid_shape()`).
#'
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param wrap the edges that are glued (see [som_grid()]).
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_wrap <- function(xdim, ydim, topology, wrap,
                       call = rlang::caller_env()) {
  shape <- grid_shape(xdim, ydim, wrap)
  horizontal <- shape$wrap %in% c("horizontal", "both")
  vertical <- shape$wrap %in% c("vertical", "both")
  rows <- if (topology == "rectangular") {
    shape$ydim >= 3
  } else {
    shape$ydim >= 4 && shape$ydim %% 2 == 0
  }
  needs <- c(
    if (horizontal && shape$xdim < 3) {
      "A grid that wraps horizontally has at least three units per row."
    },
    if (vertical && !rows && topology == "rectangular") {
      "A rectangular grid that wraps vertically has at least three rows."
    },
    if (vertical && !rows && topology == "hexagonal") {
      "A hexagonal grid that wraps vertically has an even number of rows,
       at least four."
    }
  )
  if (length(needs) == 0L) {
    return(invisible(NULL))
  }
  layout <- if (shape$transposed) { # nolint: object_usage_linter.
    "A single column is laid out as a single row, with its wrap."
  }
  cli::cli_abort(
    c("The grid cannot wrap as asked.",
      "x" = "The grid has {shape$xdim} unit{?s} per row and {shape$ydim}
             row{?s}.",
      "i" = layout,
      rlang::set_names(needs, rep("i", length(needs)))
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Suggest a prior structure for data
#'
#' `suggest_grid()` suggests the dimensions of a grid for data, with the
#' heuristics of the SOM Toolbox for Matlab (Vesanto et al., 2000): by
#' default \eqn{5\sqrt{n}}{5 sqrt(n)} units for \eqn{n} observations, and
#' sides in the ratio of the standard deviations of the data along their
#' first two principal axes. The PCA initialisation ([som_init_pca()])
#' lays the grid along these axes, within two standard deviations of the
#' centre of the data: a grid in the same proportions as the data keeps
#' this layout regular.
#'
#' The principal axes are those of the PCA initialisation: a principal
#' component analysis for vector data, scaled as `scaling` asks (see the
#' section "Scaling" of [som_model()]), its factors coded as `factors` and
#' `ordered` ask (see the section "Factors" of [som_model()]), with their
#' missing values replaced by the means of their variables; a classical
#' multidimensional scaling
#' for dissimilarities; a kernel principal component analysis for a kernel
#' matrix. All are weighted by `weights`. With a ratio \eqn{\rho}{rho}
#' between the first two standard deviations, the grid has
#' \eqn{y_{dim} = \sqrt{u / (\rho h)}}{ydim = sqrt(u / (rho h))} rows,
#' rounded, for \eqn{u} = `units`, where \eqn{h} is the distance between
#' two rows (1 for a rectangular grid, \eqn{\sqrt{3}/2}{sqrt(3)/2} for a
#' hexagonal one), and \eqn{x_{dim} = u / y_{dim}}{xdim = u / ydim} units
#' per row, rounded, so that the width of the grid is about
#' \eqn{\rho}{rho} times its height. Data with a single principal axis
#' get a chain of units. The number of units of the grid is close to
#' `units`, not always equal to it.
#'
#' A grid that wraps (see `wrap` in [som_grid()]) is laid out by the PCA
#' initialisation on ellipses that span two standard deviations along
#' principal axes (see [som_init_pca()]), and its proportions follow their
#' perimeters instead. Around a cylinder, the ellipse lies along the pair
#' of the first three axes whose standard deviations are the closest, and
#' the cylinder runs along the remaining axis, over four standard
#' deviations: \eqn{\rho}{rho} is the ratio of the perimeter of the ellipse
#' and of this length, that of the side that wraps (the width of the grid
#' for `"horizontal"`, its height for `"vertical"`) and of the other side.
#' A torus lies on two ellipses, those of the first two axes and of the
#' next two: \eqn{\rho}{rho} is the ratio of their perimeters, the longer
#' side of the grid going around the first. A side that wraps has at least
#' three units, and a hexagonal grid that wraps vertically an even number
#' of rows, at least four. Data in a plane (two principal axes) give a
#' cylinder of zero length, a ring of a single row, and so do data in
#' fewer than three dimensions on a torus.
#'
#' The size of the grid remains a choice: [som_tune()] and [glance()]
#' compare the quality of maps of different sizes (see
#' `vignette("quality", package = "yasomi")`).
#'
#' @param data the data: a numeric matrix, a data frame (with factors, as
#'   for [fit()][fit.som_model()]), a `"dist"` object, a kernel matrix, a
#'   Nyström approximation (see [nystrom_data()]) or principal coordinates
#'   (see [reduced_data()]).
#' @param units the approximate number of units of the grid, by default
#'   \eqn{5\sqrt{n}}{5 sqrt(n)} rounded up for \eqn{n} observations.
#' @param topology,distance,wrap the topology of the grid, the distance
#'   between its units and the edges glued together (see [som_grid()]).
#' @param scaling the scaling of vector data, as in [som_model()]:
#'   `"none"` (default), `"centre"` or `"unit_variance"`.
#' @param factors,ordered the coding of the factors of a data frame, as in
#'   [som_model()].
#' @param weights optional weights of the observations.
#' @returns A prior structure, an object of class `"som_grid"` (see
#'   [som_grid()]).
#' @references Vesanto, J., Himberg, J., Alhoniemi, E. and Parhankangas, J.
#'   (2000) *SOM Toolbox for Matlab 5*, Report A57, Helsinki University of
#'   Technology.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' grid <- suggest_grid(X, topology = "hexagonal")
#' grid
#' # the standard deviations along the first two principal axes
#' prcomp(X)$sdev[1:2]
#' # a smaller grid in the same proportions
#' suggest_grid(X, units = 30)
#' # a cylinder around the first two axes, short along the third one
#' suggest_grid(X, wrap = "horizontal")
#' # a torus around the first two axes and the next two
#' suggest_grid(X, topology = "hexagonal", wrap = "both")
#' @export
suggest_grid <- function(data, units = NULL,
                         topology = c("rectangular", "hexagonal"),
                         distance = c(
                           "euclidean", "manhattan", "maximum", "letremy"
                         ),
                         wrap = c("none", "horizontal", "vertical", "both"),
                         scaling = c("none", "centre", "unit_variance"),
                         factors = c(
                           "balanced", "raw", "standardised", "famd"
                         ),
                         ordered = c("indicators", "integer"),
                         weights = NULL) {
  topology <- match.arg(topology)
  distance <- match.arg(distance)
  wrap <- match.arg(wrap)
  scaling <- rlang::arg_match(scaling)
  factors <- rlang::arg_match(factors)
  ordered <- rlang::arg_match(ordered)
  data <- prepare_training_data(data, NULL,
    list(factors = factors, ordered = ordered),
    call = rlang::current_env()
  )
  coding <- attr(data, "coding")
  attr(data, "coding") <- NULL
  if (inherits(data, c("nystrom_data", "reduced_data"))) {
    data <- data$coordinates
  }
  type <- data_type(data)
  if (!type %in% c("numerical", "relational", "kernel")) {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(type)
    cli::cli_abort(
      c("{.fn suggest_grid} does not handle {what}",
        "i" = "Use vector data, a {.cls dist} object or a kernel matrix."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_scaling(list(scaling = scaling), data)
  n <- data_size(data)
  if (!is.null(weights)) {
    check_weights(weights, n)
  }
  if (is.null(units)) {
    units <- ceiling(5 * sqrt(n))
  }
  check_count(units)
  data <- fill_missing_means(data, weights)
  if (type == "numerical") {
    data <- apply_scaling(data, data_scaling(data, weights, scaling, coding))
  }
  sdev <- c(principal_sdev(data, weights), 0, 0, 0)
  ratio <- grid_ratio(sdev, wrap)
  height <- if (topology == "hexagonal") sqrt(3) / 2 else 1
  ydim <- min(units, max(1, round(sqrt(units / (ratio * height)))))
  xdim <- max(1, round(units / ydim))
  dims <- wrapped_dims(xdim, ydim, units, topology, wrap)
  som_grid(dims[1], dims[2],
    topology = topology, distance = distance, wrap = wrap
  )
}

#' Proportions of a grid suited to the principal axes of data
#'
#' @param sdev the standard deviations along the principal axes, in
#'   decreasing order, padded with zeros to at least four.
#' @param wrap the edges glued together (see [som_grid()]).
#' @returns The ratio of the width and of the height of the grid (see
#'   [suggest_grid()]): for a sheet, the ratio of the first two standard
#'   deviations; for a cylinder, the ratio of the perimeter of its ellipse
#'   and of its length, inverted when it wraps vertically; for a torus,
#'   the ratio of the perimeters of its two ellipses. `Inf` (or 0) when
#'   the length or the second ellipse vanish, 1 for constant data.
#' @noRd
grid_ratio <- function(sdev, wrap) {
  if (sdev[1] == 0) {
    return(1)
  }
  if (wrap == "none") {
    return(sdev[1] / sdev[2])
  }
  if (wrap == "both") {
    return(
      ellipse_perimeter(sdev[1], sdev[2]) / ellipse_perimeter(sdev[3], sdev[4])
    )
  }
  ## the ellipse on the pair of the closest standard deviations, as in
  ## `cylinder_grid_layout()` (s1 / s2 <= s2 / s3, without dividing by zero)
  first_pair <- sdev[1] * sdev[3] <= sdev[2]^2
  ratio <- if (first_pair) {
    ellipse_perimeter(sdev[1], sdev[2]) / (2 * sdev[3])
  } else {
    ellipse_perimeter(sdev[2], sdev[3]) / (2 * sdev[1])
  }
  if (wrap == "vertical") 1 / ratio else ratio
}

#' Perimeter of an ellipse
#'
#' @param a,b the semi-axes.
#' @returns Ramanujan's first approximation of the perimeter: exact for a
#'   circle, 0.4% short for a segment, the largest error.
#' @noRd
ellipse_perimeter <- function(a, b) {
  pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)))
}

#' Dimensions of a grid that wraps
#'
#' @param xdim,ydim the dimensions suggested by the proportions of the
#'   data.
#' @param units the number of units asked.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param wrap the edges glued together (see [som_grid()]).
#' @returns The dimensions, changed as little as possible so that the grid
#'   can wrap (see `check_wrap()`): at least three units along a side that
#'   wraps, and an even number of rows, at least four, for a hexagonal grid
#'   that wraps vertically. A side of a single unit does not wrap, and a
#'   single column is laid out as a ring (see `grid_shape()`).
#' @noRd
wrapped_dims <- function(xdim, ydim, units, topology, wrap) {
  vertical <- wrap %in% c("vertical", "both")
  if (xdim == 1) {
    if (vertical && ydim == 2) {
      ydim <- 3
    }
    return(c(xdim, ydim))
  }
  rows <- function(ydim) {
    if (topology == "hexagonal") max(4, 2 * round(ydim / 2)) else max(3, ydim)
  }
  if (vertical && ydim > 1) {
    ydim <- rows(ydim)
    xdim <- max(1, round(units / ydim))
  }
  if (wrap %in% c("horizontal", "both") && xdim == 2) {
    xdim <- 3
    ydim <- max(1, round(units / xdim))
    if (vertical && ydim > 1) {
      ydim <- rows(ydim)
    }
  }
  c(xdim, ydim)
}

#' Lay out the units of a prior structure
#'
#' Computes the positions of the units and the size of the grid, as
#' documented in [som_grid()], without checking the arguments.
#'
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"` (in full).
#' @param distance `"euclidean"`, `"manhattan"`, `"maximum"` or `"letremy"`
#'   (in full).
#' @param wrap the edges that are glued (in full, see [som_grid()]).
#' @returns An object of class `"som_grid"`.
#' @noRd
grid_layout <- function(xdim, ydim, topology, distance = "euclidean",
                        wrap = "none") {
  shape <- grid_shape(xdim, ydim, wrap)
  xdim <- shape$xdim
  ydim <- shape$ydim
  pts <- lattice_positions(xdim, ydim, topology)
  grid <- new_som_grid(pts, xdim, ydim, topology, 0, distance, shape$wrap)
  if (topology == "rectangular") {
    ## the sides are halved in the directions in which the grid wraps
    sides <- c(xdim, ydim) / ifelse(wrap_directions(grid), 2, 1)
    grid$diam <- switch(distance,
      euclidean = sqrt(sum(sides^2)),
      manhattan = sum(sides),
      maximum = ,
      letremy = max(sides)
    )
  } else if (is_wrapped(grid)) {
    grid$diam <- max(grid$dist)
  } else {
    grid$diam <- grid$dist[1, grid$size]
  }
  grid
}

#' Positions of the units of a grid
#'
#' @param xdim,ydim the dimensions of the grid, after `grid_shape()`.
#' @param topology `"rectangular"` or `"hexagonal"` (in full).
#' @returns A two-column matrix (`x`, `y`) of the positions of the units,
#'   row by row from the top left corner: the rows of a hexagonal grid are
#'   \eqn{\sqrt{3}/2}{sqrt(3)/2} apart, every second one shifted by half a
#'   unit to the right.
#' @noRd
lattice_positions <- function(xdim, ydim, topology) {
  x <- seq(from = 1, by = 1, length.out = xdim)
  if (topology == "hexagonal" && ydim > 1) {
    y <- rev(seq(from = 1, by = sqrt(3) / 2, length.out = ydim))
  } else {
    y <- rev(seq(from = 1, by = 1, length.out = ydim))
  }
  pts <- as.matrix(expand.grid(x = x, y = y))
  if (topology == "hexagonal" && ydim > 1) {
    pts[, 1] <- pts[, 1] + rep(c(0, 0.5), each = xdim, length.out = nrow(pts))
  }
  pts
}

#' Create a prior structure from its components
#'
#' Low-level constructor of the grids: `som_grid()` checks the arguments.
#'
#' @param pts the positions of the units, a two-column matrix.
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param diam the size of the grid.
#' @param distance the distance between the units.
#' @param wrap the directions in which the grid wraps (see [som_grid()]).
#' @returns An object of class `"som_grid"`.
#' @noRd
new_som_grid <- function(pts, xdim, ydim, topology, diam,
                         distance = "euclidean", wrap = "none") {
  grid <- structure(
    list(
      pts = pts, xdim = xdim, ydim = ydim, topology = topology,
      distance = distance, wrap = wrap, size = xdim * ydim,
      diam = diam
    ),
    class = "som_grid"
  )
  grid$dist <- unit_distances(grid)
  grid
}

#' Distances between the units of a prior structure
#'
#' @param grid a prior structure, whose `distance` gives the distance (see
#'   [som_grid()]).
#' @returns The square matrix of the distances between the units.
#' @noRd
unit_distances <- function(grid) {
  if (grid$topology == "hexagonal" && grid$distance == "manhattan") {
    lattice_steps(grid)
  } else if (is_wrapped(grid)) {
    wrapped_distances(grid)
  } else if (grid$distance == "letremy") {
    distances <- as.matrix(stats::dist(grid$pts, method = "maximum"))
    euclidean <- as.matrix(stats::dist(grid$pts))
    distances[abs(euclidean - 1) < 1e-8] <- 0.5
    distances
  } else {
    as.matrix(stats::dist(grid$pts, method = grid$distance), diag = 0)
  }
}

#' Directions in which a prior structure wraps
#'
#' @param grid a prior structure. Grids made before the cylinders and the
#'   tori have no `wrap` component: they do not wrap.
#' @returns A logical vector, whether the grid wraps horizontally and
#'   vertically (see [som_grid()]).
#' @noRd
wrap_directions <- function(grid) {
  wrap <- if (is.null(grid$wrap)) "none" else grid$wrap
  c(
    horizontal = wrap %in% c("horizontal", "both"),
    vertical = wrap %in% c("vertical", "both")
  )
}

#' Whether a prior structure wraps
#'
#' @param grid a prior structure.
#' @returns `TRUE` for a ring, a cylinder or a torus, `FALSE` otherwise.
#' @noRd
is_wrapped <- function(grid) {
  any(wrap_directions(grid))
}

#' Translations of the copies of a grid that wraps
#'
#' A cylinder or a torus is drawn as a sheet. Its copies are translated by
#' a period along the directions in which it wraps: they tile the plane (a
#' band for a cylinder), so that the distance between two units is the
#' smallest distance between the first one and a copy of the second one.
#'
#' @param grid a prior structure.
#' @returns A two-column matrix of translations, the null translation
#'   alone for a grid that does not wrap.
#' @noRd
grid_shifts <- function(grid) {
  directions <- wrap_directions(grid)
  if (!any(directions)) {
    return(matrix(0, 1, 2))
  }
  height <- if (grid$topology == "hexagonal" && grid$ydim > 1) {
    sqrt(3) / 2
  } else {
    1
  }
  shift_x <- if (directions[1]) c(-1, 0, 1) * grid$xdim else 0
  shift_y <- if (directions[2]) c(-1, 0, 1) * grid$ydim * height else 0
  unname(as.matrix(expand.grid(shift_x, shift_y)))
}

#' Distances between the units of a grid that wraps
#'
#' @param grid a cylinder or a torus, without the Manhattan distance of a
#'   hexagonal grid (the numbers of steps, see `lattice_steps()`).
#' @returns The square matrix of the distances between the units, the
#'   smallest distances between a unit and the copies of the other one (see
#'   `grid_shifts()`); Letrémy's distance puts the direct neighbours at 1/2.
#' @noRd
wrapped_distances <- function(grid) {
  shifts <- grid_shifts(grid)
  ## the translations combine those of each coordinate, and the distances
  ## increase with the difference of each coordinate (so do their values in
  ## floating point, whose operations are monotone): the smallest distance
  ## over the copies is that of the smallest differences, found among the
  ## distinct coordinates
  nearest <- function(coordinate, shift) {
    values <- unique(coordinate)
    differences <- NULL
    for (s in unique(shift)) {
      d <- abs(outer(values, values + s, "-"))
      differences <- if (is.null(differences)) d else pmin(differences, d)
    }
    index <- match(coordinate, values)
    differences[index, index]
  }
  dx <- nearest(grid$pts[, 1], shifts[, 1])
  dy <- nearest(grid$pts[, 2], shifts[, 2])
  wrapped <- function(method) {
    distances <- switch(method,
      euclidean = sqrt(dx^2 + dy^2),
      manhattan = dx + dy,
      maximum = pmax(dx, dy)
    )
    unname(pmin(distances, t(distances)))
  }
  if (grid$distance == "letremy") {
    distances <- wrapped("maximum")
    distances[abs(wrapped("euclidean") - 1) < 1e-8] <- 0.5
  } else {
    distances <- wrapped(grid$distance)
  }
  names <- as.character(seq_len(grid$size))
  dimnames(distances) <- list(names, names)
  distances
}

#' Name of a distance between the units
#'
#' @param distance the distance of a prior structure (see [som_grid()]).
#' @returns A character string, such as `"maximum distance"`.
#' @noRd
distance_name <- function(distance) {
  switch(distance,
    euclidean = "Euclidean distance",
    manhattan = "Manhattan distance",
    maximum = "maximum distance",
    letremy = "Letr\u00e9my's distance"
  )
}

#' @rdname som_grid
#' @export
summary.som_grid <- function(object, ...) {
  object
}

#' @rdname som_grid
#' @export
format.som_grid <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text("Prior structure for a self-organising map:
                       {grid_description(x)}.")
  })
}

#' @rdname som_grid
#' @export
print.som_grid <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe a prior structure in a few words
#'
#' @param somgrid the prior structure.
#' @returns A character string, such as `"hexagonal grid of 4 x 3 units,
#'   diameter 3.464"` or `"rectangular grid of 10 x 6 units, wrapped
#'   horizontally into a cylinder, diameter 7.81"`.
#' @noRd
grid_description <- function(somgrid) {
  if (is_sphere(somgrid)) {
    return(paste0(
      "geodesic sphere of ", somgrid$size, " units (",
      somgrid$subdivisions, " subdivision",
      if (somgrid$subdivisions > 1) "s", "), diameter ",
      format(somgrid$diam, digits = 4)
    ))
  }
  distance <- if (identical(somgrid$distance, "euclidean")) {
    ""
  } else {
    paste0(" (", distance_name(somgrid$distance), ")")
  }
  wrap <- switch(wrap_shape(somgrid),
    sheet = "",
    torus = ", wrapped into a torus",
    ring = ", wrapped into a ring",
    paste0(", wrapped ", wrap_shape_direction(somgrid), " into a cylinder")
  )
  paste0(
    somgrid$topology, " grid of ", somgrid$xdim, " x ", somgrid$ydim,
    " units", distance, wrap, shift_description(somgrid$shift),
    ", diameter ", format(somgrid$diam, digits = 4)
  )
}

#' Describe the shift of a prior structure
#'
#' @param shift the component `shift` of a prior structure (see
#'   [with_shift()]).
#' @returns `""` without shift, otherwise a string such as `", shifted by 2
#'   columns and 1 row"`.
#' @noRd
shift_description <- function(shift) {
  if (is.null(shift)) {
    return("")
  }
  parts <- c(
    if (shift[1] != 0) {
      paste(shift[1], if (shift[1] == 1) "column" else "columns")
    },
    if (shift[2] != 0) paste(shift[2], if (shift[2] == 1) "row" else "rows")
  )
  paste0(", shifted by ", paste(parts, collapse = " and "))
}

#' Shape of a prior structure
#'
#' @param grid a prior structure.
#' @returns `"sheet"`, `"ring"` (a single row that wraps), `"cylinder"`,
#'   `"torus"` or `"sphere"`.
#' @noRd
wrap_shape <- function(grid) {
  if (is_sphere(grid)) {
    return("sphere")
  }
  directions <- wrap_directions(grid)
  if (all(directions)) {
    "torus"
  } else if (!any(directions)) {
    "sheet"
  } else if (grid$ydim == 1) {
    "ring"
  } else {
    "cylinder"
  }
}

#' Direction in which a cylinder wraps
#'
#' @param grid a cylinder.
#' @returns `"horizontally"` or `"vertically"`.
#' @noRd
wrap_shape_direction <- function(grid) {
  if (wrap_directions(grid)[["horizontal"]]) "horizontally" else "vertically"
}
