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
#' only), from his SAS programs (Letrémy, 2005) and SOMbrero, is the maximum
#' distance, except between direct neighbours (in the same row or column),
#' at distance 1/2: with the zero-one kernel, the radius 1/2 selects a unit
#' and its four direct neighbours, between the unit alone (radius 0) and
#' the square of its eight neighbours (radius 1). Meant for the zero-one
#' kernel and Letrémy's annealing (`decrease = "letremy"` in [som_model()]),
#' it is not a metric: two steps along a row are at distance 2, not 1. The
#' neighbourhood kernels of the training (see [som_model()]),
#' the topographic error and the other measures based on the distances of
#' the grid use these distances; the displays and the measures based on the
#' direct neighbours of the units (u-matrix, connectivity, topographic
#' function, contiguous super-clusters) use the positions of the units.
#'
#' With `toroidal = TRUE`, the grid is a torus: its opposite edges are
#' glued, so that the last unit of each row is a direct neighbour of the
#' first one, and the last row a neighbour of the first row; a grid with a
#' single row is a ring. Every unit then has the same neighbourhood: the
#' units on the edges of the map are not pulled towards its inside, as the
#' units on the edges of a sheet are. The distance between two units is the
#' shortest distance between the first one and the copies of the second one
#' translated by the periods of the torus, `xdim` horizontally and the
#' height of the `ydim` rows vertically, with any of the distances above.
#' Each side of a rectangular torus has a single unit or at least three
#' units (so that the neighbours across the edges of the map are not direct
#' neighbours too); a hexagonal torus has a single row or an even number of
#' rows, at least four (its rows are shifted alternately). A torus is drawn
#' as the sheet obtained by cutting it along the edges of the map: what lies
#' between neighbours across these edges (borders between super-clusters,
#' connections, values of the full u-matrix) is drawn on the edges, next to
#' each of the two units (see [grid_edges()] and [u_matrix()]). The PCA
#' initialisation lays a torus on a flat torus in the space of the data
#' (see [som_init_pca()]).
#'
#' The size of the grid, `diam`, sets the default radii of the training.
#' For a rectangular grid, it is the distance between the corners of the
#' rectangle covered by the cells of the units:
#' \eqn{\sqrt{xdim^2 + ydim^2}}{sqrt(xdim^2 + ydim^2)} with the Euclidean
#' distance, \eqn{xdim + ydim} with the Manhattan distance and
#' \eqn{\max(xdim, ydim)}{max(xdim, ydim)} with the maximum distance and
#' Letrémy's. For a
#' hexagonal grid, it is the distance between the first and the last unit.
#' The size of a rectangular torus is half the size of the sheet, the
#' largest distance between two points of the continuous torus; that of a
#' hexagonal torus is the largest distance between two of its units.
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
#' @param toroidal whether the grid is a torus, whose opposite edges are
#'   glued (default `FALSE`); see Details.
#' @param x,object an object of class `"som_grid"`.
#' @param ... not used.
#' @returns `som_grid()` returns an object of class `"som_grid"`, a list with
#'   components
#'
#'   - `pts`: a two-column matrix of the positions of the units;
#'   - `xdim`, `ydim`, `topology`, `distance`, `toroidal`: as in the
#'     arguments;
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
#' torus <- som_grid(10, 7, toroidal = TRUE)
#' torus
#' torus$dist[1, c(2, 10, 11, 61)]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
#' @export
som_grid <- function(xdim, ydim, topology = c("rectangular", "hexagonal"),
                     distance = c(
                       "euclidean", "manhattan", "maximum", "letremy"
                     ),
                     toroidal = FALSE) {
  check_count(xdim)
  check_count(ydim)
  topology <- match.arg(topology)
  distance <- match.arg(distance)
  check_flag(toroidal)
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
  if (toroidal) {
    check_torus(xdim, ydim, topology)
  }
  grid_layout(xdim, ydim, topology, distance, toroidal)
}

#' Check the dimensions of a torus
#'
#' The neighbours of a unit across the wrap of a torus must not also be its
#' direct neighbours: each side of a rectangular torus has a single unit or
#' at least three. The rows of a hexagonal grid are shifted alternately, so
#' that a hexagonal torus has a single row or an even number of rows, at
#' least four. A single column is laid out as a single row (see
#' `grid_layout()`).
#'
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_torus <- function(xdim, ydim, topology, call = rlang::caller_env()) {
  sides <- if (xdim == 1) c(ydim, 1) else c(xdim, ydim)
  rows_ok <- if (topology == "rectangular") {
    sides[2] == 1 || sides[2] >= 3
  } else {
    sides[2] == 1 || (sides[2] >= 4 && sides[2] %% 2 == 0)
  }
  if (sides[1] == 2 || !rows_ok) {
    needs <- if (topology == "rectangular") { # nolint: object_usage_linter.
      "Each side of a rectangular torus has one unit or at least three."
    } else {
      "A hexagonal torus has one unit or at least three units per row, and
       one row or an even number of rows, at least four."
    }
    cli::cli_abort(
      c("The grid cannot be a torus.",
        "x" = "The grid has {xdim} unit{?s} per row and {ydim} row{?s}.",
        "i" = needs
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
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
#' section "Scaling" of [som_model()]), with their missing values replaced
#' by the means of their variables; a classical multidimensional scaling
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
#' The size of the grid remains a choice: [som_tune()] and [glance()]
#' compare the quality of maps of different sizes (see
#' `vignette("quality", package = "yasomi")`).
#'
#' @param data the data: a numeric matrix or data frame, a `"dist"` object
#'   or a kernel matrix (see [fit()]).
#' @param units the approximate number of units of the grid, by default
#'   \eqn{5\sqrt{n}}{5 sqrt(n)} rounded up for \eqn{n} observations.
#' @param topology,distance the topology of the grid and the distance
#'   between its units (see [som_grid()]).
#' @param scaling the scaling of vector data, as in [som_model()]:
#'   `"none"` (default), `"centre"` or `"unit_variance"`.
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
#' @export
suggest_grid <- function(data, units = NULL,
                         topology = c("rectangular", "hexagonal"),
                         distance = c(
                           "euclidean", "manhattan", "maximum", "letremy"
                         ),
                         scaling = c("none", "centre", "unit_variance"),
                         weights = NULL) {
  topology <- match.arg(topology)
  distance <- match.arg(distance)
  scaling <- rlang::arg_match(scaling)
  data <- prepare_data(data, missing = TRUE, multiple = TRUE)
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
    data <- apply_scaling(data, data_scaling(data, weights, scaling))
  }
  sdev <- c(principal_sdev(data, weights), 0, 0)
  ratio <- if (sdev[1] == 0) 1 else sdev[1] / sdev[2]
  height <- if (topology == "hexagonal") sqrt(3) / 2 else 1
  ydim <- min(units, max(1, round(sqrt(units / (ratio * height)))))
  xdim <- max(1, round(units / ydim))
  som_grid(xdim, ydim, topology = topology, distance = distance)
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
#' @param toroidal whether the grid is a torus.
#' @returns An object of class `"som_grid"`.
#' @noRd
grid_layout <- function(xdim, ydim, topology, distance = "euclidean",
                        toroidal = FALSE) {
  if (xdim == 1) {
    tmp <- xdim
    xdim <- ydim
    ydim <- tmp
  }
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
  grid <- new_som_grid(pts, xdim, ydim, topology, 0, distance, toroidal)
  if (topology == "rectangular") {
    grid$diam <- switch(distance,
      euclidean = sqrt(xdim^2 + ydim^2),
      manhattan = xdim + ydim,
      maximum = ,
      letremy = max(xdim, ydim)
    )
    if (toroidal) {
      grid$diam <- grid$diam / 2
    }
  } else if (toroidal) {
    grid$diam <- max(grid$dist)
  } else {
    grid$diam <- grid$dist[1, grid$size]
  }
  grid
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
#' @param toroidal whether the grid is a torus.
#' @returns An object of class `"som_grid"`.
#' @noRd
new_som_grid <- function(pts, xdim, ydim, topology, diam,
                         distance = "euclidean", toroidal = FALSE) {
  grid <- structure(
    list(
      pts = pts, xdim = xdim, ydim = ydim, topology = topology,
      distance = distance, toroidal = toroidal, size = xdim * ydim,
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
  } else if (isTRUE(grid$toroidal)) {
    torus_distances(grid)
  } else if (grid$distance == "letremy") {
    distances <- as.matrix(stats::dist(grid$pts, method = "maximum"))
    euclidean <- as.matrix(stats::dist(grid$pts))
    distances[abs(euclidean - 1) < 1e-8] <- 0.5
    distances
  } else {
    as.matrix(stats::dist(grid$pts, method = grid$distance), diag = 0)
  }
}

#' Translations of the copies of a torus
#'
#' A torus is drawn as a sheet; its copies, translated by a period along
#' its rows and (with several rows) along its columns, tile the plane, so
#' that the distance between two units is the smallest distance between
#' the first one and a copy of the second one.
#'
#' @param grid a prior structure.
#' @returns A two-column matrix of translations, the null translation
#'   alone for a grid that is not a torus.
#' @noRd
grid_shifts <- function(grid) {
  if (!isTRUE(grid$toroidal)) {
    return(matrix(0, 1, 2))
  }
  height <- if (grid$topology == "hexagonal" && grid$ydim > 1) {
    sqrt(3) / 2
  } else {
    1
  }
  ## a single row or column does not wrap across its width
  shift_x <- if (grid$xdim > 1) c(-1, 0, 1) * grid$xdim else 0
  shift_y <- if (grid$ydim > 1) c(-1, 0, 1) * grid$ydim * height else 0
  unname(as.matrix(expand.grid(shift_x, shift_y)))
}

#' Distances between the units of a torus
#'
#' @param grid a toroidal prior structure, without the Manhattan distance of
#'   a hexagonal grid (the numbers of steps, see `lattice_steps()`).
#' @returns The square matrix of the distances between the units, the
#'   smallest distances between a unit and the copies of the other one (see
#'   `grid_shifts()`); Letrémy's distance puts the direct neighbours at 1/2.
#' @noRd
torus_distances <- function(grid) {
  shifts <- grid_shifts(grid)
  wrapped <- function(method) {
    distances <- NULL
    for (k in seq_len(nrow(shifts))) {
      dx <- abs(outer(grid$pts[, 1], grid$pts[, 1] + shifts[k, 1], "-"))
      dy <- abs(outer(grid$pts[, 2], grid$pts[, 2] + shifts[k, 2], "-"))
      d <- switch(method,
        euclidean = sqrt(dx^2 + dy^2),
        manhattan = dx + dy,
        maximum = pmax(dx, dy)
      )
      distances <- if (is.null(distances)) d else pmin(distances, d)
    }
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
#'   diameter 3.464"`.
#' @noRd
grid_description <- function(somgrid) {
  distance <- if (identical(somgrid$distance, "euclidean")) {
    ""
  } else {
    paste0(" (", distance_name(somgrid$distance), ")")
  }
  paste0(
    if (isTRUE(somgrid$toroidal)) "toroidal ",
    somgrid$topology, " grid of ", somgrid$xdim, " x ", somgrid$ydim,
    " units", distance, ", diameter ", format(somgrid$diam, digits = 4)
  )
}
