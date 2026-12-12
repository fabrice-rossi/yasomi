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
#' The size of the grid, `diam`, sets the default radii of the training.
#' For a rectangular grid, it is the distance between the corners of the
#' rectangle covered by the cells of the units:
#' \eqn{\sqrt{xdim^2 + ydim^2}}{sqrt(xdim^2 + ydim^2)} with the Euclidean
#' distance, \eqn{xdim + ydim} with the Manhattan distance and
#' \eqn{\max(xdim, ydim)}{max(xdim, ydim)} with the maximum distance and
#' Letrémy's. For a
#' hexagonal grid, it is the distance between the first and the last unit.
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
#' @param x,object an object of class `"som_grid"`.
#' @param ... not used.
#' @returns `som_grid()` returns an object of class `"som_grid"`, a list with
#'   components
#'
#'   - `pts`: a two-column matrix of the positions of the units;
#'   - `xdim`, `ydim`, `topology`, `distance`: as in the arguments;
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
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
#' @export
som_grid <- function(xdim, ydim, topology = c("rectangular", "hexagonal"),
                     distance = c(
                       "euclidean", "manhattan", "maximum", "letremy"
                     )) {
  check_count(xdim)
  check_count(ydim)
  topology <- match.arg(topology)
  distance <- match.arg(distance)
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
  grid_layout(xdim, ydim, topology, distance)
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
#' @returns An object of class `"som_grid"`.
#' @noRd
grid_layout <- function(xdim, ydim, topology, distance = "euclidean") {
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
  grid <- new_som_grid(pts, xdim, ydim, topology, 0, distance)
  if (topology == "rectangular") {
    grid$diam <- switch(distance,
      euclidean = sqrt(xdim^2 + ydim^2),
      manhattan = xdim + ydim,
      maximum = ,
      letremy = max(xdim, ydim)
    )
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
#' @returns An object of class `"som_grid"`.
#' @noRd
new_som_grid <- function(pts, xdim, ydim, topology, diam,
                         distance = "euclidean") {
  grid <- structure(
    list(
      pts = pts, xdim = xdim, ydim = ydim, topology = topology,
      distance = distance, size = xdim * ydim, diam = diam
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
  } else if (grid$distance == "letremy") {
    distances <- as.matrix(stats::dist(grid$pts, method = "maximum"))
    euclidean <- as.matrix(stats::dist(grid$pts))
    distances[abs(euclidean - 1) < 1e-8] <- 0.5
    distances
  } else {
    as.matrix(stats::dist(grid$pts, method = grid$distance), diag = 0)
  }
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
    somgrid$topology, " grid of ", somgrid$xdim, " x ", somgrid$ydim,
    " units", distance, ", diameter ", format(somgrid$diam, digits = 4)
  )
}
