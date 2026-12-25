#' Shift a ring, a cylinder or a torus on its displays
#'
#' `with_shift()` moves the units of a prior structure that wraps (a ring, a
#' cylinder or a torus, see the argument `wrap` of [som_grid()]), or of the
#' map fitted on it, around the directions in which it wraps: the displays
#' draw the units at their new positions, so that the edges of the drawing
#' go elsewhere. The structure is cut open along these edges to be laid
#' flat. The map itself is unchanged: its units keep their numbers, their
#' prototypes and the distances between them, which the translations of a
#' torus preserve.
#'
#' Without `by`, the edges of the drawing of a fitted map go along the
#' highest ridges of its u-matrix: the cut between two columns, and the cut
#' between two rows, whose neighbouring units have the most distant
#' prototypes on average (the units on either side of a cut being direct
#' neighbours, as in [topographic_error()]). The clusters of units are thus
#' drawn whole, where a map laid out from the cut of [som_grid()] may split
#' a cluster between its edges. A hexagonal cylinder that wraps vertically
#' is cut between two rows among those that shift it by an even number of
#' rows (see `by`).
#'
#' @param x a prior structure that wraps, or a map fitted on one (see
#'   [fit()]).
#' @param by `NULL` (the default), to choose the shift from the prototypes of
#'   a fitted map (see Details), or the numbers of columns and rows by which
#'   the units move, to the right and upwards, from the layout of
#'   [som_grid()]: two whole numbers, the second one 0 for a grid that does
#'   not wrap vertically, the first one 0 for a grid that does not wrap
#'   horizontally. On a hexagonal grid, whose rows alternate, an odd number
#'   of rows moves the units half a column further to the right: a
#'   hexagonal cylinder that wraps vertically, but not horizontally, moves
#'   by an even number of rows.
#' @returns `x`, drawn with its units shifted: the component `pts` of the
#'   prior structure holds the shifted positions of the units, and its
#'   component `shift` the numbers of columns and rows, from 0 to the number
#'   of columns or rows minus 1 (`NULL` when the units are not shifted).
#' @family plotting data
#' @seealso [with_projection()], which turns a spherical map.
#' @examples
#' torus <- som_grid(6, 4, wrap = "both")
#' shifted <- with_shift(torus, c(2, 1))
#' shifted
#' # unit 1 moved two columns to the right and one row up, to the bottom row
#' shifted$pts[1, ]
#' X <- as.matrix(iris[1:4])
#' map <- fit(som_model(som_grid(12, 8, wrap = "both")), X)
#' # the edges of the drawing along the highest ridges of the u-matrix
#' with_shift(map)$model$grid$shift
#' @examplesIf rlang::is_installed("ggplot2")
#' ggplot2::autoplot(with_shift(map), type = "u_matrix")
#' @export
with_shift <- function(x, by = NULL) {
  grid <- data_layer_grid(x)
  directions <- wrap_directions(grid)
  if (is_sphere(grid) || !any(directions)) {
    # nolint next: object_usage_linter. Used in a cli message.
    shape <- if (is_sphere(grid)) "sphere" else "sheet"
    cli::cli_abort(
      c("Only rings, cylinders and tori can be shifted.",
        "x" = "{.arg x} is laid out on a {shape}.",
        "i" = if (shape == "sphere") {
          "Turn a sphere with {.fn with_projection}."
        } else {
          "Create a grid that wraps with the argument {.arg wrap} of
           {.fn som_grid}."
        }
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (is.null(by)) {
    if (!inherits(x, "som_fit")) {
      cli::cli_abort(
        c("The shift of a prior structure must be given.",
          "i" = "{.fn with_shift} chooses the shift of a fitted map from its
                 prototypes."
        )
      )
    }
    by <- ridge_shift(x)
  } else {
    check_shift(by, grid)
  }
  grid <- shift_grid(grid, by)
  if (inherits(x, "som_fit")) {
    x$model$grid <- grid
    return(x)
  }
  grid
}

#' Check the shift of a grid
#'
#' @param by the shift, see [with_shift()].
#' @param grid the prior structure, which wraps.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL`, invisibly: stops when `by` is not two whole numbers,
#'   shifts the units along a direction in which the grid does not wrap, or
#'   shifts a hexagonal cylinder that wraps vertically by an odd number of
#'   rows (see `even_row_shifts()`).
#' @noRd
check_shift <- function(by, grid, call = rlang::caller_env()) {
  directions <- wrap_directions(grid)
  valid <- is.numeric(by) && length(by) == 2L && all(is.finite(by)) &&
    all(by == round(by))
  if (!valid) {
    cli::cli_abort(
      c("{.arg by} must be two whole numbers, of columns and rows.",
        "x" = "{.arg by} is {.obj_type_friendly {by}}."
      ),
      call = call
    )
  }
  across <- by != 0 & !directions
  if (any(across)) {
    # nolint next: object_usage_linter. Used in a cli message.
    names <- c("columns", "rows")[across]
    cli::cli_abort(
      c("The units can only be shifted along the directions in which the
         grid wraps.",
        "x" = "{.arg by} shifts the {names}, along which the grid does not
               wrap."
      ),
      call = call
    )
  }
  if (even_row_shifts(grid) && by[2] %% 2 != 0) {
    # nolint next: object_usage_linter. Used in a cli message.
    rows <- by[2]
    cli::cli_abort(
      c("A hexagonal cylinder that wraps vertically is shifted by an even
         number of rows.",
        "x" = "{.arg by} shifts it by {rows} row{?s}.",
        "i" = "Its rows alternate: an odd number of rows would move the
               units by half a column, along which it does not wrap."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Whether a grid only shifts by an even number of rows
#'
#' @param grid a prior structure that wraps.
#' @returns `TRUE` for a hexagonal grid that wraps vertically but not
#'   horizontally: its rows alternate, and a shift by an odd number of rows
#'   would move the units by half a column, along a direction in which it
#'   does not wrap (see `shift_grid()`).
#' @noRd
even_row_shifts <- function(grid) {
  directions <- wrap_directions(grid)
  grid$topology == "hexagonal" && grid$ydim > 1 &&
    directions[["vertical"]] && !directions[["horizontal"]]
}

#' Shift the units of a grid
#'
#' Each unit moves to the position of the unit of the layout of `som_grid()`
#' (see `lattice_positions()`) that is `by[1]` columns to its right and
#' `by[2]` rows above it, around the directions in which the grid wraps: a
#' translation of the torus, half a column further to the right on a
#' hexagonal grid for an odd number of rows, so that the units keep their
#' neighbours.
#'
#' @param grid a prior structure that wraps.
#' @param by the numbers of columns and rows (whole numbers).
#' @returns The prior structure, with the positions `pts` of its units
#'   shifted and its component `shift` (`NULL` for no shift).
#' @noRd
shift_grid <- function(grid, by) {
  xdim <- grid$xdim
  ydim <- grid$ydim
  by <- c(by[1] %% xdim, by[2] %% ydim)
  index <- seq_len(grid$size) - 1L
  column <- index %% xdim
  row <- index %/% xdim
  moved <- shifted_columns(grid, column, row, by[2])
  target <- moved$row * xdim + (moved$column + by[1]) %% xdim + 1L
  grid$pts <- lattice_positions(xdim, ydim, grid$topology)[target, ]
  grid$shift <- NULL
  if (any(by != 0)) {
    grid$shift <- by
  }
  grid
}

#' Columns and rows of units moved by rows
#'
#' @param grid a prior structure.
#' @param column,row the columns and rows of units in the layout of
#'   `som_grid()`, from 0, rows from the top.
#' @param rows the number of rows by which the units move up.
#' @returns A list with the columns and rows of the units, moved up by
#'   `rows` rows (around the grid), and on a hexagonal grid, half a column
#'   to the right for an odd number of rows: in the next column when the
#'   row of the unit is shifted to the right and its new row is not.
#' @noRd
shifted_columns <- function(grid, column, row, rows) {
  new_row <- (row - rows) %% grid$ydim
  if (grid$topology == "hexagonal" && grid$ydim > 1) {
    offset <- (row %% 2) / 2
    new_offset <- (new_row %% 2) / 2
    column <- (column + offset + (rows %% 2) / 2 - new_offset) %% grid$xdim
  }
  list(column = column, row = new_row)
}

#' Shift of a map along the ridges of its u-matrix
#'
#' The cut between two rows is placed at the top of the drawing, the cut
#' between two columns at its left edge: the cuts crossed by the most
#' distant neighbouring prototypes on average. The cut between two columns
#' is chosen after the rows are shifted, which moves the columns of a
#' hexagonal grid. Two neighbouring units are on either side of the cut
#' between two columns when their columns follow each other (around the
#' grid); the same for the rows. Ties go to the first cut.
#'
#' @param map a map fitted on a prior structure that wraps.
#' @returns The numbers of columns and rows of the shift (see
#'   [with_shift()]).
#' @noRd
ridge_shift <- function(map) {
  grid <- map$model$grid
  directions <- wrap_directions(grid)
  pairs <- neighbour_pairs(grid)
  lengths <- dist_entries(all_prototype_distances(map), pairs)
  index <- seq_len(grid$size) - 1L
  column <- index %% grid$xdim
  row <- index %/% grid$xdim
  ## the cut crossed by each pair, from 0 (after the first column or row),
  ## NA when the pair crosses none
  crossed <- function(position, period) {
    first <- position[pairs[, 1]]
    second <- position[pairs[, 2]]
    ifelse((second - first) %% period == 1, first,
      ifelse((first - second) %% period == 1, second, NA)
    )
  }
  best_cut <- function(cut, candidates) {
    means <- vapply(candidates, function(k) {
      mean(lengths[which(cut == k)])
    }, double(1))
    candidates[which.max(means)]
  }
  rows <- 0
  if (directions[["vertical"]]) {
    ## the row below the cut moves to the top; the cuts after an odd row
    ## (from 0) only when the shift must be an even number of rows
    candidates <- seq_len(grid$ydim) - 1L
    if (even_row_shifts(grid)) {
      candidates <- candidates[candidates %% 2L == 1L]
    }
    rows <- (best_cut(crossed(row, grid$ydim), candidates) + 1L) %% grid$ydim
  }
  columns <- 0
  if (directions[["horizontal"]]) {
    moved <- shifted_columns(grid, column, row, rows)$column
    ## the column right of the cut moves to the left edge
    cut <- best_cut(crossed(moved, grid$xdim), seq_len(grid$xdim) - 1L)
    columns <- -(cut + 1L) %% grid$xdim
  }
  c(columns, rows)
}
