## Rotation of a ring, a cylinder or a torus in the displays on the grid of
## som_plotly() (#164): two buttons of the toolbar and
## inst/js/plotly-rotation.js, which moves the units of the map around the
## directions in which it wraps, as with_shift() does before the figure is
## built, every element of the figure following its unit.

#' Rotation of a map that wraps
#'
#' @param figure a plotly figure of a display on the grid, its link to
#'   other views added (see `with_link()`, whose button of the toolbar
#'   `plotly::config()` would replace those added here).
#' @param grid the grid of the map.
#' @returns The figure, unchanged unless the grid wraps (a ring, a cylinder
#'   or a torus, not a sphere); otherwise with the description of the grid
#'   in `layout$meta$rotation` (see `rotation_meta()`), two buttons of the
#'   toolbar, which turn the rotation mode on and off and take the map back
#'   to the shift of the figure, and the script of `rotation_script()`.
#' @noRd
with_rotation <- function(figure, grid) {
  if (is_sphere(grid) || !is_wrapped(grid)) {
    return(figure)
  }
  figure$x$layout$meta$rotation <- rotation_meta(grid)
  call <- function(action) {
    htmlwidgets::JS(sprintf(
      "function(gd) { if (gd.yasomiRotation) { gd.yasomiRotation.%s(); } }",
      action
    ))
  }
  figure$x$config$modeBarButtonsToAdd <- c(
    figure$x$config$modeBarButtonsToAdd, list(
      list(
        name = "Rotate the map",
        icon = htmlwidgets::JS("Plotly.Icons['3d_rotate']"),
        click = call("toggle")
      ),
      list(
        name = "Reset the rotation",
        icon = htmlwidgets::JS("Plotly.Icons.undo"),
        click = call("reset")
      )
    )
  )
  htmlwidgets::onRender(figure, rotation_script())
}

#' Description of a grid for its rotation in the page
#'
#' @param grid a grid that wraps.
#' @returns A list: `xdim` and `ydim`, `hexagonal`, whether the rows
#'   alternate, `wrap`, whether the grid wraps horizontally and vertically,
#'   `start`, the numbers of columns and rows of its shift (see
#'   [with_shift()]), and `x` and `y`, the positions of the units in the
#'   layout of [som_grid()] (see `lattice_positions()`), rounded: a shift
#'   moves each unit to one of them (see `shift_grid()`).
#' @noRd
rotation_meta <- function(grid) {
  lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  list(
    xdim = grid$xdim, ydim = grid$ydim,
    hexagonal = grid$topology == "hexagonal" && grid$ydim > 1,
    wrap = I(unname(wrap_directions(grid))),
    start = I(as.integer(grid$shift %||% c(0L, 0L))),
    x = I(round(unname(lattice[, 1]), 6)),
    y = I(round(unname(lattice[, 2]), 6))
  )
}

#' Script that rotates a map that wraps
#'
#' @returns The JavaScript function, a string, called by
#'   [htmlwidgets::onRender()] when the figure is drawn.
#' @noRd
rotation_script <- function() {
  file <- system.file("js", "plotly-rotation.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
