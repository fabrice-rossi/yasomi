## Editor of the groups of the units in the figures of ggiraph on the grid,
## added by som_girafe(edit_groups = TRUE) (#148): the layers that draw the
## groups, under the units, and the script of its panel (girafe-editor.js,
## which includes editor-core.js, shared with the editor of som_plotly(), in
## inst/js).

#' Check the argument `edit_groups` of `som_girafe()`
#'
#' @param edit_groups whether to add the editor of the groups.
#' @param ggplot whether `som_girafe()` returns the ggplot object.
#' @param call the environment of the call, for the error messages.
#' @returns Nothing; an error when the editor is asked for with `ggplot =
#'   TRUE`, which draws no figure.
#' @noRd
check_girafe_editor <- function(edit_groups, ggplot, call) {
  check_flag(edit_groups, arg = "edit_groups", call = call)
  if (edit_groups && ggplot) {
    cli::cli_abort(
      c("{.arg edit_groups} needs the figure of ggiraph.",
        "x" = "The editor is a script of the figure, which
               {.code ggplot = TRUE} does not draw.",
        "i" = "Draw the figure with {.code ggplot = FALSE}."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  invisible()
}

#' Layers and data of the editor of the groups of `som_girafe()`
#'
#' @param grid the prior structure of the map.
#' @param groups `NULL` or the group of each unit, the groups the editor
#'   starts from (`NA` for a unit of no group).
#' @param outline `NULL` or the outline of a map drawn without its cells, to
#'   which the borders are clipped (see `with_borders()`).
#' @param insert whether the tooltips give the group of their unit.
#' @returns A list with `layers`, three layers of ggiraph, hidden until the
#'   script draws them: every side between neighbouring units (attribute
#'   `yasomi_side`, the index of the side), a marker of the colour of the
#'   group at each unit (`yasomi_unit`) and a ring around each unit, shown
#'   when it is selected (`yasomi_ring`); and `data`, the data of the
#'   script: `from` and `to`, the units of each side, and the groups the
#'   editor starts from, as the editor of `som_plotly()` (see
#'   `group_editor_traces()`): `labels`, the group of each unit, `groups`,
#'   their names, `colours`, `palette` and `insert`.
#' @noRd
girafe_editor <- function(grid, groups, outline, insert) {
  size <- grid$size
  labels <- rep(NA_character_, size)
  names <- character()
  if (!is.null(groups)) {
    labels <- format_values(groups)
    names <- group_labels(groups)
  }
  ## the sides between units of different groups, a unit of no group
  ## included, as the borders of autoplot()
  sides <- grid_borders(grid, seq_len(size))
  if (!is.null(outline)) {
    sides <- clip_segments(sides, outline)
  }
  sides$.side <- seq_len(nrow(sides))
  units <- data.frame(
    x = unname(grid$pts[, 1]), y = unname(grid$pts[, 2]),
    .unit = seq_len(size)
  )
  layers <- list(
    ggiraph::geom_segment_interactive(
      ggplot2::aes(.data$x, .data$y,
        xend = .data$xend, yend = .data$yend, yasomi_side = .data$.side
      ),
      data = sides, inherit.aes = FALSE, colour = "#000000", alpha = 0,
      linewidth = 1, lineend = "round",
      extra_interactive_params = "yasomi_side"
    ),
    ggiraph::geom_point_interactive(
      ggplot2::aes(.data$x, .data$y, yasomi_unit = .data$.unit),
      data = units, inherit.aes = FALSE, shape = 21, size = 2.5,
      colour = "#FFFFFF", fill = "#FFFFFF", alpha = 0,
      extra_interactive_params = "yasomi_unit"
    ),
    ggiraph::geom_point_interactive(
      ggplot2::aes(.data$x, .data$y, yasomi_ring = .data$.unit),
      data = units, inherit.aes = FALSE, shape = 1, size = 7,
      colour = "#000000", alpha = 0,
      extra_interactive_params = "yasomi_ring"
    )
  )
  palette <- editor_palette()
  data <- list(
    from = I(sides$from), to = I(sides$to), labels = I(labels),
    groups = I(names), colours = I(rep_len(palette, length(names))),
    palette = I(palette), insert = insert
  )
  list(layers = layers, data = data)
}

#' Attach the editor of the groups to a figure of ggiraph
#'
#' @param figure a figure of ggiraph drawn with the layers of
#'   `girafe_editor()`.
#' @param editor `NULL` or the data of `girafe_editor()`.
#' @returns The figure, with the script of `girafe_editor_script()` when
#'   `editor` is given.
#' @noRd
with_girafe_editor <- function(figure, editor) {
  if (is.null(editor)) {
    return(figure)
  }
  htmlwidgets::onRender(figure, girafe_editor_script(), data = editor)
}

#' Script of the editor of the groups of `som_girafe()`
#'
#' @returns The JavaScript function, attached by [htmlwidgets::onRender()],
#'   that draws the panel of the editor of the groups and applies its
#'   changes to the figure.
#' @noRd
girafe_editor_script <- function() {
  read_script("girafe-editor.js")
}
