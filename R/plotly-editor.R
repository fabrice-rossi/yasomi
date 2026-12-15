## Editor of the groups of the units in the interactive displays on the
## grid, added by som_plotly(edit_groups = TRUE): the traces that draw the
## groups and carry the state of the editor, and the script of its panel
## (plotly-editor.js, in inst/js).

#' Colours of the groups of the editor
#'
#' @returns The colours given in turn to the groups of the editor (the ten
#'   colours of Tableau 10), unless they are coloured otherwise.
#' @noRd
editor_palette <- function() {
  c(
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948",
    "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"
  )
}

#' Traces of the editor of the groups
#'
#' @param grid the prior structure of the map.
#' @param groups `NULL` or the group of each unit, the groups the editor
#'   starts from (`NA` for a unit of no group).
#' @param colours `NULL` or the colours of the groups present, in the order
#'   of `group_labels()`, by default those of `editor_palette()`.
#' @param insert whether the tooltips give the group of their unit.
#' @returns A list of three plotly traces: the borders between the groups
#'   (and between a group and the units of no group), with every side
#'   between neighbouring units in `meta`; markers of the colours of the
#'   groups at the units, which a selection leaves as they are; and rings
#'   around the units, shown around the units selected only, which carry
#'   the groups the editor starts from in `meta` (`labels`, the group of
#'   each unit, `groups`, their names, `colours`, `palette` and `insert`).
#' @noRd
group_editor_traces <- function(grid, groups, colours, insert) {
  size <- grid$size
  labels <- rep(NA_character_, size)
  names <- character()
  if (!is.null(groups)) {
    labels <- format_values(groups)
    names <- group_labels(groups)
  }
  palette <- editor_palette()
  colours <- colours %||% rep_len(palette, length(names))
  ## the sides between units of different groups, a unit of no group
  ## included
  sides <- grid_borders(grid, seq_len(size))
  from <- labels[sides$from]
  to <- labels[sides$to]
  shown <- ifelse(is.na(from) | is.na(to), xor(is.na(from), is.na(to)),
    from != to
  )
  borders <- list(
    type = "scatter", mode = "lines",
    x = I(as.vector(rbind(sides$x, sides$xend, NA)[, shown])),
    y = I(as.vector(rbind(sides$y, sides$yend, NA)[, shown])),
    line = list(color = "#000000", width = 3), hoverinfo = "skip",
    showlegend = FALSE,
    meta = list(
      editor = "borders", from = I(sides$from), to = I(sides$to),
      x = I(sides$x), y = I(sides$y), xend = I(sides$xend),
      yend = I(sides$yend)
    )
  )
  none <- "rgba(0, 0, 0, 0)"
  colour <- colours[match(labels, names)]
  x <- unname(grid$pts[, 1])
  y <- unname(grid$pts[, 2])
  markers <- list(
    type = "scatter", mode = "markers", x = x, y = y,
    marker = list(
      size = 10, color = I(ifelse(is.na(colour), none, colour)),
      line = list(
        width = 1.5, color = I(ifelse(is.na(colour), none, "#FFFFFF"))
      )
    ),
    selected = list(marker = list(opacity = 1)),
    unselected = list(marker = list(opacity = 1)),
    hoverinfo = "skip", showlegend = FALSE, meta = list(editor = "groups")
  )
  units <- list(
    type = "scatter", mode = "markers", x = x, y = y,
    marker = list(
      symbol = "circle-open", size = 20, color = "#000000", opacity = 0,
      line = list(width = 2)
    ),
    selected = list(marker = list(opacity = 1)),
    unselected = list(marker = list(opacity = 0)),
    hoverinfo = "skip", showlegend = FALSE,
    meta = list(
      editor = "units", labels = I(labels), groups = I(names),
      colours = I(colours), palette = I(palette), insert = insert
    )
  )
  list(borders, markers, units)
}

#' Attach the editor of the groups to a figure
#'
#' @param figure a plotly figure on the grid with the traces of
#'   `group_editor_traces()`.
#' @returns The figure, with a left margin for the panel of the editor,
#'   the box selection as the action of a drag, and the script of
#'   `editor_script()`.
#' @noRd
with_group_editor <- function(figure) {
  layout <- figure$x$layout
  layout$margin <- utils::modifyList(layout$margin %||% list(), list(l = 200))
  layout$dragmode <- "select"
  figure$x$layout <- layout
  htmlwidgets::onRender(figure, editor_script())
}

#' Script of the editor of the groups
#'
#' @returns The JavaScript function, attached by [htmlwidgets::onRender()],
#'   that draws the panel of the editor of the groups and applies its
#'   changes to the figure.
#' @noRd
editor_script <- function() {
  file <- system.file("js", "plotly-editor.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
