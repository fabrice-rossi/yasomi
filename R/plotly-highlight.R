## Highlight of a variable across the glyphs of the "prototypes" and "data"
## displays of som_plotly() (#131): a menu of the variables above the map,
## whose buttons carry what the highlight of each variable changes, and
## inst/js/plotly-highlight.js, which dims the glyphs, marks the vertices
## of the variable (lines and stars) or dims the bars of the others, writes
## its value in the tooltips and highlights it on their glyphs. The traces
## it changes are marked by `meta$highlight_role`.

#' Colour of a highlighted variable
#'
#' The vermilion of Okabe and Ito, which stands out from the black lines of
#' the glyphs for colour-blind readers too. `inst/js/plotly-tooltips.js`
#' highlights the variables on the glyphs of the tooltips in the same
#' colour.
#'
#' @returns A colour.
#' @noRd
highlight_colour <- function() {
  "#D55E00"
}

#' Highlight of a variable across the glyphs
#'
#' @param figure the figure of the glyphs (see `glyphs_plotly()`), whose
#'   traces of glyphs and of tooltips are marked by `meta$highlight_role`.
#' @param displays the displays of the glyphs (see `glyphs_plotly()`), one
#'   per glyph, of the same values.
#' @param grid the grid of the map.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns The figure with the menu of the variables above the map (`name
#'   = "yasomi-variables"`, the first button highlighting none), titled by
#'   an annotation, the trace of the vertices of the lines and the stars,
#'   the ranges of the axes fixed to those of the cells, and the script.
#'   The buttons give the coordinates of the vertices of each glyph, `x`
#'   and `y` being named by the glyphs (none for the bars).
#' @noRd
with_variable_highlight <- function(figure, displays, grid, tips) {
  display <- displays[[1]]
  names <- colnames(display$values)
  lines <- highlight_lines(display, tips, grid$size)
  vertices <- lapply(displays, highlight_vertices, grid)
  names(vertices) <- vapply(displays, `[[`, "", "glyph")
  vertices <- vertices[!vapply(vertices, is.null, logical(1))]
  coordinates <- function(axis, j) {
    if (length(vertices)) {
      lapply(vertices, function(glyph) I(glyph[[axis]][[j]]))
    }
  }
  buttons <- lapply(seq_along(names), function(j) {
    list(
      method = "skip", label = names[j],
      args = list(compact_list(list(
        variable = j, lines = if (!is.null(lines)) I(lines[[j]]),
        x = coordinates("x", j), y = coordinates("y", j)
      )))
    )
  })
  buttons <- c(
    list(list(method = "skip", label = "none", args = list(NULL))), buttons
  )
  layout <- figure$x$layout
  ## the ranges of the cells: plotly would widen them for the dots
  cells <- grid_cells(grid)
  layout$xaxis$range <- range(cells$x)
  layout$yaxis$range <- range(cells$y)
  layout <- fixed_ranges(layout)
  layout$updatemenus <- c(layout$updatemenus, list(list(
    name = "yasomi-variables", type = "dropdown", active = 0L,
    buttons = buttons, x = 0, xanchor = "left", y = 1, yanchor = "bottom",
    ## room for the annotation on its left
    pad = list(l = 64)
  )))
  ## the title of the menu, named as the menu: plotly-touch.js hides both
  layout$annotations <- c(layout$annotations, list(list(
    name = "yasomi-variables",
    text = "Highlight", xref = "paper", yref = "paper", x = 0, y = 1,
    xanchor = "left", yanchor = "bottom", yshift = 8, showarrow = FALSE
  )))
  figure$x$layout <- layout
  if (length(vertices)) {
    figure$x$data <- c(figure$x$data, list(
      vertex_trace(vertices[[1]]$segments, vertices[[1]]$units)
    ))
  }
  htmlwidgets::onRender(figure, highlight_script())
}

#' Values of a highlighted variable in the tooltips
#'
#' @param display the display of the glyphs (see `glyph_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param size the number of units.
#' @returns `NULL` when the tooltips have no `"value"` or when the display
#'   draws the counts of the levels of a factor, which the tooltips list
#'   already; otherwise a list with, for each variable, the HTML line of
#'   each unit: the value of its glyph, the mean and the range of its
#'   glyphs when it has several (its observations), an empty string when it
#'   has none.
#' @noRd
highlight_lines <- function(display, tips, size) {
  if (!("value" %in% tips$parts) || !is.null(display$counts)) {
    return(NULL)
  }
  values <- display$values
  names <- html_escape(colnames(values))
  rows <- split(
    seq_len(nrow(values)), factor(display$units, levels = seq_len(size))
  )
  lapply(seq_along(names), function(j) {
    vapply(rows, function(members) {
      x <- values[members, j]
      if (length(x) <= 1L) {
        return(if (length(x) == 0L) {
          ""
        } else {
          paste0("<b>", names[j], ": ", format_values(x), "</b>")
        })
      }
      x <- x[!is.na(x)]
      if (length(x) == 0L) {
        return(paste0("<b>", names[j], ": NA</b>"))
      }
      paste0(
        "<b>", names[j], ": mean ", format_values(mean(x)), "</b> (",
        format_values(min(x)), " to ", format_values(max(x)), ")"
      )
    }, character(1), USE.NAMES = FALSE)
  })
}

#' Vertices of a highlighted variable on the glyphs
#'
#' @param display the display of the glyphs (see `glyph_display()`).
#' @param grid the grid of the map.
#' @returns `NULL` for bars; otherwise a list: `segments`, whether each
#'   unit has at most one glyph, whose vertex is marked with the segment
#'   that leads to it from the centre of the star or from the bottom of the
#'   profile, and `x` and `y`, for each variable, the coordinates of these
#'   segments (separated by `NA`) or of the vertices alone (the
#'   observations of the units), rounded, and `units`, the unit of each
#'   segment or vertex, in the same order for every variable.
#' @noRd
highlight_vertices <- function(display, grid) {
  if (display$glyph == "bars") {
    return(NULL)
  }
  data <- display$data
  centres <- grid$pts[data$unit, , drop = FALSE]
  if (display$glyph == "stars") {
    base_x <- centres[, 1]
  } else {
    base_x <- data$x
    centres[, 2] <- centres[, 2] - glyph_half_height(grid$topology)
  }
  segments <- anyDuplicated(display$units) == 0L
  rows <- unname(split(seq_len(nrow(data)), data$variable))
  coordinates <- function(base, vertex) {
    lapply(rows, function(r) {
      if (segments) {
        round(as.vector(rbind(base[r], vertex[r], NA)), 4)
      } else {
        round(vertex[r], 4)
      }
    })
  }
  list(
    segments = segments, x = coordinates(base_x, data$x),
    y = coordinates(centres[, 2], data$y), units = data$unit[rows[[1]]]
  )
}

#' Trace of the vertices of a highlighted variable
#'
#' @param segments whether the vertices are marked with their segments.
#' @param units the unit of each segment or vertex.
#' @returns A trace without points, which the script fills: segments and
#'   dots at their ends, or lighter dots alone; `meta$unit_of` gives the
#'   unit of each of its points (see `with_rotation()`).
#' @noRd
vertex_trace <- function(segments, units) {
  colour <- highlight_colour()
  ## the many dots of the observations are lighter
  dots <- if (segments) {
    colour
  } else {
    sprintf("rgba(%s, 0.6)", paste(grDevices::col2rgb(colour), collapse = ", "))
  }
  size <- if (segments) 7 else 5
  compact_list(list(
    type = "scatter", mode = if (segments) "lines+markers" else "markers",
    x = list(), y = list(),
    line = if (segments) list(color = colour, width = 2),
    marker = list(color = dots, size = size),
    hoverinfo = "skip", showlegend = FALSE,
    ## the selections of units do not dim them
    unselected = list(marker = list(opacity = 1)),
    meta = list(
      highlight_role = "vertices", segments = segments, size = size,
      unit_of = I(if (segments) rep(units, each = 3L) else units)
    )
  ))
}

#' Script of the highlight of a variable
#'
#' @returns The JavaScript code of `inst/js/plotly-highlight.js`.
#' @noRd
highlight_script <- function() {
  file <- system.file("js", "plotly-highlight.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
