## The gradient fields of som_plotly() (#23): the arrows and borderlines
## of autoplot(type = "gradient") over the mean u-matrix in shades of grey,
## or the map of the differences between the fields of two groups of
## variables. The arrowheads are the triangles of arrow_shapes(), in the
## coordinates of the map, as in autoplot(); plotly gives a single width to
## the lines of a trace, so that the borderlines are drawn in classes of
## width.

#' Interactive gradient fields
#'
#' @param object a fitted map.
#' @param display the display of the gradient fields (see
#'   `gradient_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure, without the borders of the groups.
#' @noRd
gradient_plotly <- function(object, display, tips) {
  if (display$form == "difference") {
    return(density_plotly(object, display, tips))
  }
  grid <- object$model$grid
  units <- seq_len(grid$size)
  cells <- grid_cells(grid)
  distance <- display$distance
  limits <- scale_limits(distance)
  greys <- field_greys()
  shapes <- polygon_shapes(
    cells, cells$unit,
    grey_colours(distance[cells$unit[!duplicated(cells$unit)]], limits)
  )
  data <- display$data
  longest <- max(field_lengths(data))
  groups <- if (is.null(data$group)) {
    list(list(rows = seq_len(nrow(data)), name = NULL))
  } else {
    lapply(seq_len(nlevels(data$group)), function(k) {
      list(
        rows = which(as.integer(data$group) == k),
        name = levels(data$group)[k]
      )
    })
  }
  colours <- if (is.null(data$group)) {
    list(arrows = "#000000", borderlines = "#D55E00")
  }
  width <- field_width(grid)
  traces <- unlist(lapply(seq_along(groups), function(k) {
    rows <- groups[[k]]$rows
    colour <- colours %||% list(
      arrows = group_colours(length(groups))[k],
      borderlines = group_colours(length(groups))[k]
    )
    group_traces <- c(
      if (display$form != "arrows") {
        borderline_traces(
          data[rows, ], longest, colour$borderlines, width, grid
        )
      },
      if (display$form != "borderlines") {
        arrow_traces(data[rows, ], longest, colour$arrows, width)
      }
    )
    legend_group(group_traces, groups[[k]]$name)
  }), recursive = FALSE)
  if (display$form != "borderlines") {
    traces <- c(traces, dot_traces(grid, width))
  }
  hover <- tip_attributes(
    tips, units, tip_text(tips, units, gradient_value(display))
  )
  scale <- list(
    values = distance, limits = limits, label = "distance",
    colours = list(list(0, greys[1]), list(1, greys[2]))
  )
  hover <- hover_trace(grid$pts, hover, scale)
  if (!is.null(data$group)) {
    ## the legend of the groups above the colour bar
    hover$marker$colorbar <- c(hover$marker$colorbar, list(
      len = 0.6, y = 0, yanchor = "bottom"
    ))
  }
  plotly_figure(c(traces, list(hover)), map_layout(shapes))
}

#' Shades of grey of numbers
#'
#' @param values numbers.
#' @param limits the range of the scale.
#' @returns The colour of each value, from the first colour of
#'   `field_greys()` at the lower limit to the second one at the upper
#'   limit, as `#RRGGBB` strings.
#' @noRd
grey_colours <- function(values, limits) {
  position <- (values - limits[1]) / (limits[2] - limits[1])
  position <- pmin(pmax(position, 0), 1)
  ramp <- grDevices::colorRamp(field_greys())
  grDevices::rgb(ramp(position), maxColorValue = 255)
}

#' Traces of the arrows of a gradient field
#'
#' @param data the vectors of a field.
#' @param longest the length of the longest vector of all the fields.
#' @param colour the colour of the arrows.
#' @param width the width of the lines, in millimetres (see
#'   `field_width()`).
#' @returns A list of two traces, the shafts and the heads (see
#'   `arrow_shapes()`), the longest arrow being 0.8 units long, as in
#'   `autoplot()`. The heads give the unit of each of their points in
#'   `meta$unit_of`: the head of a long arrow is closer to the next unit,
#'   and a rotation of the map moves it with its own (see
#'   `with_rotation()`).
#' @noRd
arrow_traces <- function(data, longest, colour, width) {
  scale <- if (longest > 0) 0.8 / longest else 0
  shapes <- arrow_shapes(data$x, data$y, scale * data$dx, scale * data$dy)
  heads <- shapes$heads
  xy <- polygon_coordinates(heads$x, heads$y, heads$arrow)
  shafts <- segments_trace(shapes$shafts, colour, millimetres_pixels(width))
  heads <- if (nrow(heads) > 0L) {
    ## the points of each head, its first one repeated, then a gap
    arrows <- unique(heads$arrow)
    vertices <- tabulate(match(heads$arrow, arrows))
    units <- unlist(Map(
      function(unit, n) c(rep(unit, n + 1L), NA),
      data$unit[arrows], vertices
    ), use.names = FALSE)
    list(
      type = "scatter", mode = "lines", x = xy$x, y = xy$y, fill = "toself",
      fillcolor = colour, line = list(width = 0, color = colour),
      hoveron = "points", hoverinfo = "skip", showlegend = FALSE,
      meta = list(unit_of = I(units))
    )
  }
  compact_list(list(shafts, heads))
}

#' Traces of the borderlines of a gradient field
#'
#' @param data the vectors of a field.
#' @param longest the length of the longest vector of all the fields.
#' @param colour the colour of the borderlines.
#' @param width the width of the lines, in millimetres (see
#'   `field_width()`).
#' @param grid the prior structure of the map.
#' @returns A list of traces of segments, one per class of width: the
#'   borderlines of `borderline_segments()`, wider when longer: five
#'   classes of the lengths relative to the longest vector, each as wide as
#'   the middle of its class in `autoplot()` (from 0.4 to 3.2 times
#'   `width`).
#' @noRd
borderline_traces <- function(data, longest, colour, width, grid) {
  segments <- borderline_segments(data, longest, grid)
  classes <- pmin(floor(5 * segments$length), 4L)
  lapply(sort(unique(classes)), function(k) {
    segments_trace(
      segments[classes == k, , drop = FALSE], colour,
      millimetres_pixels((0.4 + 2.8 * (k + 0.5) / 5) * width)
    )
  })
}

#' Trace of the dots of a gradient field
#'
#' @param grid the prior structure of the map.
#' @param width the width of the lines, in millimetres (see
#'   `field_width()`).
#' @returns `NULL` on a flat grid; on a sphere, a list of a trace of the
#'   white dots of the units of the bands, drawn without arrow (see
#'   `field_dots()`), as in `autoplot()`.
#' @noRd
dot_traces <- function(grid, width) {
  dots <- field_dots(grid)
  if (is.null(dots)) {
    return(NULL)
  }
  list(list(
    type = "scatter", mode = "markers", x = dots$x, y = dots$y,
    marker = list(
      color = "#FFFFFF", size = millimetres_pixels(4 * width),
      line = list(color = "#000000", width = millimetres_pixels(width))
    ),
    hoverinfo = "skip", showlegend = FALSE
  ))
}

#' Width in pixels of a width of ggplot2
#'
#' @param width a `linewidth` of ggplot2, in millimetres.
#' @returns The width in pixels of 1/96 inch, at least 1.
#' @noRd
millimetres_pixels <- function(width) {
  max(1, width * 96 / 25.4)
}

#' Legend of the traces of a group of variables
#'
#' @param traces the traces of a group.
#' @param name `NULL` or the name of the group.
#' @returns The traces, in the legend group of the group, the first one
#'   shown in the legend, so that a click on the legend hides all the
#'   traces of the group; unchanged when `name` is `NULL`.
#' @noRd
legend_group <- function(traces, name) {
  if (is.null(name) || length(traces) == 0L) {
    return(traces)
  }
  traces <- lapply(traces, function(trace) {
    trace$legendgroup <- name
    trace$name <- name
    trace
  })
  traces[[1L]]$showlegend <- TRUE
  traces
}
