## Interactive displays with ggiraph (in Suggests): som_girafe() draws the
## displays of autoplot() and adds, over them, the interactive layer of
## ggiraph that carries the tooltips: transparent cells of the units on the
## displays on the grid, transparent points on the projection and the
## multidimensional scaling, as the invisible points of the tooltips of
## som_plotly(). Their `data_id` is the unit: a unit hovered or tapped is
## outlined in every panel of the figure, such as the component planes, or a
## map and its projection combined with patchwork. The tooltips are those of
## som_plotly(), whose glyphs are written as SVG (R/glyph-svg.R).

#' Interactive displays of a self-organising map with ggiraph
#'
#' `som_girafe()` draws the displays of a fitted map as interactive figures
#' of ggiraph: the figures of [autoplot()][autoplot.som_fit()], whose units
#' have tooltips and are outlined when they are hovered or tapped. They are
#' SVG images, light enough to be embedded in documents (a page needs about
#' a hundred kilobytes of scripts, where plotly needs several megabytes),
#' and work with a mouse as with a finger: a tap shows the tooltip of a
#' unit, and a swipe over a figure scrolls the page. The first magnifier of
#' the toolbar turns the zoom on (up to five times): the wheel of the mouse
#' or two fingers then zoom the figure, a drag or a finger moves it, until
#' the magnifier turns it off; the second magnifier resets the view.
#'
#' The displays and their arguments are those of [autoplot.som_fit()]. The
#' tooltips are those of [som_plotly()]: the index of a unit, its number of
#' observations and the parts chosen by `tooltip`. A unit hovered is
#' outlined, together with its other elements: its cells in all the
#' component planes, which are drawn side by side (each tooltip highlights
#' the variable of its plane on the glyph), and its prototype and its
#' observations on the projection. The full u-matrix also gives the
#' distances between neighbouring units in the cells between them.
#'
#' With `ggplot = TRUE`, `som_girafe()` returns the ggplot object, with the
#' interactive layer of ggiraph: it can take other scales or themes, or be
#' combined with other figures by patchwork, before being drawn by
#' [ggiraph::girafe()]. A unit is then outlined in every figure combined,
#' such as a map and its projection (see the examples).
#'
#' Each element of the figure holds its own tooltip: the component planes,
#' whose cells are as many as the units times the variables, leave the
#' glyph out of their tooltips unless `tooltip` is given.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param type the display: one of the displays of [autoplot.som_fit()].
#' @param fill,form,variables,common_scale,values,borders the options of
#'   the displays (see [autoplot.som_fit()]).
#' @param glyph,global_scale,clock the glyphs of the displays (see
#'   [autoplot.som_fit()]), and of the tooltips, stars by default on the
#'   displays without glyphs (see [som_plotly()]).
#' @param tooltip the parts of the tooltips of the units, among
#'   `"observations"`, `"group"`, `"value"`, `"glyph"` and `"prototype"`
#'   (see [som_plotly()]); `NULL` or `character()` for the index and the
#'   number of observations of the units only.
#' @param glyph_size the width of the glyphs of the tooltips, in pixels
#'   (the diameter of the stars), 120 by default.
#' @param ggplot whether to return the ggplot object, with the interactive
#'   layer, rather than the figure of ggiraph.
#' @param ... arguments of the methods; not used by the method for fitted
#'   maps.
#' @returns A figure of ggiraph (an htmlwidget, see [ggiraph::girafe()]), or
#'   with `ggplot = TRUE` a ggplot object.
#' @seealso [autoplot.som_fit()] for the static displays, [som_plotly()] for
#'   the interactive displays of plotly, with linked views, menus and an
#'   editor of the groups.
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#'
#' clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
#' som_girafe(map, fill = factor(clusters))
#' som_girafe(map, type = "u_matrix", form = "full", borders = clusters)
#' som_girafe(map, type = "components")
#' som_girafe(map, type = "projection", tooltip = c("value", "prototype"))
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph", "patchwork"))
#'
#' # a map and its projection: a unit hovered is outlined in both
#' combined <- patchwork::wrap_plots(
#'   som_girafe(map, ggplot = TRUE),
#'   som_girafe(map, type = "projection", ggplot = TRUE)
#' )
#' ggiraph::girafe(ggobj = combined, options = som_girafe_options())
#' @export
som_girafe <- function(object, ...) {
  UseMethod("som_girafe")
}

#' @rdname som_girafe
#' @export
som_girafe.som_fit <- function(object,
                               type = c(
                                 "hits", "u_matrix", "components",
                                 "prototypes", "data", "labels",
                                 "projection", "mds", "training"
                               ),
                               fill = NULL,
                               form = c("mean", "full", "smooth", "polygon"),
                               variables = NULL,
                               common_scale = FALSE,
                               values = NULL,
                               glyph = c("lines", "stars", "bars"),
                               global_scale = FALSE,
                               clock = FALSE,
                               borders = NULL,
                               tooltip = c(
                                 "observations", "group", "value", "glyph"
                               ),
                               glyph_size = 120,
                               ggplot = FALSE,
                               ...) {
  rlang::check_dots_empty()
  ## the labels must be taken before the arguments are evaluated
  fill_label <- argument_label(rlang::enquo(fill))
  values_label <- argument_label(rlang::enquo(values))
  type <- match.arg(type)
  given <- given_arguments(c(display_arguments(), "tooltip", "glyph_size"))
  tooltip <- tooltip_parts(tooltip, choices = girafe_tooltip_parts())
  if (type == "components" && !("tooltip" %in% given)) {
    ## each cell of each plane holds its own tooltip
    tooltip <- setdiff(tooltip, "glyph")
  }
  check_flag(ggplot)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  options <- list(
    fill = fill, form = form, variables = variables,
    common_scale = common_scale, values = values, glyph = glyph,
    global_scale = global_scale, clock = clock, borders = borders,
    tooltip = tooltip, glyph_size = glyph_size,
    fill_label = fill_label, values_label = values_label
  )
  plot <- girafe_display(object, type, options, given)
  if (ggplot) {
    return(plot)
  }
  ggiraph::girafe(ggobj = plot, options = som_girafe_options())
}

#' Settings of the figures of ggiraph of yasomi
#'
#' `som_girafe_options()` gives the options of the figures of [som_girafe()]:
#' tooltips in white boxes, units outlined in vermilion when they are
#' hovered or tapped, a zoom up to five times turned on and off by the
#' toolbar, always shown (a toolbar shown on hover vanished from touch
#' screens), without the zoom by a rectangle (which a finger cannot draw:
#' the drag scrolls the page), and no selection. They suit other figures
#' with the interactive layers of `som_girafe(ggplot = TRUE)`, such as
#' several of them combined by patchwork.
#'
#' @returns A list of options of [ggiraph::girafe()], for its `options`
#'   argument.
#' @seealso [som_girafe()]
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#' plot <- som_girafe(map, type = "u_matrix", ggplot = TRUE) +
#'   ggplot2::scale_fill_distiller(palette = "Greys")
#' ggiraph::girafe(ggobj = plot, options = som_girafe_options())
#' @export
som_girafe_options <- function() {
  rlang::check_installed("ggiraph", reason = "to draw interactive displays.")
  accent <- highlight_colour()
  list(
    ggiraph::opts_tooltip(
      css = paste0(
        "background:#FFFFFF;color:#000000;border:1px solid #444444;",
        "border-radius:3px;padding:4px 8px;",
        "font:13px 'Open Sans',verdana,arial,sans-serif;line-height:1.35;",
        "text-align:left;overflow-wrap:break-word;"
      ),
      opacity = 1, offx = 14, offy = 14
    ),
    ggiraph::opts_hover(css = ggiraph::girafe_css(
      css = paste0(
        "stroke:", accent, ";stroke-opacity:1;stroke-width:2px;"
      ),
      point = paste0(
        "fill:", accent, ";fill-opacity:1;stroke:", accent,
        ";stroke-opacity:1;"
      )
    )),
    ggiraph::opts_selection(type = "none"),
    ggiraph::opts_zoom(max = 5),
    # always shown, as touch screens have no hover; a finger cannot draw
    # the rectangle of the zoom, its drag scrolls the page
    ggiraph::opts_toolbar(
      saveaspng = FALSE, fixed = TRUE, hidden = "zoom_rect"
    )
  )
}

#' Parts of the tooltips of the figures of ggiraph
#'
#' @returns The parts of the tooltips of `som_plotly()` that `som_girafe()`
#'   draws: not the observations behind the glyphs (`"data"`), which each
#'   tooltip would hold.
#' @noRd
girafe_tooltip_parts <- function() {
  c("observations", "group", "value", "glyph", "prototype")
}

#' Interactive display of ggiraph of a fitted map
#'
#' @param object a fitted map.
#' @param type the display.
#' @param options a list of the arguments of `som_girafe.som_fit()`, plus
#'   the labels of the `fill` and `values` arguments.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @returns The ggplot object of the display, with the interactive layer of
#'   ggiraph.
#' @noRd
girafe_display <- function(object, type, options, given,
                           call = rlang::caller_env()) {
  ## the arguments of the tooltips; those of the glyphs are already used
  ## by the displays of glyphs
  extra <- if (type %in% c("prototypes", "data")) {
    c("tooltip", "glyph_size")
  } else if (type != "training") {
    c("tooltip", "glyph", "glyph_size", "global_scale", "clock")
  }
  display <- som_fit_display(object, type, options, given, call, extra)
  plot <- display$draw()
  if (type == "training") {
    return(plot)
  }
  grid <- object$model$grid
  size <- grid$size
  used <- display_used(type)
  groups <- if ("borders" %in% used && !is.null(options$borders)) {
    check_unit_values(options$borders, size, arg = "borders", call = call)
  }
  ## the value of `fill` in the tooltips, unless it was not given, as the
  ## super-clusters filling the hits
  fill <- if ("fill" %in% intersect(used, given) && !is.null(options$fill)) {
    check_unit_values(options$fill, size, arg = "fill", call = call)
  }
  ## the tooltips of the displays of glyphs draw the glyphs of the units
  drawn <- if (type %in% c("prototypes", "data")) display
  tips <- unit_tips(object, options, given, groups, call, drawn = drawn)
  units <- seq_len(size)
  plot + switch(type,
    hits = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units, fill_value(fill, options$fill_label))
    )),
    u_matrix = u_matrix_hover(
      object, display,
      match.arg(options$form, c("mean", "full", "smooth", "polygon")), tips
    ),
    components = components_hover(object, display$data, tips),
    prototypes = ,
    data = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units, counts_value(display, size))
    )),
    labels = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units)
    )),
    projection = projection_hover(object, display$data, tips),
    mds = mds_hover(display$data, girafe_tooltips(
      tips, units, tip_text(tips, units, fill_value(fill, options$fill_label))
    ))
  )
}

#' Tooltips of the figures of ggiraph
#'
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param units the unit of each tooltip, `NA` for an element that is not a
#'   unit.
#' @param text the HTML text of each tooltip.
#' @param highlight `NULL` or the index of the variable to highlight on the
#'   glyphs.
#' @returns The HTML of the tooltips: their text, then the glyph of their
#'   unit, when the tooltips draw glyphs, the text wrapping at its width
#'   (180 pixels at least).
#' @noRd
girafe_tooltips <- function(tips, units, text, highlight = NULL) {
  if (is.null(tips$glyphs)) {
    return(text)
  }
  meta <- tips$glyphs$meta
  meta$highlight <- highlight
  glyphs <- lapply(units, function(unit) {
    if (is.na(unit)) {
      list(svg = "", width = 0)
    } else {
      glyph_svg(tips$glyphs$values[[unit]], meta)
    }
  })
  width <- pmax(vapply(glyphs, `[[`, numeric(1), "width"), 180)
  svg <- vapply(glyphs, `[[`, character(1), "svg")
  paste0(
    "<div style=\"max-width:", svg_number(width), "px\">", text, "</div>",
    svg
  )
}

#' Interactive cells of the units
#'
#' @param grid a prior structure.
#' @param tooltips the HTML of the tooltip of each unit.
#' @returns A layer of ggiraph: the transparent cells of the units, which
#'   carry their tooltips, the unit being their `data_id`.
#' @noRd
unit_hover <- function(grid, tooltips) {
  cells <- grid_cells(grid)
  hover_polygons(cells, cells$unit, tooltips[cells$unit], cells$unit)
}

#' Transparent interactive polygons
#'
#' @param polygons a data frame of the vertices of polygons, with columns
#'   `x` and `y`, and the facets of the display, if any.
#' @param group the polygon of each vertex.
#' @param tooltip the HTML of the tooltip of the polygon of each vertex.
#' @param data_id the unit of the polygon of each vertex, `NA` for none.
#' @returns A layer of ggiraph.
#' @noRd
hover_polygons <- function(polygons, group, tooltip, data_id) {
  polygons$.group <- group
  polygons$.tooltip <- tooltip
  polygons$.data_id <- data_id
  ggiraph::geom_polygon_interactive(
    ggplot2::aes(.data$x, .data$y,
      group = .data$.group, tooltip = .data$.tooltip,
      data_id = .data$.data_id
    ),
    data = polygons, inherit.aes = FALSE, fill = "#FFFFFF", alpha = 0,
    colour = NA
  )
}

#' Interactive cells of a u-matrix
#'
#' The cells of the mean and full forms carry the tooltips of their units,
#' and the cells between the units of the full form the distance between
#' their neighbours; the smooth and polygon forms have the cells of the
#' units.
#'
#' @param object a fitted map.
#' @param display the display of the u-matrix (see `distances_display()`).
#' @param form the form of the u-matrix.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A layer of ggiraph.
#' @noRd
u_matrix_hover <- function(object, display, form, tips) {
  um <- u_matrix(object, form = if (form == "full") "full" else "mean")
  tooltips <- girafe_tooltips(tips, um$unit, u_matrix_text(um, tips))
  if (form %in% c("smooth", "polygon")) {
    return(unit_hover(object$model$grid, tooltips))
  }
  cells <- display$data
  hover_polygons(cells, cells$cell, tooltips[cells$cell], cells$unit)
}

#' Interactive component planes
#'
#' @param object a fitted map.
#' @param data the data of the component planes (see `components_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A layer of ggiraph: the cells of the units in each plane, whose
#'   tooltips give the value of the variable, highlighted on the glyphs.
#' @noRd
components_hover <- function(object, data, tips) {
  variables <- levels(data$variable)
  axes <- match(variables, prototype_variable_names(object$prototypes))
  tooltips <- character(nrow(data))
  for (k in seq_along(variables)) {
    rows <- which(data$variable == variables[k])
    first <- rows[!duplicated(data$unit[rows])]
    value <- paste0(
      "<b>", html_escape(variables[k]), ": ",
      format_values(data$value[first]), "</b>"
    )
    text <- girafe_tooltips(
      tips, data$unit[first], tip_text(tips, data$unit[first], value),
      highlight = axes[k]
    )
    tooltips[rows] <- text[match(data$unit[rows], data$unit[first])]
  }
  hover_polygons(
    data[c("x", "y", "variable")], data$unit, tooltips, data$unit
  )
}

#' Interactive points of the projection of a map
#'
#' @param object a fitted map.
#' @param data the data of the projection (see `projection_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns Layers of ggiraph: transparent points over the observations,
#'   whose tooltips give their names and units, and over the prototypes,
#'   with the tooltips of their units; their `data_id` is their unit.
#' @noRd
projection_hover <- function(object, data, tips) {
  observations <- data[data$kind == "observation", ]
  prototypes <- data[data$kind == "prototype", ]
  prototypes$.tooltip <- girafe_tooltips(
    tips, prototypes$unit, tip_text(tips, prototypes$unit)
  )
  if (nrow(observations) == 0L) {
    return(hover_points(prototypes, size = 1.5))
  }
  observations$.tooltip <- paste0(
    observation_labels(object), "<br>unit ", observations$unit
  )
  list(
    hover_points(observations, size = 1),
    hover_points(prototypes, size = 1.5)
  )
}

#' Interactive points of the multidimensional scaling of the prototypes
#'
#' @param data the data of the scaling (see `mds_display()`).
#' @param tooltips the HTML of the tooltip of each unit.
#' @returns A layer of ggiraph: transparent points over the prototypes,
#'   empty units included.
#' @noRd
mds_hover <- function(data, tooltips) {
  data$.tooltip <- tooltips[data$unit]
  hover_points(data, size = 3)
}

#' Transparent interactive points
#'
#' @param points a data frame with columns `x`, `y`, `unit` and `.tooltip`.
#' @param size the size of the points, shown when they are hovered.
#' @returns A layer of ggiraph, whose points are hovered from anywhere
#'   (the nearest one), the unit being their `data_id`.
#' @noRd
hover_points <- function(points, size) {
  ggiraph::geom_point_interactive(
    ggplot2::aes(.data$x, .data$y,
      tooltip = .data$.tooltip, data_id = .data$unit
    ),
    data = points, inherit.aes = FALSE, size = size, alpha = 0,
    hover_nearest = TRUE
  )
}
