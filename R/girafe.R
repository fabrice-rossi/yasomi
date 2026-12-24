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
#' component planes, which are drawn side by side (each tooltip gives the
#' value of its plane and highlights its variable on the glyph), and its
#' prototype and its observations on the projection. The component planes
#' of a factor, or of `planes` of several kinds, are plots combined by
#' patchwork, as in [autoplot.som_fit()]. The full u-matrix also gives the
#' distances between neighbouring units in the cells between them.
#'
#' With `ggplot = TRUE`, `som_girafe()` returns the ggplot object, with the
#' interactive layer of ggiraph: it can take other scales or themes, or be
#' combined with other figures by patchwork, before being drawn by
#' [ggiraph::girafe()]. A unit is then outlined in every figure combined,
#' such as a map and its projection (see the examples).
#'
#' Each element of the figure holds its own tooltip. The cells of the
#' component planes are as many as the units times the variables: the
#' planes leave the glyph out of their tooltips unless `tooltip` is given.
#'
#' @section Linked views:
#' `link` is a [crosstalk::SharedData] object of the training observations.
#' It links the figure with other views of the observations in the same
#' group of crosstalk (figures of [som_plotly()] or of plotly, tables of
#' DT, maps of leaflet, other figures of `som_girafe()`), in a page without
#' shiny: a click or a tap on a unit (in any panel, or on the projection)
#' adds its observations to the selection, or removes them when they are
#' all selected, and the units whose observations are all selected in any
#' view are veiled in white and outlined, those with some of them selected
#' outlined by a dashed line. A button above the figure clears the
#' selection; with `borders`, a menu beside it selects the observations of
#' a group, and shows the group whose observations are selected. The
#' selection is not available with `ggplot = TRUE`: it is a script of the
#' figure.
#'
#' @section Groups defined by hand:
#' `edit_groups = TRUE` adds to the displays on the grid the editor of
#' groups of units of [som_plotly()] (see its section "Groups defined by
#' hand"), on the left of the figure, or below it when the figure is
#' narrow, which runs in the page: it starts from the groups of `borders`,
#' or from none, and its groups are copied as R code or downloaded as a
#' CSV file. A click or a tap on a unit selects it, or unselects it; after
#' the button "Rectangle", a drag on the map adds the units of a rectangle
#' to the selection (and neither moves the zoomed map nor scrolls the
#' page), until the button is pressed again. The borders, the markers of
#' the colours of the groups at the units, the tooltips and, with `link`,
#' the menu of the groups follow the changes. The hits are then not filled
#' by super-cluster, and the borders are those of the editor. The editor
#' is not available with `ggplot = TRUE`.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param type the display: one of the displays of [autoplot.som_fit()].
#' @param fill,form,variables,planes,data,common_scale,order,values
#'   the options of the displays (see [autoplot.som_fit()]).
#' @param smoothing,radius the options of the density displays (see
#'   [autoplot.som_fit()]).
#' @param sigma the width of the kernel of the gradient fields and of the
#'   smooth u-matrix (see [autoplot.som_fit()]).
#' @param neighbourhood the kernel of the gradient fields (see
#'   [autoplot.som_fit()]).
#' @param borders the borders between groups of units (see
#'   [autoplot.som_fit()]).
#' @param link `NULL` (default) or a [crosstalk::SharedData] object, with
#'   one row per training observation, that links the figure with other
#'   views of the observations (see the section "Linked views").
#' @param edit_groups whether to add an editor of groups of units to the
#'   displays on the grid (see the section "Groups defined by hand").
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
#'   the interactive displays of plotly, with menus, sliders and the
#'   rotation of the maps that wrap.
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
                                 "projection", "mds", "training",
                                 "smoothed_hits", "p_matrix",
                                 "u_star_matrix", "gradient", "weights"
                               ),
                               fill = NULL,
                               form = NULL,
                               variables = NULL,
                               planes = NULL,
                               data = NULL,
                               common_scale = FALSE,
                               order = c("data", "correlation"),
                               values = NULL,
                               glyph = c("lines", "stars", "bars"),
                               global_scale = FALSE,
                               clock = FALSE,
                               smoothing = 3,
                               radius = NULL,
                               sigma = NULL,
                               neighbourhood = c(
                                 "gaussian", "linear", "zero_one"
                               ),
                               borders = NULL,
                               link = NULL,
                               edit_groups = FALSE,
                               tooltip = c(
                                 "observations", "group", "value", "glyph"
                               ),
                               glyph_size = 120,
                               ggplot = FALSE,
                               ...) {
  rlang::check_dots_empty()
  call <- rlang::current_env()
  ## the labels must be taken before the arguments are evaluated
  fill_label <- argument_label(rlang::enquo(fill))
  values_label <- argument_label(rlang::enquo(values))
  type <- match.arg(type)
  given <- given_arguments(
    c(display_arguments(), "link", "edit_groups", "tooltip", "glyph_size")
  )
  tooltip <- tooltip_parts(tooltip, choices = girafe_tooltip_parts())
  if (type == "components" && !("tooltip" %in% given)) {
    ## each cell of each plane holds its own tooltip
    tooltip <- setdiff(tooltip, "glyph")
  }
  check_flag(ggplot)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  link <- girafe_link(object, link, ggplot, call)
  check_girafe_editor(edit_groups, ggplot, call)
  options <- list(
    fill = fill, form = form, variables = variables, planes = planes,
    data = data, common_scale = common_scale, order = order, values = values,
    glyph = glyph, global_scale = global_scale, clock = clock,
    smoothing = smoothing, radius = radius, sigma = sigma,
    neighbourhood = neighbourhood, borders = borders,
    edit_groups = edit_groups, tooltip = tooltip, glyph_size = glyph_size,
    fill_label = fill_label, values_label = values_label
  )
  display <- girafe_display(object, type, options, given, call)
  if (ggplot) {
    return(display$plot)
  }
  figure <- ggiraph::girafe(
    ggobj = display$plot, options = som_girafe_options()
  )
  groups <- if ("borders" %in% display_used(type)) borders
  figure <- with_girafe_link(figure, object, link, groups)
  with_girafe_editor(figure, display$editor)
}

#' Interactive displays of super-clusters with ggiraph
#'
#' This method of [som_girafe()] draws the displays of the map of
#' [autoplot.som_super_cluster()] as interactive figures of ggiraph: the
#' borders of the super-clusters are drawn on the map, the cells of the
#' `"hits"` display are filled by super-cluster (unless `fill` is given), and
#' the tooltip of each unit gives its super-cluster as its group.
#'
#' The super-clusters of a generative topographic mapping are drawn by the
#' displays of [som_girafe.gtm_fit()], the posterior means coloured by
#' super-cluster by default (see [autoplot.som_super_cluster()]).
#'
#' @param object super-clusters, an object of class `"som_super_cluster"`
#'   (see [super_cluster()]), whose tree is cut.
#' @param type the display of the map, or `"bars"` or `"profiles"`, the
#'   charts of the observations of the super-clusters (see
#'   [autoplot.som_super_cluster()]), with the tooltips of
#'   [som_girafe()][som_girafe.kmeans_fit()].
#' @param ... the options of the display, named arguments of
#'   [som_girafe()][som_girafe.som_fit()] except `borders`: those of the
#'   displays, `link` (whose menu of the groups selects the observations of
#'   the super-clusters), `edit_groups` (whose editor starts from the
#'   super-clusters), `tooltip` and `glyph_size`; for a GTM, those of
#'   [som_girafe()][som_girafe.gtm_fit()] except `borders`; for `"bars"`,
#'   `data` and `threshold`, and for `"profiles"`, `data`.
#' @param ggplot whether to return the ggplot object, with the interactive
#'   layer, rather than the figure of ggiraph.
#' @returns A figure of ggiraph (an htmlwidget, see [ggiraph::girafe()]), or
#'   with `ggplot = TRUE` a ggplot object.
#' @seealso [som_plotly()][som_plotly.som_super_cluster()], whose slider
#'   switches between several numbers of super-clusters.
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#' clusters <- super_cluster(map, k = 3)
#' som_girafe(clusters)
#' som_girafe(clusters, type = "u_matrix", form = "full")
#' @export
som_girafe.som_super_cluster <- function(object,
                                         type = c(
                                           "hits", "u_matrix", "components",
                                           "prototypes", "data",
                                           "smoothed_hits", "p_matrix",
                                           "u_star_matrix", "gradient",
                                           "bars", "profiles"
                                         ),
                                         ...,
                                         ggplot = FALSE) {
  call <- rlang::current_env()
  gtm <- inherits(object$map, "gtm_fit")
  type <- if (gtm) {
    gtm_super_cluster_type(if (!missing(type)) type, trees = FALSE)
  } else {
    match.arg(type)
  }
  labels <- vapply(rlang::enquos(...), argument_label, character(1))
  dots <- list(...)
  given <- rlang::names2(dots)
  if (type %in% c("bars", "profiles")) {
    check_flag(ggplot)
    return(chart_girafe(
      super_cluster_charts(object, type, dots, call), type, ggplot
    ))
  }
  if (gtm) {
    return(gtm_super_cluster_girafe(object, type, dots, labels, ggplot, call))
  }
  check_display_dots(
    given, c(
      setdiff(display_arguments(), "borders"), "link", "edit_groups",
      "tooltip", "glyph_size"
    ),
    "som_girafe.som_fit", call
  )
  check_flag(ggplot)
  check_cut(object, call = call)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  link <- girafe_link(object$map, dots$link, ggplot, call)
  check_girafe_editor(dots$edit_groups %||% FALSE, ggplot, call)
  defaults <- list(
    fill = NULL, form = NULL, variables = NULL, planes = NULL, data = NULL,
    common_scale = FALSE, order = "data", values = NULL, glyph = "lines",
    global_scale = FALSE, clock = FALSE, smoothing = 3, radius = NULL,
    sigma = NULL, neighbourhood = "gaussian", edit_groups = FALSE,
    tooltip = c("observations", "group", "value", "glyph"), glyph_size = 120
  )
  options <- utils::modifyList(defaults, dots, keep.null = TRUE)
  options$tooltip <- tooltip_parts(
    options$tooltip,
    choices = girafe_tooltip_parts(), call = call
  )
  if (type == "components" && !("tooltip" %in% given)) {
    options$tooltip <- setdiff(options$tooltip, "glyph")
  }
  options$borders <- object$cluster
  options$fill_label <- if ("fill" %in% given) labels[["fill"]] else ""
  options$values_label <- if ("values" %in% given) {
    labels[["values"]]
  } else {
    "values"
  }
  ## the editor colours the groups itself
  if (type == "hits" && !("fill" %in% given) && !isTRUE(options$edit_groups)) {
    options$fill <- factor(object$cluster)
    options$fill_label <- "super-cluster"
  }
  display <- girafe_display(
    object$map, type, options, c(given, "borders"), call
  )
  if (ggplot) {
    return(display$plot)
  }
  figure <- ggiraph::girafe(
    ggobj = display$plot, options = som_girafe_options()
  )
  groups <- if ("borders" %in% display_used(type)) object$cluster
  figure <- with_girafe_link(figure, object$map, link, groups)
  with_girafe_editor(figure, display$editor)
}

#' Interactive display of ggiraph of the super-clusters of a GTM
#'
#' @param object an object of class `"som_super_cluster"`, whose map is a
#'   GTM.
#' @param type the display.
#' @param dots,labels,call see `gtm_super_cluster_options()`.
#' @param ggplot whether to return the ggplot object.
#' @returns A figure of ggiraph, or a ggplot object.
#' @noRd
gtm_super_cluster_girafe <- function(object, type, dots, labels, ggplot,
                                     call) {
  check_flag(ggplot, call = call)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  display <- gtm_super_cluster_options(
    object, type, dots, labels, "som_girafe", call
  )
  options <- display$options
  options$tooltip <- gtm_girafe_tooltip(
    options$tooltip, type, "tooltip" %in% display$given, call
  )
  plot <- gtm_girafe_display(object$map, type, options, display$given, call)
  if (ggplot) {
    return(plot)
  }
  ggiraph::girafe(ggobj = plot, options = som_girafe_options())
}

#' Interactive displays of the descriptions with ggiraph
#'
#' This method of [som_girafe()] draws the displays of the descriptions of
#' the units or of the super-clusters given by [describe_units()] (see
#' [autoplot.som_description()]) as interactive figures of ggiraph, with
#' the tooltips of [som_plotly()][som_plotly.som_description()].
#'
#' The tooltip of a unit of the `"labels"` display gives its group (when
#' the description is of super-clusters), the number of observations of
#' the group, and the parts chosen by `tooltip`: `"glyph"`, the test values
#' of the variables and levels in the group as horizontal bars (30 at most,
#' as in [som_plotly()][som_plotly.som_description()]), and
#' `"values"`, the test values larger than `threshold` in absolute value;
#' the units of the group hovered are outlined. The tooltip of each tile of
#' the `"heatmap"` display gives the mean of the variable (or the
#' proportion of the level) in the group and over all the observations, the
#' test value and its p-value. The tooltip of each bar of the `"bars"`
#' display gives the same means, their difference in standard deviations
#' and the test value; the variable hovered is outlined in every group.
#'
#' @param object a description of the units or of the super-clusters of a
#'   map, an object of class `"som_description"` (see [describe_units()]).
#' @param type,n,threshold the display and its options (see
#'   [autoplot.som_description()]).
#' @param tooltip for the `"labels"` display, the parts of the tooltips,
#'   among `"glyph"` and `"values"`; `NULL` or `character()` for the group
#'   and its number of observations only.
#' @param glyph_size for the `"labels"` display, the width of the bars of
#'   the tooltips, in pixels, 120 by default.
#' @param ggplot whether to return the ggplot object, with the interactive
#'   layer, rather than the figure of ggiraph.
#' @param ... not used.
#' @returns A figure of ggiraph (an htmlwidget, see [ggiraph::girafe()]), or
#'   with `ggplot = TRUE` a ggplot object.
#' @seealso [som_plotly()][som_plotly.som_description()]
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' description <- describe_units(map, clusters = super_cluster(map, k = 3))
#' som_girafe(description)
#' som_girafe(description, type = "heatmap")
#' @export
som_girafe.som_description <- function(object,
                                       type = c("labels", "heatmap", "bars"),
                                       n = 2, threshold = 2,
                                       tooltip = "glyph",
                                       glyph_size = 120,
                                       ggplot = FALSE,
                                       ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  call <- rlang::current_env()
  tooltip <- tooltip_parts(tooltip, c("glyph", "values"), call = call)
  check_flag(ggplot)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  display <- description_display(object, type, n, threshold, call = call)
  if (type == "bars") {
    return(chart_girafe(display, type, ggplot))
  }
  plot <- display$draw()
  if (type == "heatmap") {
    tiles <- display$data
    tiles$.tooltip <- heatmap_tips(tiles)
    tiles$.data_id <- paste("tile", seq_len(nrow(tiles)))
    hover <- ggiraph::geom_tile_interactive(
      ggplot2::aes(.data$group, .data$label,
        tooltip = .data$.tooltip, data_id = .data$.data_id
      ),
      data = tiles, inherit.aes = FALSE, fill = "#FFFFFF", alpha = 0,
      colour = NA
    )
  } else {
    if ("glyph" %in% tooltip) {
      check_number(glyph_size, positive = TRUE, arg = "glyph_size", call = call)
    }
    tips <- description_tips(object, tooltip, threshold, glyph_size)
    grid <- attr(object, "grid")
    units <- seq_len(grid$size)
    cells <- grid_cells(grid)
    ## the units of a super-cluster are outlined together
    groups <- if (tips$clustered) {
      paste("group", as.vector(attr(object, "unit_groups"))[cells$unit])
    } else {
      cells$unit
    }
    tooltips <- girafe_tooltips(tips, units, tips$text)
    hover <- hover_polygons(cells, cells$unit, tooltips[cells$unit], groups)
  }
  plot <- plot + hover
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
#' @returns A list with `plot`, the ggplot object of the display with the
#'   interactive layer of ggiraph, and `editor`, with `edit_groups = TRUE`
#'   on a display on the grid, the data of the script of the editor of the
#'   groups (see `girafe_editor()`), whose layers are under the
#'   interactive layer.
#' @noRd
girafe_display <- function(object, type, options, given,
                           call = rlang::caller_env()) {
  ## the arguments of the tooltips; those of the glyphs are already used
  ## by the displays of glyphs
  extra <- if (type %in% c("prototypes", "data")) {
    c("link", "tooltip", "glyph_size")
  } else if (!type %in% c("training", "weights")) {
    c("link", "tooltip", "glyph", "glyph_size", "global_scale", "clock")
  }
  ## the displays on the grid, whose groups can be edited
  editable <- "borders" %in% display_used(type)
  edit <- FALSE
  if (editable) {
    extra <- c(extra, "edit_groups")
    check_flag(options$edit_groups, arg = "edit_groups", call = call)
    edit <- options$edit_groups
  }
  ## the editor draws the borders itself
  shown <- options
  if (edit) {
    shown$borders <- NULL
  }
  display <- som_fit_display(object, type, shown, given, call, extra)
  plot <- display$draw()
  if (type %in% c("training", "weights")) {
    return(list(plot = plot))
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
  tips <- unit_tips(object, options, given, groups, call,
    drawn = drawn, shown = shown_variables(type, display, size)
  )
  units <- seq_len(size)
  hover <- switch(type,
    hits = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units, fill_value(fill, options$fill_label))
    )),
    u_matrix = u_matrix_hover(
      object, display,
      match.arg(options$form, c("mean", "full", "smooth", "polygon")), tips
    ),
    smoothed_hits = ,
    p_matrix = ,
    u_star_matrix = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units, fill_value(
        display$values, display$label
      ))
    )),
    gradient = unit_hover(grid, girafe_tooltips(
      tips, units, tip_text(tips, units, gradient_value(display))
    )),
    components = components_hover(
      object, display, tips, inherits(plot, "patchwork")
    ),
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
  ## the layers of the editor go under the units, which are clicked
  editor <- if (edit) {
    girafe_editor(grid, groups, display$outline, "group" %in% tips$parts)
  }
  if (inherits(plot, "patchwork")) {
    ## the planes of several kinds, a plot each (see `planes_display()`)
    for (k in seq_along(hover)) {
      plot[[k]] <- plot[[k]] + editor$layers + hover[[k]]
    }
  } else {
    plot <- plot + editor$layers + hover
  }
  list(plot = plot, editor = editor$data)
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
#' @param display the display of the component planes (see
#'   `components_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param split whether the planes are plots combined by patchwork (see
#'   `planes_display()`), rather than the facets of one plot.
#' @param planes the values of the planes in the tooltips (see
#'   `plane_tips()`).
#' @returns A layer of ggiraph, or a list of layers, one per plot, when
#'   `split` is `TRUE`: the cells of the units in each plane, whose tooltips
#'   give the value of the plane (see `plane_tips()`), highlighted on the
#'   glyphs.
#' @noRd
components_hover <- function(object, display, tips, split = FALSE,
                             planes = plane_tips(
                               display, object$model$grid$size
                             )) {
  grid <- object$model$grid
  units <- seq_len(grid$size)
  labels <- vapply(planes, `[[`, "", "label")
  axes <- match(labels, tips$variables %||% original_variable_names(object))
  cells <- grid_cells(grid)
  pieces <- Map(function(plane, axis) {
    tooltips <- girafe_tooltips(
      tips, units, tip_text(tips, units, plane$value),
      highlight = axis
    )
    data.frame(
      x = cells$x, y = cells$y,
      variable = factor(plane$label, levels = labels), unit = cells$unit,
      .tooltip = tooltips[cells$unit]
    )
  }, planes, axes)
  layer <- function(data) {
    hover_polygons(
      data[c("x", "y", "variable")], data$unit, data$.tooltip, data$unit
    )
  }
  if (split) {
    return(unname(lapply(pieces, layer)))
  }
  layer(do.call(rbind, pieces))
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

#' Observations of a figure of ggiraph linked with other views
#'
#' @param object a fitted map.
#' @param link `NULL` or a [crosstalk::SharedData] object (see
#'   `som_girafe()`).
#' @param ggplot whether the ggplot object is returned rather than the
#'   figure.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` without `link`, otherwise the keys and the group of the
#'   observations (see `linked_observations()`); stops when the ggplot
#'   object is returned, which cannot carry the script of the selection.
#' @noRd
girafe_link <- function(object, link, ggplot, call) {
  if (is.null(link)) {
    return(NULL)
  }
  if (ggplot) {
    cli::cli_abort(
      c("{.arg link} needs the figure of ggiraph.",
        "x" = "The selection is a script of the figure, which
               {.code ggplot = TRUE} does not draw.",
        "i" = "Draw the figure with {.code ggplot = FALSE}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  rlang::check_installed("crosstalk", reason = "to link views.")
  linked_observations(object, link, call)
}

#' Link of a figure of ggiraph with other views
#'
#' @param figure a figure of ggiraph whose elements of the units have the
#'   unit as `data_id`.
#' @param object the fitted map.
#' @param link `NULL` or the keys and the group of the observations (see
#'   `linked_observations()`).
#' @param groups `NULL`, or the group of each unit, `NA` for none, for the
#'   menu of the groups.
#' @returns The figure, unchanged without `link`; otherwise with the scripts
#'   of crosstalk among its dependencies and the script of
#'   `inst/js/girafe-link.js`, given the group of crosstalk, the keys of
#'   the observations of each unit and, with `groups`, the labels of the
#'   menu (see `group_labels()`) and the label of the group of each unit.
#' @noRd
with_girafe_link <- function(figure, object, link, groups = NULL) {
  if (is.null(link)) {
    return(figure)
  }
  units <- factor(object$unit, levels = seq_len(object$model$grid$size))
  data <- list(
    group = link$group,
    keys = unname(lapply(split(link$key, units), I))
  )
  if (!is.null(groups)) {
    data$labels <- I(group_labels(groups))
    data$groups <- I(format_values(groups))
  }
  figure$dependencies <- c(figure$dependencies, crosstalk::crosstalkLibs())
  htmlwidgets::onRender(figure, girafe_link_script(), data = data)
}

#' Script of the linked figures of ggiraph
#'
#' @returns The JavaScript function, a string, called by
#'   [htmlwidgets::onRender()] when the figure is drawn.
#' @noRd
girafe_link_script <- function() {
  file <- system.file("js", "girafe-link.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
