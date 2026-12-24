## Interactive displays of a GTM with plotly: som_plotly() draws the data of
## the displays of autoplot.gtm_fit(). The smooth surfaces are heatmaps, the
## bands of the magnification factors filled contours, under invisible
## points at the units that carry their tooltips (the latent grid is not
## drawn); the displays in cells are drawn as those of the self-organising
## maps. On the posterior means, a click on an observation draws its
## responsibilities, smoothed in the page by inst/js/plotly-responsibilities.js
## from those stored in the figure.

#' Interactive displays of a generative topographic mapping with plotly
#'
#' This method of [som_plotly()] draws the displays of a generative
#' topographic mapping (GTM, see [autoplot.gtm_fit()]) as interactive
#' figures of plotly.
#'
#' The displays on the map have the tooltips of the units of
#' [som_plotly()], at the nearest unit of the pointer: the index of a unit,
#' its number of observations (those whose unit of largest responsibility it
#' is) and the parts chosen by `tooltip`, `"value"` being the value
#' displayed at the unit (the magnification factor, the posterior mass, the
#' responsibility, the variable of a component plane). The units of the
#' smooth displays only sample the latent space and are not drawn. The
#' component planes show one variable at a time, chosen in a menu, faded
#' as in [autoplot.gtm_fit()]; the smooth planes must be numerical, the
#' factors being drawn in cells (`form = "cells"`), which is the default
#' form of the planes of a GTM fitted with factors when they include one.
#' The
#' glyphs of the prototypes are switched by
#' buttons, and a variable is highlighted across them, as in the
#' `"prototypes"` display of [som_plotly()].
#'
#' The posterior means of the observations (`type = "means"`) have the
#' tooltips of the observations: the name of each observation, its unit of
#' largest responsibility and that responsibility, the group of its unit
#' (`"group"`, see `borders`), the value of `colour` (`"value"`) and the
#' glyph of the prototype of its unit (`"glyph"`). A click on an
#' observation draws its responsibilities on the map, smoothed as in the
#' `"responsibilities"` display, with its posterior mean as a white dot; a
#' second click on it, or a double click, draws the background again. The
#' responsibilities of each observation are stored in the figure, those of
#' at least a thousandth of its largest one, and smoothed in the page.
#'
#' The `"surface"` display draws the magnification factors as a landscape in
#' three dimensions, that of [som_rgl()], with the observations at their
#' posterior means, coloured by `colour`: the ridges are the regions that
#' the mapping stretches. The landscape of a cylinder is a tube, that of a
#' torus a ring torus and that of a sphere a globe.
#'
#' With `animate = TRUE`, the `"projection"` display replays the training
#' of a GTM fitted with `keep_history = TRUE` (see
#' [fit()][fit.gtm_model()]), as that of a self-organising map (see the
#' section "Animation of the training" of [som_plotly()]): the prototypes
#' of the iterations of the EM algorithm, with the log-likelihood of each.
#' A training of more than 100 iterations shows 100 of them, evenly
#' spaced, the first and the last included.
#'
#' @inheritParams som_girafe.gtm_fit
#' @param type the display: those of [autoplot.gtm_fit()], and `"surface"`
#'   (see Details).
#' @param new_data,colour,labels,background,form,observation the
#'   observations, the background and the form of the displays (see
#'   [autoplot.gtm_fit()]); `colour` also colours the observations of
#'   `"surface"`.
#' @param values,glyph,global_scale,clock the glyphs of the `"prototypes"`
#'   display (see [autoplot.gtm_fit()]), and of the tooltips, stars by
#'   default on the other displays (see [som_plotly()]). The glyphs of the
#'   `"prototypes"` display are switched by buttons above the map, the
#'   first one shown: lines, stars and bars by default; a single glyph
#'   leaves the buttons out.
#' @param link a `SharedData` object of crosstalk with one row per training
#'   observation, which links the observations of the `"means"`,
#'   `"projection"` and `"surface"` displays to other views (see
#'   [som_plotly()]). Not with `new_data`.
#' @param tooltip the parts of the tooltips, among `"observations"`,
#'   `"group"`, `"value"`, `"glyph"`, `"data"` and `"prototype"` (see
#'   [som_plotly()] and Details); `NULL` or `character()` for the index and
#'   the number of observations of the units, and the names and units of
#'   the observations, only.
#' @param glyph_size the width of the glyphs of the tooltips, in pixels,
#'   120 by default.
#' @param animate whether the `"projection"` display replays the training
#'   of a GTM fitted with `keep_history = TRUE` (see Details).
#' @param frame_duration the time for which the animation shows each
#'   iteration, in milliseconds.
#' @param ... not used.
#' @returns A plotly figure (an htmlwidget).
#' @seealso [autoplot.gtm_fit()] for the static displays,
#'   [som_girafe.gtm_fit()] for the displays of ggiraph.
#' @family graphical tools
#' @family GTM
#' @examplesIf rlang::is_installed(c("plotly", "htmlwidgets"))
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
#'
#' # click on a flower to draw its responsibilities
#' som_plotly(gtm, colour = iris$Species)
#' som_plotly(gtm, type = "magnification")
#' som_plotly(gtm, type = "components")
#' som_plotly(gtm, type = "surface", colour = iris$Species)
#' @export
som_plotly.gtm_fit <- function(object,
                               type = c(
                                 "means", "responsibilities", "magnification",
                                 "mass", "components", "prototypes",
                                 "projection", "training", "saliency",
                                 "surface"
                               ),
                               new_data = NULL,
                               colour = NULL,
                               labels = FALSE,
                               background = c("magnification", "none"),
                               form = c("smooth", "cells"),
                               observation = NULL,
                               variables = NULL,
                               planes = NULL,
                               data = NULL,
                               common_scale = FALSE,
                               order = c("data", "correlation"),
                               fade = TRUE,
                               values = NULL,
                               glyph = c("lines", "stars", "bars"),
                               global_scale = FALSE,
                               clock = FALSE,
                               borders = NULL,
                               link = NULL,
                               tooltip = c(
                                 "observations", "group", "value", "glyph"
                               ),
                               glyph_size = 120,
                               animate = FALSE,
                               frame_duration = 100,
                               ...) {
  rlang::check_dots_empty()
  ## the label must be taken before the argument is evaluated
  colour_label <- argument_label(rlang::enquo(colour))
  type <- match.arg(type)
  given <- given_arguments(c(
    gtm_display_arguments(), "link", "tooltip", "glyph_size", "animate",
    "frame_duration"
  ))
  tooltip <- tooltip_parts(tooltip)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  options <- list(
    new_data = new_data, colour = colour, labels = labels,
    background = background, form = form, observation = observation,
    variables = variables, planes = planes, data = data,
    common_scale = common_scale, order = order,
    fade = fade, values = values, glyph = glyph,
    global_scale = global_scale, clock = clock, borders = borders,
    link = link, tooltip = tooltip, glyph_size = glyph_size,
    animate = animate, frame_duration = frame_duration,
    colour_label = colour_label, values_label = "values"
  )
  with_touch(gtm_plotly_display(object, type, options, given))
}

#' Interactive display of plotly of a fitted GTM
#'
#' @param object a fitted GTM.
#' @param type the display.
#' @param options a list of the arguments of `som_plotly.gtm_fit()`, plus
#'   the label of the `colour` argument.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure.
#' @noRd
gtm_plotly_display <- function(object, type, options, given,
                               call = rlang::caller_env()) {
  converted <- type %in% c("training", "saliency")
  ## the arguments of the tooltips; those of the glyphs are already used
  ## by the display of the prototypes
  extra <- if (type == "prototypes") {
    c("tooltip", "glyph_size")
  } else if (!converted) {
    c("tooltip", "glyph", "glyph_size", "global_scale", "clock")
  }
  ## the displays that draw the observations, which link them
  linked <- type %in% c("means", "projection", "surface")
  if (linked) {
    extra <- c(extra, "link")
  }
  ## the projection, which animates the training
  if (type == "projection") {
    extra <- c(extra, "animate", "frame_duration")
  }
  if (type == "surface") {
    return(gtm_surface_plotly(object, options, given, extra, call))
  }
  glyphs <- type == "prototypes"
  if (glyphs) {
    chosen <- glyph_options(options, given, call)
    options <- chosen$options
    given <- chosen$given
  }
  if (type == "components") {
    options <- gtm_plotly_form(object, options, given, call)
  }
  display <- gtm_display(object, type, options, given, call, extra)
  if (converted) {
    rlang::check_installed("ggplot2",
      reason = "to convert the displays drawn by `autoplot()`."
    )
    return(plotly::ggplotly(display$draw()))
  }
  grid <- object$model$grid
  size <- grid$size
  link <- if (linked) gtm_link(object, options, call)
  bordered <- "borders" %in% gtm_display_used(type) &&
    !is.null(options$borders)
  groups <- if (bordered) {
    check_unit_values(options$borders, size, arg = "borders", call = call)
  }
  ## the tooltips of the display of the prototypes draw its glyphs
  drawn <- NULL
  if (glyphs) {
    displays <- glyph_alternatives(
      object, type, display, options, given, chosen$glyphs, call
    )
    drawn <- display
    drawn$glyphs <- vapply(displays, `[[`, "", "glyph")
  }
  tips <- unit_tips(object, options, given, groups, call,
    drawn = drawn, shown = gtm_shown_variables(type, display)
  )
  units <- seq_len(size)
  unit_hover <- function(value, scale = NULL) {
    hover_trace(
      grid$pts, tip_attributes(tips, units, tip_text(tips, units, value)),
      scale
    )
  }
  figure <- switch(type,
    means = gtm_means_plotly(
      object, display, options, tips, groups, link, call
    ),
    responsibilities = gtm_responsibility_plotly(
      object, display, options, unit_hover, call
    ),
    magnification = gtm_magnification_plotly(object, display, unit_hover),
    mass = gtm_values_plotly(
      object, display, gtm_mass(object, options$new_data, call), "mass",
      "posterior mass", unit_hover
    ),
    components = gtm_components_plotly(object, display, options, tips, call),
    prototypes = glyphs_plotly(object, displays, tips),
    projection = projection_plotly(object, display, tips, link,
      animate = check_animation(
        object, options$animate %||% FALSE, call,
        options$frame_duration %||% 100
      ),
      duration = options$frame_duration %||% 100
    )
  )
  if (!is.null(display$borders)) {
    figure$x$data <- c(figure$x$data, compact_list(list(
      segments_trace(display$borders, "#000000", width = 3)
    )))
  }
  figure <- with_link(figure, link)
  with_tooltip_script(figure, tips)
}

#' Interactive landscape of the magnification factors of a GTM
#'
#' @inheritParams gtm_plotly_display
#' @param extra the names of the arguments of the tooltips and `"link"`.
#' @returns A plotly figure.
#' @noRd
gtm_surface_plotly <- function(object, options, given, extra, call) {
  warn_unused_arguments("surface", given, call, extra, used = "colour")
  colour <- options$colour
  if (!is.null(colour)) {
    colour <- check_observation_values(
      colour, length(object$unit), "colour", call
    )
  }
  link <- linked_observations(object, options$link, call)
  tips <- unit_tips(object, options, given, call = call)
  figure <- surface_plotly(
    object, colour, options$colour_label, tips, call, link
  )
  with_tooltip_script(with_link(figure, link, three_d = TRUE), tips)
}

#' Linked observations of a GTM
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`link`, `new_data`).
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` without `link`, or the keys and the group of the linked
#'   observations (see `linked_observations()`).
#' @noRd
gtm_link <- function(object, options, call) {
  if (!is.null(options$link) && !is.null(options$new_data)) {
    cli::cli_abort(
      c("{.arg link} cannot be used with {.arg new_data}.",
        "i" = "{.arg link} links the training observations."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  linked_observations(object, options$link, call)
}

#' Nodes of the surfaces of the displays of plotly
#'
#' @param x,y the coordinates of the nodes of a smooth display of a GTM
#'   (see `latent_surface()`), row by row.
#' @returns A list: `x` and `y`, the coordinates of the columns and rows of
#'   the nodes kept, and `rows`, the indices of the nodes kept, row by
#'   row. One node in two is kept in each direction when there are at
#'   least six per unit spacing (an odd number of nodes along each side):
#'   the heatmaps are interpolated by the browser, and the component planes
#'   are four times lighter.
#' @noRd
plotly_nodes <- function(x, y) {
  xs <- unique(x)
  ys <- unique(y)
  per_unit <- 1 / (xs[2] - xs[1])
  odd <- length(xs) %% 2L == 1L && length(ys) %% 2L == 1L
  step <- if (per_unit >= 5.5 && odd) 2L else 1L
  columns <- seq(1L, length(xs), by = step)
  rows <- seq(1L, length(ys), by = step)
  list(
    x = xs[columns], y = ys[rows],
    rows = as.vector(outer(columns, (rows - 1L) * length(xs), "+"))
  )
}

#' A smooth surface as a heatmap of plotly
#'
#' plotly writes the numbers of its figures with 17 significant digits:
#' the values are coded as integers, in steps of a ten-thousandth of their
#' range about, and the colour bar is labelled with the values.
#'
#' @param nodes the nodes of the surface (see `plotly_nodes()`).
#' @param values the values at the nodes kept.
#' @param label the title of the colour bar, or `NULL` for none.
#' @param limits `NULL` or the limits of the colour scale.
#' @param colours the colour scale.
#' @returns A heatmap trace, without tooltips.
#' @noRd
surface_heatmap <- function(nodes, values, label = NULL, limits = NULL,
                            colours = colour_scale()) {
  limits <- limits %||% scale_limits(values)
  step <- 10^(floor(log10(limits[2] - limits[1])) - 3)
  trace <- list(
    type = "heatmap", x = nodes$x, y = nodes$y,
    z = matrix(round(values / step), nrow = length(nodes$y), byrow = TRUE),
    zmin = limits[1] / step, zmax = limits[2] / step,
    colorscale = colours, zsmooth = "best", hoverinfo = "skip",
    showscale = !is.null(label)
  )
  if (!is.null(label)) {
    breaks <- pretty(limits)
    breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]
    trace$colorbar <- list(
      title = list(text = label), tickmode = "array",
      tickvals = breaks / step, ticktext = format_values(breaks)
    )
  }
  trace
}

#' Layout of a smooth display of a GTM
#'
#' @param grid the prior structure.
#' @param shapes other shapes.
#' @param legend `NULL` or the title of the legend.
#' @returns The layout of a map (see `map_layout()`), with a white mask
#'   beyond the outline of a sphere (see `outline_mask()`). The ranges of
#'   the axes are left to plotly: it writes those it widens for the aspect
#'   ratio back into the layout, and a map with given ranges shrank at each
#'   change of the figure.
#' @noRd
gtm_layout <- function(grid, shapes = NULL, legend = NULL) {
  if (is_sphere(grid)) {
    shapes <- c(shapes, list(outline_mask(latent_outline(grid))))
  }
  map_layout(shapes, legend)
}

#' Interactive display of values attached to the units of a GTM
#'
#' @param object a fitted GTM.
#' @param display the display (see `gtm_values_display()`).
#' @param values the value of each unit.
#' @param name the name of the column of the values in the smooth display.
#' @param label the title of the colour scale.
#' @param unit_hover a function of the HTML text of the values of the
#'   units and of their colour scale (see `hover_trace()`), giving the
#'   trace of the tooltips of the units.
#' @param others other traces, drawn over the surface.
#' @returns A plotly figure.
#' @noRd
gtm_values_plotly <- function(object, display, values, name, label,
                              unit_hover, others = NULL) {
  grid <- object$model$grid
  text <- fill_value(values, label)
  if (is.null(display$outline)) {
    return(gtm_cells_plotly(grid, values, label, text, unit_hover))
  }
  data <- display$data
  nodes <- plotly_nodes(data$x, data$y)
  surface <- surface_heatmap(nodes, data[[name]][nodes$rows], label)
  plotly_figure(
    c(list(surface, unit_hover(text)), others), gtm_layout(grid)
  )
}

#' Interactive display of the values of the units of a GTM in their cells
#'
#' @param grid the prior structure.
#' @param values the value of each unit.
#' @param label the title of the colour scale.
#' @param text the HTML text of the values in the tooltips.
#' @param unit_hover the function giving the trace of the tooltips of the
#'   units (see `gtm_values_plotly()`).
#' @param log whether the colour scale is logarithmic.
#' @returns A plotly figure: the cells as layout shapes, under the trace of
#'   the tooltips, which carries the colour bar.
#' @noRd
gtm_cells_plotly <- function(grid, values, label, text, unit_hover,
                             log = FALSE) {
  cells <- grid_cells(grid)
  shown <- if (log) log10(values) else values
  limits <- scale_limits(shown)
  first <- !duplicated(cells$unit)
  shapes <- polygon_shapes(
    cells, cells$unit, scale_colours(shown[cells$unit[first]], limits)
  )
  hover <- unit_hover(
    text, list(values = shown, limits = limits, label = label)
  )
  if (log) {
    hover$marker$colorbar <- c(hover$marker$colorbar, log_ticks(values))
  }
  plotly_figure(list(hover), map_layout(shapes))
}

#' Ticks of a logarithmic colour bar
#'
#' @param values the values, positive.
#' @returns The ticks of a colour bar of their logarithms: `tickvals`,
#'   the logarithms of the breaks of the magnification factors in their
#'   range (see `magnification_breaks()`), and `ticktext`, the breaks.
#' @noRd
log_ticks <- function(values) {
  breaks <- magnification_breaks(values)
  limits <- range(values)
  breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]
  list(
    tickmode = "array", tickvals = log10(breaks),
    ticktext = format(breaks,
      scientific = FALSE, drop0trailing = TRUE, trim = TRUE, digits = 3
    )
  )
}

#' Bands of the magnification factors of a GTM as filled contours
#'
#' The factors are mapped onto the positions of the bands, the band `k`
#' from `k - 1` to `k` linearly, so that evenly spaced contours of plotly
#' follow the uneven breaks of the static display (see
#' `magnification_breaks()`), which label the colour bar.
#'
#' @param surface the smooth surface of the factors (see
#'   `magnification_surface()`), whose factors continue a sphere beyond
#'   its outline.
#' @param label the title of the colour bar.
#' @param colours the colour scale.
#' @returns A contour trace, without tooltips.
#' @noRd
magnification_contours <- function(surface, label, colours = colour_scale()) {
  on_map <- surface$inside %||% TRUE
  breaks <- magnification_breaks(surface$magnification[on_map])
  bands <- length(breaks) - 1L
  nodes <- plotly_nodes(surface$x, surface$y)
  values <- surface$magnification[nodes$rows]
  k <- findInterval(values, breaks, all.inside = TRUE)
  position <- k - 1 + (values - breaks[k]) / (breaks[k + 1L] - breaks[k])
  ## in thousandths of a band, as integers (see surface_heatmap())
  list(
    type = "contour", x = nodes$x, y = nodes$y,
    z = matrix(round(1000 * position),
      nrow = length(nodes$y), byrow = TRUE
    ),
    colorscale = colours, autocontour = FALSE, zmin = 0,
    zmax = 1000 * bands,
    contours = list(
      start = 0, end = 1000 * bands, size = 1000, coloring = "fill",
      showlines = FALSE
    ),
    colorbar = list(
      title = list(text = label), tickmode = "array",
      tickvals = 1000 * (0:bands),
      ticktext = format(breaks,
        scientific = FALSE, drop0trailing = TRUE, trim = TRUE
      )
    ),
    hoverinfo = "skip"
  )
}

#' Interactive display of the magnification factors of a GTM
#'
#' @param object a fitted GTM.
#' @param display the display (see `gtm_magnification_display()`).
#' @param unit_hover the function giving the trace of the tooltips of the
#'   units (see `gtm_values_plotly()`).
#' @returns A plotly figure.
#' @noRd
gtm_magnification_plotly <- function(object, display, unit_hover) {
  grid <- object$model$grid
  factors <- magnification(object)
  text <- fill_value(factors, "magnification")
  if (is.null(display$outline)) {
    return(gtm_cells_plotly(grid, factors, "magnification", text, unit_hover,
      log = TRUE
    ))
  }
  bands <- magnification_contours(display$surface, "magnification")
  plotly_figure(list(bands, unit_hover(text)), gtm_layout(grid))
}

#' Interactive display of the responsibilities for an observation
#'
#' @param object a fitted GTM.
#' @param display the display (see `gtm_responsibility_display()`).
#' @param options the options of the display (`new_data`, `observation`).
#' @param unit_hover the function giving the trace of the tooltips of the
#'   units (see `gtm_values_plotly()`).
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure, with the posterior mean of the observation.
#' @noRd
gtm_responsibility_plotly <- function(object, display, options, unit_hover,
                                      call) {
  grid <- object$model$grid
  responsibilities <- gtm_responsibilities(
    object, options$new_data,
    call = call
  )$responsibilities
  names <- rownames(responsibilities)
  index <- observation_index(
    options$observation, names, nrow(responsibilities), call
  )
  row <- responsibilities[index, ]
  mean <- latent_means(grid, responsibilities[index, , drop = FALSE])
  dot <- list(
    type = "scatter", mode = "markers", x = mean$x, y = mean$y,
    marker = mean_marker(),
    hovertext = paste0(
      "<b>", tooltip_names(names, nrow(responsibilities))[index],
      "</b><br>posterior mean"
    ),
    hoverinfo = "text", showlegend = FALSE
  )
  gtm_values_plotly(
    object, display, row, "responsibility", "responsibility", unit_hover,
    others = list(dot)
  )
}

#' Marker of a posterior mean on the responsibilities
#'
#' @returns The marker of plotly: a white dot outlined in black, as in
#'   [autoplot.gtm_fit()].
#' @noRd
mean_marker <- function() {
  list(
    color = "#FFFFFF", size = 10, line = list(color = "#000000", width = 1.5)
  )
}

#' Form of the planes of the variables of a GTM with factors in plotly
#'
#' The smooth planes of plotly are heatmaps of numbers: unless `form` is
#' given, the planes of the variables of a GTM fitted with factors are
#' drawn in cells when they include a factor.
#'
#' @param object a fitted GTM.
#' @param options the options of the display.
#' @param given the names of the arguments given by the user.
#' @param call the environment of the call, for the error messages.
#' @returns `options`, with `form = "cells"` when the planes are those of
#'   the variables (no `planes`), include a factor, and `form` is not
#'   given.
#' @noRd
gtm_plotly_form <- function(object, options, given, call) {
  variables <- is.null(options$planes) && !("form" %in% given)
  if (!variables || !has_factors(object)) {
    return(options)
  }
  selected <- select_variables(
    options$variables, names(variable_columns(object)), call
  )
  kinds <- vapply(object$coding$variables, `[[`, "", "kind")
  if (any(kinds[selected] == "factor")) {
    options$form <- "cells"
  }
  options
}

#' Variables drawn by a display of a GTM
#'
#' @param type the type of the display.
#' @param display the display (see `gtm_display()`).
#' @returns The names of the variables of the component planes, whose
#'   glyphs the tooltips of a wide map draw (see `unit_tips()`), or `NULL`
#'   for the other displays.
#' @noRd
gtm_shown_variables <- function(type, display) {
  if (type == "components") {
    levels(display$data$variable)
  }
}

#' Interactive component planes of a GTM
#'
#' The smooth planes are heatmaps, one per variable, shown one at a time
#' with their tooltips by a menu, under the fade; the planes in cells are
#' those of the self-organising maps (see `components_plotly()`), faded by
#' white shapes.
#'
#' @param object a fitted GTM.
#' @param display the display (see `gtm_components_display()`).
#' @param options the options of the display (`common_scale`, `fade`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure; the smooth planes of a formula must be
#'   numerical.
#' @noRd
gtm_components_plotly <- function(object, display, options, tips,
                                  call = rlang::caller_env()) {
  data <- display$data
  variables <- levels(data$variable)
  planes <- if (is.null(display$specs)) {
    prototype_plane_tips(object, variables)
  } else {
    gtm_plane_tips(display$specs)
  }
  if (is.null(display$outline)) {
    figure <- components_plotly(object, display, options$common_scale, tips,
      call = call, planes = planes
    )
    return(fade_cells(figure, object, data))
  }
  if (any(vapply(planes, `[[`, "", "kind") != "value")) {
    cli::cli_abort(
      c("The smooth planes of {.fn som_plotly} are numerical only",
        "x" = "The planes include factors.",
        "i" = "Draw the planes in cells ({.code form = \"cells\"}), or
               the factors in a figure of their own."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  grid <- object$model$grid
  names <- if (inherits(object, "som_numeric")) {
    original_variable_names(object)
  }
  ## the variables highlighted on the glyphs of the tooltips
  axes <- match(variables, tips$variables %||% names)
  texts <- lapply(planes, `[[`, "value")
  fade <- if (!is.null(data$density)) {
    first <- data[data$variable == variables[1], ]
    nodes <- plotly_nodes(first$x, first$y)
    density <- first$density[nodes$rows]
    list(c(
      surface_heatmap(nodes, fade_alpha(density),
        limits = c(0, 1),
        colours = list(
          list(0, "rgba(255,255,255,0)"), list(1, "rgba(255,255,255,1)")
        )
      ),
      list(name = "fade")
    ))
  }
  r_squared <- if (!is.null(data$r_squared)) {
    data$r_squared[match(variables, data$variable)]
  }
  labels <- if (is.null(r_squared)) {
    variables
  } else {
    ifelse(is.na(r_squared), variables,
      sprintf("%s (R\u00b2 %.2f)", variables, r_squared)
    )
  }
  smooth_planes_plotly(
    grid, data, texts, axes, options$common_scale, tips, labels, fade
  )
}

#' Interactive smooth component planes
#'
#' The planes are heatmaps, one per plane, shown one at a time with their
#' tooltips by a menu.
#'
#' @param grid the prior structure.
#' @param data the nodes of the planes (see `smooth_planes_data()`), the
#'   planes in the order of the levels of `variable`.
#' @param texts the HTML texts of the value of each plane in the tooltips
#'   of the units (see `tip_text()`), a list over the planes.
#' @param axes the column of the prototypes highlighted on the glyphs of
#'   the tooltips of each plane, `NA` for none.
#' @param common_scale whether the planes share their scale.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param labels the label of each plane in the menu.
#' @param extra `NULL`, or a list of traces drawn over the heatmaps and
#'   under the tooltips (the fade of a GTM).
#' @returns A plotly figure.
#' @noRd
smooth_planes_plotly <- function(grid, data, texts, axes, common_scale,
                                 tips, labels = levels(data$variable),
                                 extra = NULL) {
  units <- seq_len(grid$size)
  variables <- levels(data$variable)
  first <- data[data$variable == variables[1], ]
  nodes <- plotly_nodes(first$x, first$y)
  common <- if (common_scale) scale_limits(data$value)
  heatmaps <- lapply(seq_along(variables), function(k) {
    values <- data$value[data$variable == variables[k]][nodes$rows]
    limits <- common %||% scale_limits(values)
    title <- if (common_scale) "value" else variables[k]
    heatmap <- surface_heatmap(nodes, values, title, limits)
    heatmap$visible <- k == 1L
    heatmap
  })
  ## the tooltips of each plane, those of the first one in the trace
  tooltips <- lapply(seq_along(variables), function(k) {
    tip_attributes(tips, units, tip_text(tips, units, texts[[k]]),
      highlight = axes[k]
    )
  })
  hover <- hover_trace(grid$pts, tooltips[[1]])
  traces <- c(heatmaps, extra, list(hover))
  ## the menu restyles the heatmaps and the tooltips, the last trace (null
  ## leaves the tooltips of the heatmaps out)
  restyled <- c(seq_along(heatmaps), length(traces)) - 1L
  blank <- rep(list(NULL), length(heatmaps))
  buttons <- lapply(seq_along(variables), function(k) {
    restyle <- list(
      visible = I(c(seq_along(variables) == k, TRUE)),
      hovertext = c(blank, list(tooltips[[k]]$hovertext))
    )
    if (!is.null(tips$glyphs)) {
      restyle$meta <- c(blank, list(tooltips[[k]]$meta))
    }
    list(
      method = "restyle", label = labels[k],
      args = list(restyle, I(restyled))
    )
  })
  layout <- gtm_layout(grid)
  layout$updatemenus <- list(list(
    name = "yasomi-components", type = "dropdown", active = 0L,
    buttons = buttons, x = 0, xanchor = "left", y = 1, yanchor = "bottom"
  ))
  plotly_figure(traces, layout)
}

#' Fade of the component planes of a GTM drawn in cells
#'
#' @param figure the component planes (see `components_plotly()`).
#' @param object a fitted GTM.
#' @param data the data of the display, whose `density` is the posterior
#'   mass around each unit, or `NULL` without the fade.
#' @returns The figure, whose cells are covered by white shapes, more
#'   opaque where the posterior mass is low (see `fade_alpha()`), for every
#'   variable of the menu.
#' @noRd
fade_cells <- function(figure, object, data) {
  if (is.null(data$density)) {
    return(figure)
  }
  grid <- object$model$grid
  density <- numeric(grid$size)
  density[data$unit] <- data$density
  cells <- grid_cells(grid)
  alpha <- fade_alpha(density)
  shapes <- polygon_shapes(
    cells, cells$unit, sprintf("rgba(255,255,255,%.3f)", alpha)
  )
  layout <- figure$x$layout
  layout$shapes <- c(layout$shapes, shapes)
  menu <- layout$updatemenus[[1]]
  menu$buttons <- lapply(menu$buttons, function(button) {
    button$args[[2]]$shapes <- c(button$args[[2]]$shapes, shapes)
    button
  })
  layout$updatemenus[[1]] <- menu
  figure$x$layout <- layout
  figure
}

#' Interactive posterior means of the observations of a GTM
#'
#' @param object a fitted GTM.
#' @param display the display (see `gtm_means_display()`).
#' @param options the options of the display (`new_data`, `colour_label`).
#' @param tips the tooltips of the units (see `unit_tips()`), for the
#'   glyphs of the prototypes.
#' @param groups `NULL` or the group of each unit.
#' @param link `NULL` or the linked observations (see `gtm_link()`).
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure: the background, the traces of the
#'   responsibilities drawn on a click (see `responsibility_traces()`), the
#'   posterior means, by level of `colour`, and their labels.
#' @noRd
gtm_means_plotly <- function(object, display, options, tips, groups, link,
                             call) {
  grid <- object$model$grid
  points <- display$data
  responsibilities <- gtm_responsibilities(
    object, options$new_data,
    call = call
  )$responsibilities
  n <- nrow(points)
  names <- tooltip_names(rownames(responsibilities), n)
  largest <- responsibilities[cbind(seq_len(n), points$unit)]
  text <- paste0(
    "<b>", names, "</b><br>unit ", points$unit, ", responsibility ",
    format_values(largest)
  )
  if ("group" %in% tips$parts && !is.null(groups)) {
    group <- groups[points$unit]
    grouped <- !is.na(group)
    text[grouped] <- paste0(
      text[grouped], ", group ", html_escape(format_values(group[grouped]))
    )
  }
  colour <- points$colour
  if ("value" %in% tips$parts && !is.null(colour)) {
    text <- paste0(
      text, "<br>", html_escape(options$colour_label), ": ",
      html_escape(format_values(colour))
    )
  }
  ## the colour bars of the background and of the responsibilities below
  ## the legend of the colours
  lower <- list(len = 0.45, y = 0, yanchor = "bottom")
  shapes <- NULL
  background <- if (!is.null(display$surface)) {
    bands <- magnification_contours(display$surface, "magnification",
      colours = list(list(0, field_greys()[1]), list(1, field_greys()[2]))
    )
    bands$colorbar <- c(bands$colorbar, lower)
    bands$meta <- list(gtm_role = "background")
    bands
  } else if (!is.null(display$cells)) {
    cells <- display$cells
    factors <- log10(cells$magnification[!duplicated(cells$unit)])
    limits <- scale_limits(factors)
    greys <- grDevices::colorRampPalette(field_greys())(256L)
    position <- (factors - limits[1]) / (limits[2] - limits[1])
    shapes <- polygon_shapes(
      cells, cells$unit, greys[1L + round(255 * position)]
    )
    ## an invisible trace carrying the colour bar of the cells
    bar <- hover_trace(grid$pts, list(hoverinfo = "skip"), list(
      values = factors, limits = limits, label = "magnification",
      colours = list(list(0, field_greys()[1]), list(1, field_greys()[2]))
    ))
    bar$marker$colorbar <- c(
      bar$marker$colorbar, log_ticks(10^factors), lower
    )
    bar$meta <- list(gtm_role = "background")
    bar
  } else {
    outline <- latent_outline(grid)
    shapes <- list(list(
      type = "path", layer = "below", line = list(color = "#B3B3B3"),
      path = paste0(
        "M", paste(sprintf("%.4f,%.4f", outline[, 1], outline[, 2]),
          collapse = "L"
        ), "Z"
      )
    ))
    NULL
  }
  ## the observations, by level of colour
  hover <- tip_attributes(tips, points$unit, text)
  subsets <- if (is.null(colour)) {
    list(list(rows = seq_len(n), colour = "#000000", name = NULL))
  } else if (is.numeric(colour)) {
    list(list(rows = seq_len(n), colour = colour, name = NULL))
  } else {
    level_groups(as.factor(colour))
  }
  observations <- lapply(subsets, function(subset) {
    rows <- subset$rows
    marker <- list(color = subset$colour, size = 7)
    if (is.numeric(subset$colour)) {
      marker <- c(marker, list(
        colorscale = colour_scale(), showscale = TRUE,
        colorbar = list(
          title = list(text = options$colour_label), len = 0.45, y = 1,
          yanchor = "top"
        )
      ))
    }
    trace <- list(
      type = "scatter", mode = "markers", x = points$x[rows],
      y = points$y[rows], marker = marker,
      hovertext = hover$hovertext[rows], hoverinfo = hover$hoverinfo,
      showlegend = !is.null(subset$name)
    )
    if (!is.null(subset$name)) {
      trace$name <- subset$name
    }
    if (!is.null(hover$customdata)) {
      trace$customdata <- hover$customdata[rows]
    }
    trace$meta <- hover$meta
    trace$meta$unit_of <- I(hover$meta$unit_of[rows])
    ## the observations of the points, for the responsibilities
    trace$meta$observations <- I(rows - 1L)
    if (!is.null(link)) {
      trace$key <- I(link$key[rows])
      trace$set <- link$group
    }
    trace
  })
  labels <- points$label
  label_trace <- if (!is.null(labels)) {
    shown <- !is.na(labels) & nzchar(labels)
    list(
      type = "scatter", mode = "text", x = points$x[shown],
      y = points$y[shown], text = labels[shown],
      textposition = "top center", textfont = list(size = 10),
      hoverinfo = "skip", showlegend = FALSE
    )
  }
  traces <- c(
    list(background), responsibility_traces(object, lower),
    observations, list(label_trace)
  )
  legend <- if (!is.null(colour) && !is.numeric(colour)) {
    options$colour_label
  }
  layout <- gtm_layout(grid, shapes, legend)
  layout$meta$responsibilities <- responsibility_meta(
    object, responsibilities, rownames(responsibilities)
  )
  ## the title, below the toolbar, names the observation drawn
  layout$title <- list(
    text = "Click an observation to draw its responsibilities", x = 0.01,
    xref = "container", xanchor = "left", y = 1, yref = "container",
    yanchor = "top", pad = list(t = 32), font = list(size = 13)
  )
  layout$margin <- list(t = 60)
  figure <- plotly_figure(traces, layout)
  htmlwidgets::onRender(figure, responsibility_script())
}

#' Traces of the responsibilities drawn on a click
#'
#' @param object a fitted GTM.
#' @param colorbar the position of the colour bar.
#' @returns Two hidden traces, marked by `meta$gtm_role`: the heatmap of the
#'   responsibilities (`"responsibilities"`), whose values the script
#'   computes, at the nodes of `responsibility_meta()`, and the posterior
#'   mean of the observation (`"mean"`).
#' @noRd
responsibility_traces <- function(object, colorbar) {
  nodes <- responsibility_nodes(object$model$grid)
  list(
    list(
      type = "heatmap", x = nodes$x, y = nodes$y,
      z = matrix(0, length(nodes$y), length(nodes$x)),
      colorscale = colour_scale(), zsmooth = "best", zmin = 0, zmax = 1,
      colorbar = c(list(title = list(text = "responsibility")), colorbar),
      hoverinfo = "skip", visible = FALSE,
      meta = list(gtm_role = "responsibilities")
    ),
    list(
      type = "scatter", mode = "markers", x = list(NA), y = list(NA),
      marker = mean_marker(), hoverinfo = "skip", showlegend = FALSE,
      visible = FALSE, meta = list(gtm_role = "mean")
    )
  )
}

#' Nodes of the responsibilities drawn on a click
#'
#' @param grid the prior structure.
#' @returns The nodes of the smooth surfaces (see `surface_grid()`), at
#'   half their density when they have at least six nodes per unit
#'   spacing (see `plotly_nodes()`).
#' @noRd
responsibility_nodes <- function(grid) {
  per_unit <- magnification_nodes(grid)
  if (per_unit >= 6) {
    per_unit <- per_unit %/% 2
  }
  surface_grid(grid, per_unit)
}

#' Responsibilities of the observations for the script of the page
#'
#' @param object a fitted GTM.
#' @param responsibilities the responsibilities (observations x units).
#' @param names `NULL` or the names of the observations.
#' @returns A list, the information of `inst/js/plotly-responsibilities.js`:
#'   `names` (escaped for HTML), and for each observation the `units`
#'   (from 0) of the responsibilities of at least a thousandth of the
#'   largest one, and their `values` (four significant digits); the latent
#'   points of the units (`centres`, in a vector, point by point, of
#'   `dimension` coordinates) and of the nodes of the heatmap (see
#'   `responsibility_traces()`): on a sphere, stored (`points`, in
#'   thousandths of `1 / scale`, continuing the map beyond its outline, see
#'   `sphere_unmap()`), on a flat map,
#'   computed from their coordinates with the `offset` of the latent space
#'   and `line`, the second coordinate of a line or ring; the `periods` of
#'   the axes (0 for none), `sd`, the standard deviation of the smoothing
#'   (see `latent_smooth()`), and `cutoff`, beyond which the units are left
#'   out.
#' @noRd
responsibility_meta <- function(object, responsibilities, names) {
  grid <- object$model$grid
  n <- nrow(responsibilities)
  kept <- lapply(seq_len(n), function(i) {
    row <- responsibilities[i, ]
    which(row >= 1e-3 * max(row))
  })
  meta <- list(
    names = tooltip_names(names, n),
    units = lapply(kept, function(units) I(units - 1L)),
    values = lapply(seq_len(n), function(i) {
      I(signif(responsibilities[i, kept[[i]]], 4))
    }),
    sd = 0.5, cutoff = 3
  )
  if (is_sphere(grid)) {
    ## on the sphere of the distances (see latent_smooth())
    nodes <- responsibility_nodes(grid)
    scale <- grid$diam / pi
    ## the points beyond the outline continue the map, under its mask
    points <- round(1000 * nodes$latent)
    return(c(meta, list(
      centres = I(as.vector(t(grid$sphere * scale))), dimension = 3L,
      points = I(as.vector(t(points))), scale = scale / 1000,
      periods = I(c(0, 0, 0))
    )))
  }
  lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  periods <- grid_periods(grid)
  c(meta, list(
    centres = I(as.vector(t(lattice))), dimension = 2L,
    offset = I(grid$pts[1, ] - lattice[1, ]),
    line = if (grid$ydim == 1L) lattice[1, 2],
    periods = I(ifelse(is.finite(periods), periods, 0))
  ))
}

#' Script of the responsibilities drawn on a click
#'
#' @returns The JavaScript function of `inst/js/plotly-responsibilities.js`,
#'   for [htmlwidgets::onRender()].
#' @noRd
responsibility_script <- function() {
  file <- system.file("js", "plotly-responsibilities.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
