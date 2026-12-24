## Interactive displays: som_plotly() draws the data of the displays of
## R/autoplot.R with plotly (in Suggests), with a few traces whatever the
## size of the map. Cells filled with the colours of a continuous scale are
## layout shapes (SVG paths), under invisible points at the centres of the
## units that carry the tooltips and the colour bar; the cells of the
## levels of a factor are filled scatter traces, one per level. The traces
## are written as plotly.js expects them (`plotly_figure()`): plotly R
## would recycle their attributes over the points, and a per-point
## `hoverinfo = "skip"` of the outlines hides the tooltips of the units.
## plotly.js writes only text in its tooltips: when they show the
## prototypes as glyphs, a script (inst/js/plotly-tooltips.js, attached by
## htmlwidgets::onRender()) draws them in a box of its own.

#' Interactive displays of a self-organising map
#'
#' `som_plotly()` draws the displays of a fitted map as interactive plotly
#' figures, which can be zoomed, panned and saved, and whose tooltips
#' describe the units. It also draws the u-matrix as a landscape in three
#' dimensions.
#'
#' The displays and their arguments are those of [autoplot.som_fit()],
#' which returns ggplot objects. The displays on the grid are `"hits"`,
#' `"u_matrix"`, `"components"`, `"prototypes"`, `"data"` and `"labels"`.
#' They are built from their data (see [fortify.som_fit()]), as are
#' `"projection"` and `"mds"`, with a few traces whatever the size of the
#' map: the cells filled with the colours of a numerical scale are drawn as
#' layout shapes, under invisible points at the centres of the units, which
#' carry the tooltips and the colour bar; the cells of the levels of a
#' factor form one trace per level, which a click on the legend shows or
#' hides; the bars of a variable form one trace too, and the lines and the
#' stars of the glyphs a single trace. The `"training"` and `"weights"`
#' displays are converted from [autoplot.som_fit()] by
#' [plotly::ggplotly()], which needs ggplot2.
#'
#' The `"components"` display shows one plane at a time, chosen in a menu.
#' The planes are those of [autoplot.som_fit()]: the variables, or the
#' planes of `planes` evaluated in `data`. A numerical plane has its own
#' colour scale, or a scale common to all the numerical planes when
#' `common_scale` is `TRUE`. A factor is drawn as its bars or its main
#' level, as `form` chooses, with a colour bar of one band per level. With
#' `form = "smooth"`, the numerical planes are heatmaps of their smooth
#' surfaces, as those of a GTM, and cannot be mixed with factors.
#'
#' The `"prototypes"` and `"data"` displays highlight a variable (or a
#' level of a factor) across their glyphs, to compare it between the units.
#' It is chosen in the menu above the map, whose list shows each variable
#' under the pointer until the pointer leaves it, or, for bars, by the
#' legend: hovering an item shows its variable, a click chooses it and a
#' second click goes back to none. The lines and the stars are dimmed and
#' the vertices of the variable marked in colour, with a segment from the
#' centre of the star or from the bottom of the profile (a dot for each
#' observation of `"data"`); the bars of the other variables are dimmed.
#' The tooltips give the value of the variable, or the mean and the range
#' of the observations of the unit, and highlight it on their glyphs.
#'
#' The buttons above the map, on the right, switch the glyphs of the
#' `"prototypes"` and `"data"` displays: lines, stars and bars for the
#' prototypes or other values of the units, bars, lines and stars for the
#' counts of the levels of a factor, lines and stars for numerical
#' observations. `glyph` chooses the glyphs and their order, the first one
#' shown; a single glyph leaves the buttons out. The tooltips draw the glyph
#' shown, and the highlight of a variable follows it.
#'
#' The tooltip of a unit gives its index and its number of observations,
#' and the parts chosen by `tooltip`:
#'
#' * `"observations"`: the names of its first four observations;
#' * `"group"`: its group, when `borders` is given;
#' * `"value"`: the value displayed (`fill`, the distance of the u-matrix,
#'   the component, the counts of the levels of a factor in `values`);
#' * `"glyph"`: its prototype drawn as a glyph, for vector data, `glyph`
#'   choosing it as in [autoplot.som_fit()], a star by default (a radar,
#'   turning anticlockwise from the right, or clockwise from the top when
#'   `clock` is `TRUE`), a profile over parallel axes (`"lines"`) or bars.
#'   Each variable is rescaled to the range of the prototypes (all the
#'   variables together when `global_scale` is `TRUE`); the dashed line is
#'   the mean of the prototypes, the variables are named when there are at
#'   most eight of them, and the component planes highlight the variable
#'   shown, in colour. The `"prototypes"` and `"data"` displays draw instead the
#'   glyphs of the unit as they do, larger and rescaled as them: its
#'   prototype or its row of `values`, its observations, or the counts of
#'   the levels of a factor, the dashed line being their mean over all the
#'   units. `glyph_size` sets the size of the glyphs. A glyph of a prototype
#'   draws at most 100 variables: on a map of more variables, such as
#'   documents, the component planes draw the glyphs of the variables of
#'   their planes, and the other displays leave the glyph out;
#' * `"data"`: with `"glyph"`, the glyph of the prototype also draws the
#'   observations of the unit, lighter and behind it (ticks across the
#'   bars), to show how much they spread around it: at most 50 of them,
#'   evenly spread among them, rescaled with the prototypes to the range of
#'   the observations. Those of a map of [reduced_data()] are their
#'   projections on its principal axes, in the original variables as the
#'   prototypes. It needs the training data (`keep_data = TRUE` in
#'   [fit()]); the figure holds the observations once, whatever the number
#'   of its points in each unit. The `"data"` display and the
#'   `"prototypes"` display of other `values` ignore it: the glyphs of the
#'   `"data"` display are the observations already;
#' * `"prototype"`: the values of the first eight variables of its
#'   prototype, for vector data.
#'
#' The observations of the `"surface"` display have tooltips too: their
#' name and unit, `values`, and the prototype of their unit.
#'
#' The `"surface"` display draws the smooth u-matrix of [distance_surface()]
#' (of width `sigma`) as a landscape: the groups of similar units lie in
#' valleys, and ridges separate them, in the spirit of the topographic maps
#' of Thrun et al. (2016). The surface is coloured by the u-matrix on the
#' viridis scale, as the u-matrix of [autoplot()][autoplot.som_fit()], with
#' contour lines at the levels of the bands of its smooth form; it is grey,
#' from light valleys to dark ridges, when the observations are coloured by
#' numbers, which take the viridis scale. Each training observation is a
#' point on the surface, spread with the other observations of its unit
#' around the position of the unit, and coloured by `values` when they are
#' given: one value per training observation, numerical or a factor (a
#' character or logical vector is turned into a factor). On a sphere (see
#' [som_sphere()]), the surface is a globe without relief, whose centre
#' faces the viewer, its north upwards, as on the map of the sphere (see
#' [with_projection()]): the u-matrix of its units is smoothed over the
#' sphere by a Gaussian kernel, whose standard deviation is 0.4 times the
#' mean distance between neighbouring units. On a cylinder or a torus (see
#' the argument `wrap` of [som_grid()]), the surface is rolled into a tube
#' or a torus without relief, and the smooth u-matrix continues across the
#' edges of the flat displays (see the section "Rings, cylinders and
#' tori"). [som_rgl()] can raise their relief.
#'
#' plotly.js adds several megabytes to each HTML page that embeds such a
#' figure.
#'
#' @section Linked views:
#' `link` links the map with other views of the training observations, in
#' an HTML page or an R Markdown document, without shiny: other plotly
#' figures, tables of DT, maps of leaflet, or any widget that supports
#' crosstalk. It is a [crosstalk::SharedData] object with one row per
#' training observation, in their order, whose keys identify the
#' observations, shared with the other views. Selecting units with the box
#' or the lasso of the figure selects their observations in the other
#' views; the observations selected, in any view, are marked by red dots in
#' their units, and the box disappears once the selection is made. A double
#' click on the map clears the selection, as does the button "Clear the
#' selection" of its toolbar (an eraser). With `borders` or `edit_groups`, a
#' menu below the map selects the observations of a whole group, such as a
#' super-cluster (its item "no group" clears the selection), and shows the
#' group selected. On the displays on the grid, the observations are
#' invisible points spread around their units; on `"projection"`, they are
#' its points, and on `"surface"`, its points too, selected by a click
#' (plotly has no box in three dimensions). `"mds"`, `"training"` and
#' `"weights"`, which do not draw the observations, ignore `link`. The
#' figure can change the options of the selection with
#' [plotly::highlight()].
#'
#' Other plotly figures linked with [plotly::highlight()] keep the box of
#' their selection (plotly.js 2) and send it again whenever the selection
#' changes in another view: two of them, with axes, can freeze the page
#' when selections alternate between them (geographic maps keep no box).
#' Their points outside the box are faded, also when the selection changes
#' elsewhere, unless their traces have `unselected = list(marker =
#' list(opacity = 1))`.
#'
#' @section Description of the selected observations:
#' The `"selection"` display, which needs `link`, is a figure of its own,
#' placed in the page next to the views of the observations (for instance
#' with [crosstalk::bscols()]). It draws the test values of the variables
#' in the selected observations against all of them, as [describe_units()]
#' computes them for a group of observations: the numerical variables, and
#' the indicators of the levels of the categorical ones, sorted by test
#' value, with lines at -2 and 2. It draws them again whenever the
#' selection of the observations changes in any view of the group of
#' `link`: the map itself, another figure, a table, the menu of the groups.
#' The weights of the map are those of the observations. The variables are
#' embedded in the page, which computes the test values without R.
#'
#' @section Groups defined by hand:
#' `edit_groups = TRUE` adds to the displays on the grid an editor of
#' groups of units, on the left of the map, which runs in the page without
#' R: groups made by hand, for instance to correct super-clusters or to
#' delimit regions of the map. The editor starts from the groups of
#' `borders`, or from none. Units selected with the box or the lasso make a
#' new group, are added to the group checked in the list, or are removed
#' from their groups; the groups checked are merged or deleted, and the
#' list renames them and changes their colours. The borders, the markers of
#' the colours of the groups at the units, the tooltips and, with `link`,
#' the menu of the groups follow the changes. "Reset" goes back to the
#' groups the editor started from. "Copy R code" copies the group of each
#' unit, a vector with `NA` for the units of no group, to give to
#' [super_cluster()] as `clusters`, to `borders`, or to [describe_units()];
#' "CSV" downloads it as a file. The groups are lost when the page is
#' closed. The hits are then not filled by groups, and the borders are those
#' of the editor.
#'
#' @section Rings, cylinders and tori:
#' The edges of the drawing of a ring, a cylinder or a torus (see the
#' argument `wrap` of [som_grid()]) cut the map at an arbitrary place,
#' which [with_shift()] moves before the figure is built. The displays on
#' the grid of such a map move it in the page too: the first of two
#' buttons added to the toolbar turns a rotation mode on and off, in which
#' dragging the map, with the mouse or a finger, moves its units around
#' the directions in which it wraps, by whole columns and rows, as
#' [with_shift()] does; the second one takes the map back to the figure.
#' Every element follows its units: the cells, the glyphs, the borders,
#' the labels, the observations of a linked map, the groups of the editor
#' and the variable highlighted on the glyphs. A hexagonal cylinder that
#' wraps vertically moves by two rows, as its rows alternate. The smooth
#' u-matrix and the smooth component planes, computed between the units of
#' the figure, do not rotate.
#'
#' @section Animation of the training:
#' With `animate = TRUE`, the `"projection"` display replays the training
#' of a map fitted with `keep_history = TRUE` (see [fit()]): the prototypes
#' of each assignment and the edges between neighbouring units, projected
#' onto the same plane as the map fitted, the observations staying in
#' place. A slider below the plot chooses the assignment, whose radius it
#' writes, and two buttons play the training from its start and pause it,
#' each assignment shown for `frame_duration` milliseconds (100 by
#' default). The figure opens on the map fitted. A large initial radius
#' shows the map contracting towards the centre of the data, then
#' unfolding as the radius decreases (see the measure `"spread"` of
#' [training_quality()]).
#'
#' @section Touch screens:
#' plotly is designed for a mouse. On a touch screen, a tap shows the
#' tooltip of the unit (or of the point) under the finger, and a tap on the
#' tooltip, a second tap on the unit, or a tap out of the figure, hides it.
#' On a linked map, the tap also adds the observations of the unit to the
#' selection, or removes them when they are all selected, and selects or
#' unselects the unit in the editor of the groups. On a phone or a tablet (a
#' device whose main pointer is a finger), a swipe over the figures in two
#' dimensions scrolls the page, and two fingers zoom and move them (the
#' point between the fingers stays between them): the zoom, the pan and the
#' box selection of the toolbar act for one gesture, and a double tap resets
#' the axes; the drop-down menus become the selection lists of the system,
#' above the figure (the menus of the variables of the component planes, of
#' the groups of a linked map and of the variable highlighted on the
#' glyphs); the buttons of the editor are larger. On such a device, a
#' figure narrower than 500 pixels (a phone held upright) has a compact
#' layout, so that the map takes the whole width: its legend and colour
#' bars are horizontal, below the plot, the maps lose their left margin and
#' the editor of the groups moves below the figure; the figure takes back
#' its layout when it widens. Nothing changes with a mouse. The scenes in
#' three dimensions keep the gestures of plotly.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param type the display: one of the displays of [autoplot.som_fit()],
#'   `"surface"` (see Details) or `"selection"` (see the section
#'   "Description of the selected observations").
#' @param fill,form,variables,planes,data,common_scale,order,smoothing
#'   the options of the displays (see [autoplot.som_fit()]).
#' @param radius,borders the options of the displays (see
#'   [autoplot.som_fit()]).
#' @param sigma the width of the kernel of the gradient fields and of the
#'   smooth u-matrix, also that of `"surface"` (see [autoplot.som_fit()]).
#' @param neighbourhood the kernel of the gradient fields (see
#'   [autoplot.som_fit()]).
#' @param glyph,global_scale,clock the glyphs of the displays (see
#'   [autoplot.som_fit()]), and of the tooltips, stars by default on the
#'   displays without glyphs (see Details). The `"prototypes"` and `"data"`
#'   displays take several glyphs, switched by buttons (see Details), every
#'   glyph available by default.
#' @param values for `"surface"`: `NULL` (default) or the values used to
#'   colour the observations, one per training observation. For
#'   `"selection"`: `NULL` (default) for the training variables of a map of
#'   vector data, in their original units, or the variables described, as
#'   the `data` of [describe_units()]. For `"prototypes"`, `"data"` and
#'   `"labels"`, see [autoplot.som_fit()]. The other displays do not use
#'   it: they do not draw the observations over their cells, as those of
#'   [autoplot.som_fit()] do; `"surface"` draws them on the landscape.
#' @param link `NULL` (default) or a [crosstalk::SharedData] object, with
#'   one row per training observation, that links the map with other views
#'   of the observations (see the section "Linked views").
#' @param edit_groups whether to add an editor of groups of units to the
#'   displays on the grid (see the section "Groups defined by hand").
#' @param animate whether the `"projection"` display replays the training
#'   of a map fitted with `keep_history = TRUE` (see the section "Animation
#'   of the training"); `FALSE` by default.
#' @param frame_duration the time for which the animation shows each
#'   assignment, in milliseconds, 100 by default, the movement from one to
#'   the next taking 60% of it.
#' @param tooltip the parts of the tooltips of the units, among
#'   `"observations"`, `"group"`, `"value"`, `"glyph"`, `"data"` and
#'   `"prototype"` (see Details); `NULL` or `character()` for the index and
#'   the number of observations of the units only.
#' @param glyph_size the width of the glyphs of the tooltips, in pixels
#'   (the diameter of the stars), 120 by default.
#' @param ... arguments of the methods; not used by the method for fitted
#'   maps.
#' @returns A plotly figure (an htmlwidget, see [plotly::plot_ly()]).
#' @references Thrun, M. C., Lerch, F., Lötsch, J. and Ultsch, A. (2016)
#'   Visualization and 3D printing of multivariate data of biomarkers, in:
#'   *International Conference in Central Europe on Computer Graphics,
#'   Visualization and Computer Vision (WSCG)*, Plzen.
#' @seealso [autoplot.som_fit()] for the static displays,
#'   [som_plotly.som_super_cluster()] for the displays of super-clusters,
#'   with a slider of their number.
#' @family graphical tools
#' @examplesIf requireNamespace("plotly", quietly = TRUE)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#'
#' clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
#' som_plotly(map, fill = factor(clusters))
#' som_plotly(map, type = "u_matrix", borders = clusters)
#' som_plotly(map, type = "components")
#' som_plotly(map, tooltip = c("observations", "prototype"))
#' som_plotly(map, type = "u_matrix", glyph = "bars", glyph_size = 200)
#' som_plotly(map, type = "surface", values = iris$Species)
#'
#' # the training replayed
#' trained <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X,
#'   keep_history = TRUE
#' )
#' som_plotly(trained, type = "projection", animate = TRUE)
#' @examplesIf rlang::is_installed(c("plotly", "crosstalk"))
#'
#' # the map linked with a scatter plot of the flowers
#' flowers <- crosstalk::SharedData$new(iris, group = "flowers")
#' scatter <- plotly::plot_ly(flowers,
#'   x = ~Petal.Length, y = ~Petal.Width, color = ~Species,
#'   type = "scatter", mode = "markers"
#' ) |>
#'   plotly::highlight(on = "plotly_selected", off = "plotly_deselect")
#' linked <- crosstalk::bscols(som_plotly(map, link = flowers), scatter)
#' # a page of both views: printing it opens the viewer or the browser
#' if (interactive()) linked
#' @export
som_plotly <- function(object, ...) {
  UseMethod("som_plotly")
}

#' @rdname som_plotly
#' @export
som_plotly.som_fit <- function(object,
                               type = c(
                                 "hits", "u_matrix", "components",
                                 "prototypes", "data", "labels",
                                 "projection", "mds", "training",
                                 "smoothed_hits", "p_matrix",
                                 "u_star_matrix", "gradient", "weights",
                                 "surface", "selection"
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
                               animate = FALSE,
                               frame_duration = 100,
                               tooltip = c(
                                 "observations", "group", "value", "glyph"
                               ),
                               glyph_size = 120,
                               ...) {
  rlang::check_dots_empty()
  ## the labels must be taken before the arguments are evaluated
  fill_label <- argument_label(rlang::enquo(fill))
  values_label <- argument_label(rlang::enquo(values))
  type <- match.arg(type)
  given <- given_arguments(c(
    display_arguments(), "link", "edit_groups", "animate",
    "frame_duration", "tooltip", "glyph_size"
  ))
  tooltip <- tooltip_parts(tooltip)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  options <- list(
    fill = fill, form = form, variables = variables, planes = planes,
    data = data, common_scale = common_scale, order = order,
    values = values, glyph = glyph, global_scale = global_scale,
    clock = clock, smoothing = smoothing, radius = radius, sigma = sigma,
    neighbourhood = neighbourhood, borders = borders, link = link,
    edit_groups = edit_groups, animate = animate,
    frame_duration = frame_duration, tooltip = tooltip,
    glyph_size = glyph_size, fill_label = fill_label,
    values_label = values_label
  )
  with_touch(plotly_display(object, type, options, given))
}

#' Interactive display of a fitted map
#'
#' @param object a fitted map.
#' @param type the display.
#' @param options a list of the arguments of `som_plotly.som_fit()`, plus
#'   the labels of the `fill` and `values` arguments, and the partitions of
#'   the units of the displays of super-clusters (`partitions`, see
#'   `super_cluster_partitions()`), whose first partition is in `borders`.
#'   `partitions$fill` tells whether the cells of the hits are coloured by
#'   partition.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure.
#' @noRd
plotly_display <- function(object, type, options, given,
                           call = rlang::caller_env()) {
  converted <- type %in% c("training", "weights")
  ## the arguments of the tooltips; those of the glyphs are already used
  ## by the displays of glyphs
  extra <- if (type %in% c("prototypes", "data")) {
    c("tooltip", "glyph_size")
  } else if (!converted) {
    c("tooltip", "glyph", "glyph_size", "global_scale", "clock")
  }
  ## the displays that draw the observations, which link them
  linked <- !type %in% c("mds", "training", "weights")
  if (linked) {
    extra <- c(extra, "link")
  }
  ## the displays on the grid, whose groups can be edited
  editable <- "borders" %in% display_used(type)
  if (editable) {
    extra <- c(extra, "edit_groups")
  }
  ## the projection, which animates the training
  if (type == "projection") {
    extra <- c(extra, "animate", "frame_duration")
  }
  if (type == "selection") {
    check_som_fit(object, arg = "object", call = call)
    warn_unused_arguments(type, given, call, "link")
    return(selection_plotly(object, options$values, options$link, call))
  }
  if (type == "surface") {
    check_som_fit(object, arg = "object", call = call)
    warn_unused_arguments(type, given, call, extra)
    link <- linked_observations(object, options$link, call)
    tips <- unit_tips(object, options, given, call = call)
    figure <- surface_plotly(
      object, options$values, options$values_label, tips, call, link,
      surface_sigma(options$sigma, call)
    )
    figure <- with_link(figure, link, three_d = TRUE)
    return(with_tooltip_script(figure, tips))
  }
  glyphs <- type %in% c("prototypes", "data")
  if (glyphs) {
    chosen <- glyph_options(options, given, call)
    options <- chosen$options
    given <- chosen$given
  }
  display <- som_fit_display(object, type, options, given, call, extra,
    overlay = FALSE
  )
  if (converted) {
    rlang::check_installed("ggplot2",
      reason = "to convert the displays drawn by `autoplot()`."
    )
    return(plotly::ggplotly(display$draw()))
  }
  grid <- object$model$grid
  size <- grid$size
  link <- if (linked) linked_observations(object, options$link, call)
  used <- display_used(type)
  edit <- FALSE
  if (editable) {
    check_flag(options$edit_groups, arg = "edit_groups", call = call)
    edit <- options$edit_groups
  }
  groups <- if ("borders" %in% used && !is.null(options$borders)) {
    check_unit_values(options$borders, size, arg = "borders", call = call)
  }
  fill <- if ("fill" %in% used && !is.null(options$fill)) {
    check_unit_values(options$fill, size, arg = "fill", call = call)
  }
  ## the tooltips of the displays of glyphs draw the glyphs of the units
  drawn <- NULL
  if (glyphs) {
    displays <- glyph_alternatives(
      object, type, display, options, given, chosen$glyphs, call
    )
    drawn <- display
    drawn$glyphs <- vapply(displays, `[[`, "", "glyph")
  }
  tips <- unit_tips(object, options, given, groups, call,
    drawn = drawn, shown = shown_variables(type, display, size)
  )
  ## the form of the u-matrix (the gradient fields have their own)
  form <- if (type == "u_matrix") {
    match.arg(options$form, c("mean", "full", "smooth", "polygon"))
  }
  partitions <- options$partitions
  figure <- switch(type,
    ## the editor colours the groups itself
    hits = hits_plotly(
      object, display$data, fill, options$fill_label, tips,
      if (!edit) partitions
    ),
    u_matrix = u_matrix_plotly(object, display, form, tips),
    smoothed_hits = ,
    p_matrix = ,
    u_star_matrix = density_plotly(object, display, tips),
    gradient = gradient_plotly(object, display, tips),
    components = components_plotly(
      object, display, options$common_scale, tips, call
    ),
    prototypes = ,
    data = glyphs_plotly(object, displays, tips),
    labels = labels_plotly(object, display, tips),
    projection = projection_plotly(object, display, tips, link,
      animate = check_animation(
        object, options$animate %||% FALSE, call,
        options$frame_duration %||% 100
      ),
      duration = options$frame_duration %||% 100
    ),
    mds = mds_plotly(object, display, fill, options$fill_label, tips)
  )
  if (edit) {
    ## the colours of the super-clusters of the partition shown
    colours <- if (!is.null(partitions$colours)) {
      partitions$colours[[partitions$start]]
    }
    figure$x$data <- c(figure$x$data, group_editor_traces(
      grid, groups, colours, "group" %in% tips$parts
    ))
  } else if (editable) {
    borders <- if (is.null(partitions)) {
      list(borders_trace(grid, groups, display$outline))
    } else {
      partition_traces(lapply(partitions$clusters, function(cluster) {
        list(borders_trace(grid, cluster, display$outline))
      }), partitions$start)
    }
    figure$x$data <- c(figure$x$data, compact_list(borders))
  }
  slider <- length(partitions$k) > 1L
  menu <- FALSE
  if (!is.null(link) && type != "projection") {
    ## the cells of the units are smaller on the full u-matrix
    radius <- if (identical(form, "full")) 0.2 else 0.35
    positions <- spread_positions(unname(object$unit), grid$pts, radius)
    linked <- link_trace(positions, link)
    ## the units of the observations: a tap on a unit selects them (see
    ## with_touch()), and they give their groups when the slider or the
    ## editor changes them
    linked$meta <- list(units = I(unname(object$unit)))
    if (!is.null(groups) || edit) {
      ## the group of each observation, selected by the menu of the groups
      unit_groups <- groups %||% rep(NA, size)
      linked$meta$groups <- I(format_values(unit_groups)[object$unit])
      figure <- with_group_menu(figure, unit_groups)
      menu <- TRUE
    }
    figure$x$data <- c(figure$x$data, list(linked))
  }
  ## the script of the groups, whose changes the slider and the editor make
  if (menu || slider || edit) {
    figure <- htmlwidgets::onRender(figure, group_script())
  }
  if (slider) {
    figure <- with_partition_slider(
      figure, partitions, !is.null(link),
      script = !edit
    )
  }
  if (edit) {
    figure <- with_group_editor(figure)
  }
  figure <- with_link(figure, link)
  ## the displays on the grid of a ring, a cylinder or a torus rotate,
  ## but the smooth u-matrix and the smooth planes, drawn over the units
  ## only
  if (editable && !identical(form, "smooth") && !isTRUE(display$smooth)) {
    figure <- with_rotation(figure, grid)
  }
  with_tooltip_script(figure, tips)
}


#' Interactive hit map
#'
#' @param object a fitted map.
#' @param cells the data of the hit map (see `hits_display()`).
#' @param fill `NULL` or the values of the units.
#' @param fill_label the title of the scale of `fill`.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param partitions `NULL` or the partitions of the units (see
#'   `plotly_display()`), which colour the cells when their `fill` is `TRUE`
#'   (with the title `fill_label`).
#' @returns A plotly figure, without the borders of the groups (see
#'   `plotly_display()`).
#' @noRd
hits_plotly <- function(object, cells, fill, fill_label, tips,
                        partitions = NULL) {
  grid <- object$model$grid
  units <- seq_len(grid$size)
  traces <- list(outline_trace(grid_cells(grid)))
  shapes <- NULL
  scale <- NULL
  value <- NULL
  legend <- if (is.factor(fill)) fill_label
  if (isTRUE(partitions$fill)) {
    ## the tooltips give the super-cluster as the group
    traces <- c(traces, partition_traces(
      Map(function(cluster, colours) {
        level_traces(cells, factor(cluster)[cells$unit], colours)
      }, partitions$clusters, partitions$colours %||% list(NULL)),
      partitions$start
    ))
    legend <- fill_label
  } else if (is.null(fill)) {
    traces <- c(traces, list(filled_trace(cells, "#333333")))
  } else {
    value <- fill_value(fill, fill_label)
    if (is.numeric(fill)) {
      ## the scale of the cells drawn, as in ggplot2
      limits <- scale_limits(cells$fill)
      first <- !duplicated(cells$unit)
      shapes <- polygon_shapes(
        cells, cells$unit, scale_colours(cells$fill[first], limits)
      )
      scale <- list(values = fill, limits = limits, label = fill_label)
    } else {
      traces <- c(traces, level_traces(cells, cells$fill))
    }
  }
  hover <- tip_attributes(tips, units, tip_text(tips, units, value))
  traces <- c(traces, list(
    hover_trace(grid$pts, hover, scale)
  ))
  plotly_figure(traces, map_layout(shapes, legend))
}

#' Interactive u-matrix
#'
#' The smooth u-matrix of a sphere is drawn over the whole rectangle around
#' its map, under a white mask with a hole of the shape of the map: plotly
#' draws the nodes outside the map, missing, as a staircase.
#'
#' The full u-matrix of a ring, a cylinder or a torus draws each value
#' between neighbours at all its copies along the periods of the map that
#' fall within the frame of its units widened by half a spacing (see
#' `u_matrix()`), some of them next to none of the two units. The cells of
#' these values and their tooltips are drawn again in this way when the map
#' rotates (`layout$meta$periodic` gives the margins of the frame, see
#' `with_rotation()`). The cells are shapes named `"yasomi-periodic"`, and
#' the tooltips are the points without unit of a trace whose
#' `meta$periodic` is `TRUE`.
#'
#' @param object a fitted map.
#' @param display the display of the u-matrix (see `distances_display()`).
#' @param form the form of the u-matrix.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure, without the borders of the groups.
#' @noRd
u_matrix_plotly <- function(object, display, form, tips) {
  data <- display$data
  um <- u_matrix(object, form = if (form == "full") "full" else "mean")
  text <- u_matrix_text(um, tips)
  if (form == "smooth") {
    shapes <- NULL
    contours <- list(coloring = "fill", showlines = FALSE)
    levels <- list(ncontours = 10L)
    if (!is.null(display$outline)) {
      ## the levels of the values on the map, as in autoplot()
      data <- display$surface[c("x", "y", "distance")]
      shapes <- list(outline_mask(display$outline))
      breaks <- pretty(range(data$distance[display$surface$inside]), 10)
      contours <- c(contours, list(
        start = breaks[1], end = breaks[length(breaks)],
        size = breaks[2] - breaks[1]
      ))
      levels <- list(
        autocontour = FALSE, zmin = breaks[1], zmax = breaks[length(breaks)]
      )
    }
    surface <- surface_matrix(data)
    traces <- list(c(
      list(
        type = "contour", x = surface$x, y = surface$y, z = surface$z,
        colorscale = colour_scale()
      ),
      levels,
      list(
        contours = contours,
        colorbar = list(title = list(text = "distance")), hoverinfo = "skip"
      )
    ))
    scale <- NULL
  } else {
    traces <- list()
    limits <- scale_limits(data$distance)
    first <- !duplicated(data$cell)
    shapes <- polygon_shapes(
      data, data$cell, scale_colours(data$distance[first], limits)
    )
    scale <- list(values = um$distance, limits = limits, label = "distance")
  }
  hover <- tip_attributes(tips, um$unit, text)
  hover <- hover_trace(cbind(um$x, um$y), hover, scale)
  grid <- object$model$grid
  periodic <- form == "full" && is_wrapped(grid) && !is_sphere(grid)
  if (periodic) {
    between <- is.na(data$unit[first])
    shapes[between] <- lapply(shapes[between], function(shape) {
      c(shape, list(name = "yasomi-periodic"))
    })
    hover$meta$periodic <- TRUE
  }
  figure <- plotly_figure(c(traces, list(hover)), map_layout(shapes))
  if (periodic) {
    ## the margins of u_matrix()
    height <- if (grid$topology == "hexagonal") sqrt(3) / 2 else 1
    figure$x$layout$meta$periodic <- list(margin = I(c(0.5, height / 2)))
  }
  figure
}

#' Interactive display of the density of the data on the map
#'
#' The smoothed data histogram, the P-matrix and the U*-matrix: the cells
#' of the units, coloured by their values, are layout shapes, under a trace
#' of invisible points at the units, which carries the tooltips and the
#' colour bar.
#'
#' @param object a fitted map.
#' @param display the display (see `density_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure.
#' @noRd
density_plotly <- function(object, display, tips) {
  grid <- object$model$grid
  units <- seq_len(grid$size)
  values <- display$values
  cells <- display$data
  first <- !duplicated(cells$unit)
  limits <- scale_limits(values)
  shapes <- polygon_shapes(
    cells, cells$unit, scale_colours(values[cells$unit[first]], limits)
  )
  hover <- tip_attributes(
    tips, units,
    tip_text(tips, units, fill_value(values, display$label))
  )
  scale <- list(values = values, limits = limits, label = display$label)
  plotly_figure(
    list(hover_trace(grid$pts, hover, scale)), map_layout(shapes)
  )
}

#' White mask around the map of a sphere
#'
#' @param outline the outline of the map (see `sphere_outline()`).
#' @returns A plotly shape: a rectangle one unit larger than the map on
#'   each side, with a hole of the shape of the map (even-odd rule), drawn
#'   above the traces.
#' @noRd
outline_mask <- function(outline) {
  x <- range(outline[, 1]) + c(-1, 1)
  y <- range(outline[, 2]) + c(-1, 1)
  hole <- paste0(
    "M", paste(sprintf("%.4f,%.4f", outline[, 1], outline[, 2]),
      collapse = "L"
    ), "Z"
  )
  list(
    type = "path", layer = "above", fillrule = "evenodd",
    fillcolor = "#FFFFFF", line = list(width = 0),
    path = paste0(
      sprintf("M%.4f,%.4fH%.4fV%.4fH%.4fZ", x[1], y[1], x[2], y[2], x[1]),
      hole
    )
  )
}

#' Interactive component planes
#'
#' The planes are shown one at a time, chosen in a menu whose buttons
#' change the shapes of the layout and the values, the colour bar and the
#' tooltips of the points of the tooltips, the first trace. The cells of a
#' numerical plane are filled with the colours of its scale; a factor is
#' drawn as `autoplot()` draws it, by the outlines of all the cells and its
#' main level in each unit or its bars, filled with the colours of its
#' levels, which a colour bar of one band per level names. All of them are
#' shapes, one polygon each, so that the rotation moves them (see
#' `with_rotation()`). Smooth planes are heatmaps (see
#' `smooth_planes_plotly()`), which do not rotate, and they cannot be
#' mixed with factors.
#'
#' @param object a fitted map.
#' @param display the display of the component planes (see
#'   `components_display()`).
#' @param common_scale whether the numerical planes share a scale.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param call the environment of the call, for the error messages.
#' @param planes the values of the planes in the tooltips (see
#'   `plane_tips()`).
#' @returns A plotly figure, without the borders of the groups.
#' @noRd
components_plotly <- function(object, display, common_scale, tips,
                              call = rlang::caller_env(),
                              planes = plane_tips(
                                display, object$model$grid$size
                              )) {
  data <- display$data
  grid <- object$model$grid
  units <- seq_len(grid$size)
  labels <- vapply(planes, `[[`, "", "label")
  kinds <- vapply(planes, `[[`, "", "kind")
  ## the variables highlighted on the glyphs of the tooltips
  axes <- match(labels, tips$variables %||% original_variable_names(object))
  if (isTRUE(display$smooth)) {
    if (any(kinds != "value")) {
      cli::cli_abort(
        c("The smooth planes of {.fn som_plotly} are numerical only",
          "x" = "The planes include factors.",
          "i" = "Draw the planes in cells ({.code form = \"cells\"}), or
                 the factors in a figure of their own."
        ),
        class = "yasomi_error_unsupported", call = call
      )
    }
    return(smooth_planes_plotly(
      grid, data, lapply(planes, `[[`, "value"), axes, common_scale, tips
    ))
  }
  numerical <- data$variable %in% labels[kinds == "value"]
  common <- if (common_scale) scale_limits(data$value[numerical])
  cells <- grid_cells(grid)
  views <- Map(function(plane, axis) {
    pieces <- data[data$variable == plane$label, ]
    view <- if (plane$kind == "value") {
      first <- !duplicated(pieces$unit)
      values <- rep(NA_real_, grid$size)
      values[pieces$unit[first]] <- pieces$value[first]
      limits <- if (common_scale) common else scale_limits(values)
      list(
        shapes = polygon_shapes(
          pieces, pieces$unit, scale_colours(pieces$value[first], limits)
        ),
        scale = list(
          values = values, limits = limits,
          label = if (common_scale) "value" else plane$label
        )
      )
    } else {
      level_view(pieces, plane, cells, grid$size)
    }
    view$hover <- tip_attributes(tips, units,
      tip_text(tips, units, plane$value),
      highlight = axis
    )
    view
  }, planes, axes)
  ## the colour scales and their ticks change only with factors
  factors <- any(kinds != "value")
  buttons <- Map(function(view, label) {
    scale <- view$scale
    restyle <- list(
      hovertext = list(view$hover$hovertext),
      marker.color = list(scale$values),
      marker.cmin = scale$limits[1],
      marker.cmax = scale$limits[2],
      marker.colorbar.title.text = scale$label
    )
    if (factors) {
      restyle$marker.colorscale <- list(scale$colours %||% colour_scale())
      restyle$marker.colorbar.tickmode <- if (is.null(scale$ticks)) {
        "auto"
      } else {
        "array"
      }
      if (!is.null(scale$ticks)) {
        restyle$marker.colorbar.tickvals <- list(I(seq_along(scale$ticks)))
        restyle$marker.colorbar.ticktext <- list(I(scale$ticks))
      }
    }
    ## the glyphs of the tooltips of the variable
    if (!is.null(tips$glyphs)) {
      restyle$meta <- list(view$hover$meta)
    }
    list(
      method = "update", label = label,
      args = list(restyle, list(shapes = view$shapes), list(0L))
    )
  }, views, labels)
  view <- views[[1]]
  traces <- list(hover_trace(grid$pts, view$hover, view$scale))
  layout <- map_layout(view$shapes)
  layout$updatemenus <- list(list(
    name = "yasomi-components", type = "dropdown", active = 0L,
    buttons = unname(buttons), x = 0, xanchor = "left", y = 1,
    yanchor = "bottom"
  ))
  plotly_figure(traces, layout)
}

#' Interactive plane of a factor
#'
#' @param pieces the polygons of the plane: the cells of its main levels or
#'   its bars (see `main_plane()` and `bars_plane()`).
#' @param plane the plane (see `plane_tips()`).
#' @param cells the cells of the units (see [grid_cells()]).
#' @param size the number of units.
#' @returns A list with the `shapes` of the plane, the outlines of the cells
#'   under the polygons coloured by level (grey70 under the main levels,
#'   grey85 under the bars, as `autoplot()`), and the `scale` of its colour
#'   bar (see `hover_trace()`): one band per level, the first level at the
#'   top as in a legend, the value of a unit being its main level or its
#'   largest bar, missing for a unit without any.
#' @noRd
level_view <- function(pieces, plane, cells, size) {
  levels <- plane$levels
  colours <- hue_colours(length(levels))
  first <- !duplicated(pieces$group)
  outline <- if (plane$kind == "main") "#B3B3B3" else "#D9D9D9"
  shapes <- c(
    outline_shapes(cells, outline),
    polygon_shapes(
      pieces, pieces$group, colours[match(pieces$level[first], levels)]
    )
  )
  polygons <- pieces[first, ]
  polygons <- polygons[order(-polygons$value), ]
  largest <- polygons[!duplicated(polygons$unit), ]
  ## the first level at the top, as in the legends
  n <- length(levels)
  values <- rep(NA_real_, size)
  values[largest$unit] <- n + 1 - match(largest$level, levels)
  list(
    shapes = shapes,
    scale = list(
      values = values, limits = c(0.5, n + 0.5), label = plane$legend,
      colours = level_scale(rev(colours)), ticks = rev(levels)
    )
  )
}

#' Outlines of cells as plotly shapes
#'
#' @param cells the cells (see [grid_cells()]).
#' @param colour the colour of the outlines.
#' @returns A list of plotly shapes, one per cell, not filled.
#' @noRd
outline_shapes <- function(cells, colour) {
  n <- length(unique(cells$unit))
  lapply(
    polygon_shapes(cells, cells$unit, rep("rgba(0,0,0,0)", n)),
    function(shape) {
      shape$line <- list(color = colour, width = 1)
      shape
    }
  )
}

#' Colour scale of the levels of a factor
#'
#' @param colours the colours of the levels.
#' @returns A plotly colour scale of one band per level, of equal widths, in
#'   the order of the levels: on a colour bar from 0.5 to the number of
#'   levels plus 0.5, level k fills the band around k.
#' @noRd
level_scale <- function(colours) {
  n <- length(colours)
  unlist(lapply(seq_len(n), function(k) {
    list(list((k - 1) / n, colours[k]), list(k / n, colours[k]))
  }), recursive = FALSE)
}

#' Values of the component planes in the tooltips of the units
#'
#' @param display the display of the component planes (see
#'   `components_display()`).
#' @param size the number of units.
#' @returns A list with one element per plane, in the order of the levels
#'   of `display$data$variable`: its `label`, its `kind` (`"value"`,
#'   `"main"` or `"bars"`), the title of its `legend` and its `levels`
#'   (`NULL` for a numerical plane), and `value`, the HTML text of its value
#'   in each unit, for `tip_text()`: the number, the main level and its
#'   proportion, or the value of each bar in the order of the levels (as a
#'   percentage for the proportions of the prototypes, those that round to
#'   0% left out); empty for a unit without a main level or bars.
#' @noRd
plane_tips <- function(display, size) {
  data <- display$data
  lapply(levels(data$variable), function(label) {
    pieces <- data[data$variable == label, ]
    plane <- display$planes[[label]] %||% list(kind = "value")
    name <- html_escape(label)
    value <- character(size)
    if (plane$kind == "value") {
      values <- plane$values
      if (is.null(values)) {
        first <- !duplicated(pieces$unit)
        values <- rep(NA_real_, size)
        values[pieces$unit[first]] <- pieces$value[first]
      }
      value <- paste0("<b>", name, ": ", format_values(values), "</b>")
    } else if (plane$kind == "main") {
      first <- pieces[!duplicated(pieces$unit), ]
      value[first$unit] <- paste0(
        "<b>", name, ": ", html_escape(first$level), "</b> (",
        round(100 * first$value), "%)"
      )
    } else {
      bars <- pieces[!duplicated(pieces$group), ]
      bars <- bars[order(bars$unit, match(bars$level, plane$levels)), ]
      shown <- if (isTRUE(plane$proportions)) {
        ## the proportions of the prototypes, those that round to 0% left out
        percent <- round(100 * bars$value)
        bars <- bars[percent > 0, ]
        paste0(percent[percent > 0], "%")
      } else {
        format_values(bars$value)
      }
      text <- vapply(split(
        paste(html_escape(bars$level), shown), bars$unit
      ), paste, "", collapse = ", ")
      value[as.integer(names(text))] <- paste0("<b>", name, ":</b> ", text)
    }
    c(list(label = label, value = value), plane)
  })
}

#' Interactive glyphs of the prototypes or of the data
#'
#' The lines and the stars form a single trace, the bars a filled trace per
#' variable (or level of a factor). A menu highlights a variable across the
#' glyphs (see `with_variable_highlight()`). With several glyphs, buttons
#' switch between them (see `with_glyph_buttons()`): the traces of each
#' glyph carry it in `meta$glyph`, those of the first one only are shown.
#' The bars of another glyph keep their legend, dimmed (`visible =
#' "legendonly"`): shown and hidden with them, it changed the height of the
#' plot, and the map changed its size at each switch (#179).
#'
#' @param object a fitted map.
#' @param displays the displays of the glyphs, a list of one display per
#'   glyph, the first one shown (see `glyph_display()` and
#'   `glyph_alternatives()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure, without the borders of the groups.
#' @noRd
glyphs_plotly <- function(object, displays, tips) {
  display <- displays[[1]]
  grid <- object$model$grid
  units <- seq_len(grid$size)
  glyphs <- vapply(displays, `[[`, "", "glyph")
  traces <- lapply(seq_along(displays), function(k) {
    lapply(glyph_traces(displays[[k]]), function(trace) {
      trace$meta$glyph <- glyphs[k]
      if (k > 1L) {
        trace$visible <- if (isTRUE(trace$showlegend)) "legendonly" else FALSE
      }
      trace
    })
  })
  value <- counts_value(display, grid$size)
  hover <- tip_attributes(tips, units, tip_text(tips, units, value))
  ## the tooltips, which give the value of the variable highlighted
  hover$meta$highlight_role <- "tips"
  ## no cells behind the glyphs of a GTM
  cells <- if (display$cells %||% TRUE) {
    list(outline_trace(grid_cells(grid), "#D9D9D9"))
  }
  traces <- c(cells, unlist(traces, recursive = FALSE), list(
    hover_trace(grid$pts, hover)
  ))
  ## the legend of the bars, kept with every glyph
  bars <- displays[glyphs == "bars"]
  legend <- if (length(bars) && !bars[[1]]$crowded) bars[[1]]$legend
  figure <- plotly_figure(traces, map_layout(legend = legend))
  figure <- with_variable_highlight(figure, displays, grid, tips)
  if (length(displays) > 1L) {
    figure <- with_glyph_buttons(figure, glyphs)
  }
  figure
}

#' Traces of the glyphs of a display
#'
#' @param display a display of glyphs (see `glyph_display()`).
#' @returns A list of plotly.js traces: a filled trace per variable (or
#'   level of a factor) for the bars, a single trace for the lines and the
#'   stars, marked for the highlight of a variable (see
#'   `with_variable_highlight()`).
#' @noRd
glyph_traces <- function(display) {
  data <- display$data
  if (display$glyph == "bars") {
    corners <- data.frame(
      x = c(data$xmin, data$xmax, data$xmax, data$xmin),
      y = c(data$ymin, data$ymin, data$ymax, data$ymax),
      unit = rep(seq_len(nrow(data)), 4L)
    )
    corners <- corners[order(corners$unit), ]
    variable <- rep(data$variable, each = 4L)
    return(unname(Map(function(level, k) {
      trace <- filled_trace(corners[level$rows, ], level$colour, level$name)
      trace$showlegend <- !display$crowded
      ## the bars of the k-th variable, dimmed when another is highlighted
      trace$meta <- list(highlight_role = "bars", variable = k)
      trace
    }, level_groups(variable), seq_len(nlevels(variable)))))
  }
  xy <- if (display$glyph == "stars") {
    polygon_coordinates(data$x, data$y, data$group)
  } else {
    path_coordinates(data$x, data$y, data$group)
  }
  ## the colour of the lines, then dimmed when a variable is highlighted
  colours <- sprintf("rgba(0, 0, 0, %g)", display$alpha * c(1, 0.3))
  list(list(
    type = "scatter", mode = "lines", x = xy$x, y = xy$y,
    line = list(color = colours[1], width = 1), hoverinfo = "skip",
    showlegend = FALSE,
    meta = list(highlight_role = "glyphs", colours = colours)
  ))
}

#' Glyphs of an interactive display of glyphs
#'
#' The `"prototypes"` and `"data"` displays of `som_plotly()` switch
#' between glyphs by buttons: those given in `glyph`, or every glyph
#' available when it is not given (see `glyph_alternatives()`).
#'
#' @param options the arguments of the display.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the warning.
#' @returns A list: `options` and `given`, those of the display of the
#'   first glyph, whose `glyph` is the first one given; and `glyphs`, `NULL`
#'   when `glyph` is not given, or the glyphs given. `clock` is left out of
#'   `given` unless a single glyph is given. The display of the first glyph
#'   would warn that it ignores `clock`: this function warns when no glyph
#'   given uses it.
#' @noRd
glyph_options <- function(options, given, call) {
  glyphs <- NULL
  if ("glyph" %in% given) {
    glyphs <- unique(match.arg(options$glyph, c("lines", "stars", "bars"),
      several.ok = TRUE
    ))
    options$glyph <- glyphs[1]
  }
  if (length(glyphs) != 1L) {
    warn_unused_clock(glyphs %||% "stars", given, call)
    given <- setdiff(given, "clock")
  }
  list(options = options, given = given, glyphs = glyphs)
}

#' Displays of the glyphs switched by buttons
#'
#' @param object a fitted map.
#' @param type `"prototypes"` or `"data"`.
#' @param display the display of the first glyph (see `glyph_display()`).
#' @param options,given the arguments of the display and the names of
#'   those given (see `glyph_options()`).
#' @param glyphs `NULL` or the glyphs given.
#' @param call the environment of the call, for the error messages.
#' @returns A list of displays of glyphs, `display` first: one per glyph
#'   given or, when `glyph` is not given, one per glyph available, without
#'   bars for numerical observations, that of `autoplot()` first.
#'   `autoplot()` draws the bars of the counts of the levels of a factor,
#'   and the lines otherwise.
#' @noRd
glyph_alternatives <- function(object, type, display, options, given,
                               glyphs, call) {
  if (is.null(glyphs)) {
    glyphs <- union(display$glyph, c("lines", "stars", "bars"))
    if (type == "data" && is.null(display$counts)) {
      glyphs <- setdiff(glyphs, "bars")
    }
  }
  given <- union(given, "glyph")
  others <- lapply(glyphs[-1], function(glyph) {
    options$glyph <- glyph
    glyph_display(object, type, options, given, call, cells = display$cells)
  })
  c(list(display), others)
}

#' Buttons switching the glyphs of a display
#'
#' @param figure a plotly figure of glyphs (see `glyphs_plotly()`).
#' @param glyphs the glyphs of the figure, the first one shown.
#' @returns The figure, with buttons above the map, on the right, below the
#'   toolbar of plotly, and the script of `glyph_script()`. The buttons form
#'   a menu of type `"buttons"` named `"yasomi-glyphs"`, and carry their
#'   glyph. The legend of the bars, when there is one, is horizontal below
#'   the map: on the right, it narrowed the plot when it appeared and the
#'   buttons, placed in the plot, jumped aside (#179). It stays with the
#'   other glyphs (see `glyphs_plotly()`).
#' @noRd
with_glyph_buttons <- function(figure, glyphs) {
  labels <- c(lines = "Lines", stars = "Stars", bars = "Bars")
  buttons <- lapply(glyphs, function(glyph) {
    list(method = "skip", label = labels[[glyph]], args = list(glyph))
  })
  layout <- figure$x$layout
  layout$updatemenus <- c(layout$updatemenus, list(list(
    name = "yasomi-glyphs", type = "buttons", direction = "right",
    active = 0L, buttons = buttons, x = 1, xanchor = "right", y = 1,
    yanchor = "bottom"
  )))
  ## the toolbar is above the menus
  layout$margin$t <- 64
  legend <- !vapply(figure$x$data, function(trace) {
    isFALSE(trace$showlegend)
  }, logical(1))
  if (any(legend)) {
    layout$legend <- utils::modifyList(layout$legend %||% list(), list(
      orientation = "h", x = 0, xanchor = "left", y = -0.02,
      yanchor = "top"
    ))
  }
  figure$x$layout <- layout
  htmlwidgets::onRender(figure, glyph_script())
}

#' Script that switches the glyphs of a display
#'
#' @returns The JavaScript function, a string, called by
#'   [htmlwidgets::onRender()] when the figure is drawn.
#' @noRd
glyph_script <- function() {
  file <- system.file("js", "plotly-glyphs.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}

#' Interactive labels of the observations
#'
#' @param object a fitted map.
#' @param display the display of the labels (see `labels_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure, without the borders of the groups.
#' @noRd
labels_plotly <- function(object, display, tips) {
  grid <- object$model$grid
  labels <- display$data
  units <- seq_len(grid$size)
  ## the font size of ggplot2 (in mm) in pixels of 1/96 inch
  font <- max(6, display$size * 96 / 25.4)
  kinds <- if (is.null(labels$type)) {
    list(list(colour = "#000000", rows = seq_len(nrow(labels))))
  } else {
    level_groups(labels$type)
  }
  texts <- lapply(kinds, function(kind) {
    rows <- kind$rows
    unit <- labels$unit[rows]
    compact_list(c(
      list(
        type = "scatter", mode = "text", x = labels$x[rows],
        y = labels$y[rows], text = html_escape(labels$label[rows]),
        textfont = list(size = font, color = kind$colour)
      ),
      tip_attributes(tips, unit, tip_text(tips, unit)),
      list(name = kind$name, showlegend = !is.null(kind$name))
    ))
  })
  hover <- tip_attributes(tips, units, tip_text(tips, units))
  traces <- c(
    list(outline_trace(grid_cells(grid))), texts,
    list(hover_trace(grid$pts, hover))
  )
  plotly_figure(traces, map_layout())
}

#' Interactive projection of the map in the data space
#'
#' @param object a fitted map.
#' @param display the projection (see `projection_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param link `NULL` or the keys and the group of the observations (see
#'   `linked_observations()`).
#' @param animate whether to animate the training (see `with_animation()`).
#' @param duration the time for which the animation shows each assignment,
#'   in milliseconds.
#' @returns A plotly figure.
#' @noRd
projection_plotly <- function(object, display, tips, link = NULL,
                              animate = FALSE, duration = 100) {
  data <- display$data
  observations <- data[data$kind == "observation", ]
  prototypes <- data[data$kind == "prototype", ]
  ## the observations are linked where they are drawn, or without the
  ## data at their prototypes
  keys <- NULL
  at_prototypes <- NULL
  if (!is.null(link) && nrow(observations) > 0L) {
    keys <- list(key = I(link$key), set = link$group)
  } else if (!is.null(link)) {
    at <- prototypes[match(object$unit, prototypes$unit), c("x", "y")]
    at_prototypes <- link_trace(unname(as.matrix(at)), link)
  }
  traces <- list(
    if (nrow(observations) > 0L) {
      c(list(
        type = "scatter", mode = "markers",
        x = observations$x, y = observations$y,
        marker = list(color = "#8C8C8C", size = 4),
        text = paste0(
          observation_labels(object), "<br>unit ", observations$unit
        ),
        hoverinfo = "text", showlegend = FALSE
      ), keys)
    },
    segments_trace(display$edges, "#000000"),
    c(
      list(
        type = "scatter", mode = "markers", x = prototypes$x,
        y = prototypes$y, marker = list(color = "#000000", size = 6)
      ),
      tip_attributes(
        tips, prototypes$unit, tip_text(tips, prototypes$unit)
      ),
      list(showlegend = FALSE)
    ),
    at_prototypes
  )
  figure <- plotly_figure(traces, scatter_layout(display$axes))
  if (!animate) {
    return(figure)
  }
  ## the indices of the traces of the edges and of the prototypes, after
  ## the observations
  first <- if (nrow(observations) > 0L) 2L else 1L
  edges <- if (nrow(display$edges) > 0L) first else NA
  with_animation(
    figure, object, display, edges,
    if (is.na(edges)) first else first + 1L, duration
  )
}

#' Interactive multidimensional scaling of the prototypes
#'
#' @param object a fitted map.
#' @param display the scaling (see `mds_display()`).
#' @param fill `NULL` or the values of the units.
#' @param fill_label the title of the scale of `fill`.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns A plotly figure.
#' @noRd
mds_plotly <- function(object, display, fill, fill_label, tips) {
  data <- display$data
  text <- tip_text(tips, seq_len(nrow(data)), fill_value(fill, fill_label))
  empty <- which(data$size == 0)
  hit <- which(data$size > 0)
  ## areas proportional to the numbers of observations, at most 24 pixels
  ## wide
  marker <- list(
    sizemode = "area", sizeref = 2 * max(data$size) / 24^2,
    line = list(color = "#FFFFFF")
  )
  groups <- if (is.factor(fill)) {
    lapply(level_groups(fill[hit]), function(level) {
      level$rows <- hit[level$rows]
      level
    })
  } else {
    list(list(rows = hit, colour = "#595959"))
  }
  points <- lapply(groups, function(group) {
    rows <- group$rows
    colour <- if (is.numeric(fill)) {
      limits <- scale_limits(fill[hit])
      list(
        color = fill[rows], colorscale = colour_scale(), showscale = TRUE,
        cmin = limits[1], cmax = limits[2],
        colorbar = list(title = list(text = fill_label))
      )
    } else {
      list(color = group$colour)
    }
    compact_list(c(
      list(
        type = "scatter", mode = "markers", x = data$x[rows],
        y = data$y[rows],
        marker = c(marker, list(size = data$size[rows]), colour)
      ),
      tip_attributes(tips, rows, text[rows]),
      list(name = group$name, showlegend = !is.null(group$name))
    ))
  })
  traces <- c(
    list(
      segments_trace(display$edges, "#999999"),
      if (length(empty) > 0L) {
        c(
          list(
            type = "scatter", mode = "markers",
            x = data$x[empty], y = data$y[empty],
            marker = list(
              symbol = "x-thin", size = 7,
              line = list(color = "#595959", width = 1.5)
            )
          ),
          tip_attributes(tips, empty, text[empty]),
          list(showlegend = FALSE)
        )
      }
    ),
    points
  )
  layout <- scatter_layout(display$axes)
  if (is.factor(fill)) {
    layout$legend <- list(
      title = list(text = fill_label), itemsizing = "constant"
    )
  }
  plotly_figure(traces, layout)
}

#' Interactive landscape of the u-matrix
#'
#' @param object a fitted map.
#' @param values `NULL` or the values of the training observations.
#' @param values_label the title of the scale of `values`.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param call the environment of the call, for the error messages.
#' @param link `NULL` or the keys and the group of the observations (see
#'   `linked_observations()`).
#' @param sigma the standard deviation of the kernel of the smooth
#'   u-matrix, in unit spacings (see [distance_surface()]).
#' @returns A plotly figure.
#' @noRd
surface_plotly <- function(object, values, values_label, tips, call,
                           link = NULL, sigma = 0.3) {
  ## the colour bar of the surface above that or the legend of the points
  upper_half <- list(len = 0.45, y = 1, yanchor = "top")
  lower_half <- list(len = 0.45, y = 0.45, yanchor = "top")
  grid <- object$model$grid
  scene <- if (is_sphere(grid)) {
    globe_plotly_scene(object, values, call, upper_half, sigma)
  } else if (is_tube(grid)) {
    tube_plotly_scene(object, values, call, upper_half, sigma)
  } else {
    landscape_plotly_scene(object, values, call, upper_half, sigma)
  }
  unit <- scene$unit
  values <- scene$values
  positions <- scene$positions
  text <- paste0("<b>", observation_labels(object), "</b><br>unit ", unit)
  if (!is.null(values) && "value" %in% tips$parts) {
    text <- paste0(
      text, "<br>", html_escape(values_label), ": ", format_values(values)
    )
  }
  text <- paste0(text, tips$prototype[unit])
  groups <- if (is.factor(values)) {
    level_groups(values)
  } else {
    list(list(rows = seq_along(unit), colour = "#000000"))
  }
  points <- lapply(groups, function(group) {
    rows <- group$rows
    colour <- if (is.numeric(values)) {
      limits <- scale_limits(values)
      list(
        color = values[rows], colorscale = colour_scale(), showscale = TRUE,
        cmin = limits[1], cmax = limits[2],
        colorbar = c(list(title = list(text = values_label)), lower_half)
      )
    } else {
      list(color = group$colour)
    }
    compact_list(c(
      list(
        type = "scatter3d", mode = "markers", x = positions[rows, 1],
        y = positions[rows, 2], z = positions[rows, 3],
        marker = c(
          list(size = 3, line = list(color = "#FFFFFF", width = 1)), colour
        )
      ),
      tip_attributes(tips, unit[rows], text[rows]),
      list(name = group$name, showlegend = !is.null(group$name)),
      if (!is.null(link)) list(key = I(link$key[rows]), set = link$group)
    ))
  })
  hidden <- list(visible = FALSE)
  layout <- list(
    scene = c(
      list(xaxis = hidden, yaxis = hidden, zaxis = hidden), scene$view
    ),
    hoverlabel = tooltip_style()
  )
  if (is.factor(values)) {
    layout$legend <- c(
      list(title = list(text = values_label), itemsizing = "constant"),
      lower_half[c("y", "yanchor")]
    )
  }
  plotly_figure(c(scene$surface, points), layout)
}

#' Interactive landscape of the u-matrix of a flat grid
#'
#' @param object a fitted map on a flat grid.
#' @param values `NULL` or the values of the training observations.
#' @param call the environment of the call, for the error messages.
#' @param colorbar the position of the colour bar of the surface.
#' @param sigma the standard deviation of the kernel of the smooth
#'   u-matrix, in unit spacings (see [distance_surface()]).
#' @returns A list: `surface`, the traces of the surface (with its contour
#'   lines); `unit`, `values` (see `landscape_data()`); `positions`, the
#'   coordinates of the observations, just above the surface (a
#'   three-column matrix); `view`, the attributes of the scene that set
#'   the aspect and the camera.
#' @noRd
landscape_plotly_scene <- function(object, values, call, colorbar,
                                   sigma) {
  landscape <- landscape_data(object, values, call, sigma)
  surface <- landscape$surface
  width <- max(diff(range(surface$x)), 1)
  if (landscape$log) {
    drawn <- factor_landscape(landscape, colorbar)
  } else {
    ## at least two levels, unless the surface is flat: pretty() makes
    ## three intervals at least
    levels <- landscape$levels
    contours <- if (length(levels) > 0L) {
      list(z = list(
        show = TRUE, start = levels[1], end = levels[length(levels)],
        size = levels[2] - levels[1], color = contour_colour(), width = 2
      ))
    }
    drawn <- list(
      surface = list(compact_list(list(
        type = "surface", x = surface$x, y = surface$y, z = surface$z,
        colorscale = landscape_colours(is.numeric(landscape$values)),
        colorbar = c(list(title = list(text = "distance")), colorbar),
        contours = contours,
        hovertemplate = "distance %{z:.3g}<extra></extra>"
      ))),
      ## the points lie just above the surface
      height = landscape$height + 0.01 * diff(range(surface$z))
    )
  }
  list(
    surface = drawn$surface,
    unit = landscape$unit, values = landscape$values,
    positions = cbind(landscape$positions, drawn$height),
    view = list(
      aspectmode = "manual",
      aspectratio = list(
        x = 1, y = max(diff(range(surface$y)), 1) / width, z = 0.3
      ),
      ## seen from the bottom of the grid, as the flat displays
      camera = list(eye = list(x = 0.15, y = -1.3, z = 0.85))
    )
  )
}

#' Surface of the magnification factors of a flat GTM
#'
#' The logarithms of the factors are coded as integers (see
#' `factor_scale()`), and one node in two is kept (see `plotly_nodes()`):
#' the page is lighter. The contour lines are a trace of their own, as
#' their levels are not evenly spaced.
#'
#' @param landscape the landscape (see `landscape_data()`).
#' @param colorbar the position of the colour bar of the surface.
#' @returns A list: `surface`, the traces of the surface and of its contour
#'   lines, and `height`, the heights of the observations, just above it.
#' @noRd
factor_landscape <- function(landscape, colorbar) {
  surface <- landscape$surface
  nodes <- plotly_nodes(
    rep(surface$x, times = length(surface$y)),
    rep(surface$y, each = length(surface$x))
  )
  value <- as.vector(t(surface$z))[nodes$rows]
  scale <- factor_scale(value, landscape$levels, colorbar)
  as_rows <- function(values) {
    matrix(values, nrow = length(nodes$y), byrow = TRUE)
  }
  lift <- 0.01 * diff(range(scale$code(value)))
  points <- cbind(
    rep(nodes$x, times = length(nodes$y)),
    rep(nodes$y, each = length(nodes$x)), scale$code(value) + 0.3 * lift
  )
  contours <- mesh_contours(
    points, grid_triangles(length(nodes$x), length(nodes$y)), value,
    landscape$levels
  )
  list(
    surface = c(
      list(list(
        type = "surface", x = nodes$x, y = nodes$y,
        z = as_rows(scale$code(value)),
        colorscale = landscape_colours(is.numeric(landscape$values)),
        colorbar = scale$colorbar, text = as_rows(scale$text),
        hoverinfo = "text"
      )),
      contour_trace(contours)
    ),
    height = 1000 * landscape$height + lift
  )
}

#' Colour scale of the magnification factors in 3D
#'
#' plotly writes numbers with 17 significant digits: the decimal logarithms
#' of the factors are coded as integers, in thousandths, and the factors
#' written in the tooltips are strings.
#'
#' @param value the logarithms of the factors.
#' @param levels the levels of the contour lines, which label the colour
#'   bar.
#' @param colorbar the position of the colour bar.
#' @returns A list: `code`, the function that codes logarithms;
#'   `colorbar`, the colour bar; and `text`, the tooltips.
#' @noRd
factor_scale <- function(value, levels, colorbar) {
  list(
    code = function(value) round(1000 * value),
    colorbar = c(
      list(
        title = list(text = "magnification"), tickmode = "array",
        tickvals = I(1000 * levels), ticktext = I(format_factors(10^levels))
      ),
      colorbar
    ),
    text = paste("magnification", format_factors(10^value))
  )
}

#' Write magnification factors
#'
#' @param values the factors.
#' @returns Strings: three significant digits, without exponent.
#' @noRd
format_factors <- function(values) {
  format(signif(values, 3),
    scientific = FALSE, drop0trailing = TRUE, trim = TRUE
  )
}

#' Values at the vertices of a mesh of plotly
#'
#' @param data the globe or the tube (see `globe_data()` and
#'   `tube_data()`).
#' @param colorbar the position of the colour bar.
#' @returns A list of the attributes of a `"mesh3d"` trace: the
#'   intensities, the colour bar and the tooltips.
#' @noRd
mesh_intensity <- function(data, colorbar) {
  if (data$log) {
    scale <- factor_scale(data$value, data$levels, colorbar)
    return(list(
      intensity = scale$code(data$value), colorbar = scale$colorbar,
      text = scale$text, hoverinfo = "text"
    ))
  }
  list(
    intensity = data$value,
    colorbar = c(list(title = list(text = "distance")), colorbar),
    hovertemplate = "distance %{intensity:.3g}<extra></extra>"
  )
}

#' Interactive globe of the u-matrix of a sphere
#'
#' The globe is turned so that the centre of the map of the sphere faces
#' the camera, its north upwards (see `globe_data()`); it has no relief.
#'
#' @inheritParams landscape_plotly_scene
#' @param object a fitted map on a sphere.
#' @returns A list as `landscape_plotly_scene()`.
#' @noRd
globe_plotly_scene <- function(object, values, call, colorbar, sigma) {
  globe <- globe_data(object, values, call, sigma)
  points <- globe$radius * globe$vertices
  ## the points and the contour lines lie just above the surface
  positions <- 1.01 * globe$radius * globe$positions
  contours <- mesh_contours(
    1.003 * points, globe$triangles, globe$value, globe$levels
  )
  triangles <- globe$triangles - 1L
  surface <- c(
    list(
      type = "mesh3d", x = points[, 1], y = points[, 2], z = points[, 3],
      i = triangles[, 1], j = triangles[, 2], k = triangles[, 3],
      colorscale = landscape_colours(is.numeric(globe$values))
    ),
    mesh_intensity(globe, colorbar)
  )
  list(
    surface = c(list(surface), contour_trace(contours)),
    unit = globe$unit, values = globe$values, positions = positions,
    view = list(
      aspectmode = "data",
      ## the centre of the map towards the camera, the north upwards
      camera = list(eye = list(x = 1.7, y = 0, z = 0))
    )
  )
}

#' Interactive tube or torus of the u-matrix of a cylinder or a torus
#'
#' The tube or the torus is that of `tube_data()`, the centre of the layout
#' of the grid facing the camera; it has no relief.
#'
#' @inheritParams landscape_plotly_scene
#' @param object a fitted map on a cylinder or a torus.
#' @returns A list as `landscape_plotly_scene()`.
#' @noRd
tube_plotly_scene <- function(object, values, call, colorbar, sigma) {
  tube <- tube_data(object, values, call, sigma)
  points <- tube$vertices
  ## the points and the contour lines lie just above the surface
  lift <- 0.01 * tube$thickness
  contours <- mesh_contours(
    points + 0.3 * lift * tube$normals, tube$triangles, tube$value,
    tube$levels
  )
  triangles <- tube$triangles - 1L
  surface <- c(
    list(
      type = "mesh3d", x = points[, 1], y = points[, 2], z = points[, 3],
      i = triangles[, 1], j = triangles[, 2], k = triangles[, 3],
      colorscale = landscape_colours(is.numeric(tube$values))
    ),
    mesh_intensity(tube, colorbar)
  )
  list(
    surface = c(list(surface), contour_trace(contours)),
    unit = tube$unit, values = tube$values,
    positions = tube$positions + 2 * lift * tube$position_normals,
    view = list(
      aspectmode = "data",
      ## the centre of the map towards the camera, seen from above, so that
      ## the hole of a torus shows
      camera = list(eye = if (tube$torus) {
        list(x = 0, y = -1.5, z = 1.3)
      } else {
        list(x = 0, y = -1.8, z = 0.6)
      })
    )
  )
}

#' Colours of the landscape of the u-matrix
#'
#' @param grey whether the surface is grey, when the observations take the
#'   viridis scale.
#' @returns A plotly colour scale: the viridis scale, as the u-matrix of
#'   the flat displays, or from light grey in the valleys to dark grey on
#'   the ridges (as `vertex_colours()`).
#' @noRd
landscape_colours <- function(grey) {
  if (grey) {
    list(list(0, "#F2F2F2"), list(1, "#4D4D4D"))
  } else {
    colour_scale()
  }
}

#' Colour of the contour lines of the landscapes
#'
#' @returns A dark grey, as the contour lines of `som_rgl()`.
#' @noRd
contour_colour <- function() {
  "#333333"
}

#' Trace of contour lines in 3D
#'
#' @param contours the contour lines (see `mesh_contours()`).
#' @returns `NULL` without segments, otherwise a list holding a trace of
#'   lines, the segments separated by missing values, which hides no
#'   tooltip.
#' @noRd
contour_trace <- function(contours) {
  n <- nrow(contours$start)
  if (n == 0L) {
    return(NULL)
  }
  ends <- matrix(NA_real_, 3L * n, 3L)
  ends[3L * seq_len(n) - 2L, ] <- contours$start
  ends[3L * seq_len(n) - 1L, ] <- contours$end
  list(list(
    type = "scatter3d", mode = "lines", x = ends[, 1], y = ends[, 2],
    z = ends[, 3], line = list(color = contour_colour(), width = 2),
    hoverinfo = "skip", showlegend = FALSE
  ))
}

#' A plotly figure from its traces and its layout
#'
#' The traces are given as plotly.js expects them: plotly R appends the
#' traces added later by [plotly::add_trace()] to them.
#'
#' @param traces a list of traces (lists of attributes); `NULL` elements are
#'   dropped.
#' @param layout a list of attributes of the layout.
#' @returns A plotly figure.
#' @noRd
plotly_figure <- function(traces, layout) {
  figure <- plotly::plot_ly()
  ## no trace from plot_ly() itself
  figure$x$attrs <- NULL
  figure$x$data <- compact_list(traces)
  figure$x$layout <- utils::modifyList(figure$x$layout, layout)
  figure
}

#' Drop the `NULL` elements of a list
#'
#' @param x a list.
#' @returns `x` without its `NULL` elements.
#' @noRd
compact_list <- function(x) {
  x[!vapply(x, is.null, logical(1))]
}

#' Parts of the tooltips
#'
#' @param tooltip the `tooltip` argument of `som_plotly()`.
#' @param choices the possible parts.
#' @param call the environment of the call, for the error messages.
#' @returns The parts of the tooltips, a character vector, empty for none.
#' @noRd
tooltip_parts <- function(tooltip,
                          choices = c(
                            "observations", "group", "value", "glyph",
                            "data", "prototype"
                          ),
                          call = rlang::caller_env()) {
  if (length(tooltip) == 0L) {
    return(character())
  }
  if (!is.character(tooltip)) {
    cli::cli_abort(
      c("{.arg tooltip} must be a character vector.",
        "x" = "{.arg tooltip} is {.obj_type_friendly {tooltip}}."
      ),
      call = call
    )
  }
  match.arg(tooltip, choices, several.ok = TRUE)
}

#' Tooltips of the units of a map
#'
#' @param object a fitted map.
#' @param options the options of `som_plotly()`: `tooltip`, the parts of
#'   the tooltips, and `glyph`, `glyph_size`, `global_scale` and `clock`,
#'   the glyphs.
#' @param given the names of the arguments of `som_plotly()` that were
#'   given.
#' @param groups `NULL` or the group of each unit.
#' @param call the environment of the call, for the error messages.
#' @param drawn `NULL` or the display of the glyphs of the prototypes or of
#'   the data (see `glyph_display()`), whose glyphs the tooltips draw in
#'   place of the prototypes.
#' @param max_names the largest number of observations named.
#' @param max_variables the largest number of variables listed.
#' @param shown `NULL`, or the names of the variables that the display
#'   draws (the component planes).
#' @param max_glyph the largest number of variables of the glyphs of the
#'   prototypes: the glyphs of a map of more variables draw those of
#'   `shown`, when there are at most `max_glyph` of them, or are left out.
#'   Each glyph holds all its variables, and a map of documents has as
#'   many as words.
#' @returns A list: `parts`, the parts of the tooltips; `text`, the HTML text
#'   of the tooltip of each unit (its index, its number of observations,
#'   its group and the names of its observations, as requested);
#'   `prototype`, the HTML text of the values of the prototype of each unit
#'   or empty strings; `glyphs`, `NULL` or the glyphs of the units (see
#'   `tooltip_glyphs()`); `variables`, `NULL` or the names of the variables
#'   of the glyphs of the prototypes, in their order.
#' @noRd
unit_tips <- function(object, options, given, groups = NULL,
                      call = rlang::caller_env(), drawn = NULL,
                      max_names = 4L, max_variables = 8L, shown = NULL,
                      max_glyph = 100L) {
  parts <- options$tooltip
  numeric <- inherits(object, "som_numeric")
  size <- object$model$grid$size
  glyphs <- NULL
  variables <- NULL
  columns <- NULL
  if ("glyph" %in% parts && numeric && is.null(drawn)) {
    variables <- original_variable_names(object)
    if (length(variables) > max_glyph) {
      columns <- match(shown, variables)
      columns <- columns[!is.na(columns)]
      if (length(columns) == 0L || length(columns) > max_glyph) {
        warn_wide_glyphs(length(variables), max_glyph, given, call)
        parts <- setdiff(parts, "glyph")
        variables <- NULL
        columns <- NULL
      } else {
        variables <- variables[columns]
      }
    }
  }
  if ("glyph" %in% parts && (numeric || !is.null(drawn))) {
    check_number(options$glyph_size,
      positive = TRUE, arg = "glyph_size", call = call
    )
    if (is.null(drawn)) {
      glyph <- if ("glyph" %in% given) {
        match.arg(options$glyph, c("lines", "stars", "bars"))
      } else {
        "stars"
      }
      warn_unused_clock(glyph, given, call)
      check_flag(options$global_scale, arg = "global_scale", call = call)
      check_flag(options$clock, arg = "clock", call = call)
      drawn <- list(
        glyph = glyph, values = original_prototypes(object, columns),
        units = seq_len(size),
        global_scale = options$global_scale, prototypes = TRUE
      )
    }
    ## the observations of the units behind their prototypes
    members <- NULL
    if ("data" %in% parts && numeric && isTRUE(drawn$prototypes)) {
      if (is.null(object$data)) {
        abort_missing_data(
          "The {.val data} part of {.arg tooltip}",
          "Fit the map with {.code keep_data = TRUE}, or leave {.val data}
           out of {.arg tooltip}.",
          call = call
        )
      }
      ## those of a map of reduced data are their projections
      members <- list(
        values = original_values(object, completed_data(object), columns),
        units = object$unit
      )
    }
    glyphs <- tooltip_glyphs(
      drawn$values, drawn$units, size, drawn$glyphs %||% drawn$glyph,
      options$glyph_size,
      drawn$global_scale, options$clock,
      members = members
    )
  }
  unit <- unname(object$unit)
  details <- observation_count(tabulate(unit, size))
  if ("group" %in% parts && !is.null(groups)) {
    ## the units of no group have none
    grouped <- !is.na(groups)
    details[grouped] <- paste0(
      details[grouped], ", group ", html_escape(format_values(groups[grouped]))
    )
  }
  text <- paste0("<b>Unit ", seq_len(size), "</b><br>", details)
  names <- map_observation_names(object)
  if ("observations" %in% parts && !is.null(names)) {
    members <- split(names, factor(unit, levels = seq_len(size)))
    ## the box of the glyphs breaks the lines of the names itself
    width <- if (is.null(glyphs)) 30L
    text <- paste0(text, vapply(members, item_lines, character(1),
      max_items = max_names, width = width
    ))
  }
  prototype <- rep("", size)
  if ("prototype" %in% parts && numeric) {
    prototype <- prototype_lines(object, max_variables)
  }
  list(
    parts = parts, text = text, prototype = prototype, glyphs = glyphs,
    variables = variables
  )
}

#' Variables drawn by a display of a map
#'
#' @param type the type of the display.
#' @param display the display.
#' @param size the number of units.
#' @returns The labels of the planes of the component planes (see
#'   `plane_tips()`), `NULL` for the other displays.
#' @noRd
shown_variables <- function(type, display, size) {
  if (type == "components") {
    vapply(plane_tips(display, size), `[[`, "", "label")
  }
}

#' Warn that the tooltips leave the glyphs of a wide map out
#'
#' @param n the number of variables of the map.
#' @param max_glyph the largest number of variables of a glyph.
#' @param given the names of the arguments that were given: the warning
#'   is given only when `tooltip` was, the glyphs being left out of the
#'   default tooltips silently.
#' @param call the environment of the call, for the warning.
#' @returns `NULL`, invisibly.
#' @noRd
warn_wide_glyphs <- function(n, max_glyph, given, call) {
  if ("tooltip" %in% given) {
    cli::cli_warn(
      c("The tooltips leave the glyphs of the prototypes out.",
        "x" = "The prototypes have {n} variables, more than {max_glyph}.",
        "i" = "The component planes of at most {max_glyph} {.arg variables}
               draw the glyphs of these variables."
      ),
      class = "yasomi_warning_wide_glyphs",
      call = call
    )
  }
  invisible()
}

#' Values of the prototypes listed in their tooltips
#'
#' @param object a fitted map of vector data, whose prototypes are listed
#'   in their original variables (see `original_prototypes()`).
#' @param max_variables the largest number of variables listed.
#' @returns The HTML text listing the first variables of each prototype,
#'   after an empty line.
#' @noRd
prototype_lines <- function(object, max_variables) {
  variables <- html_escape(original_variable_names(object))
  shown <- seq_len(min(length(variables), max_variables))
  hidden <- length(variables) - length(shown)
  prototypes <- original_prototypes(object, shown)
  values <- vapply(seq_len(nrow(prototypes)), function(k) {
    paste0("<br>", variables[shown], ": ",
      format_values(prototypes[k, shown]),
      collapse = ""
    )
  }, character(1))
  paste0(
    "<br>", values,
    if (hidden > 0L) paste0("<br>and ", hidden, " more variables")
  )
}

#' Glyphs of the units in the tooltips
#'
#' The values are rescaled as the glyphs of `glyph_data()`; the script of
#' `tooltip_script()` draws them.
#'
#' @param values a numerical matrix with one row per glyph: the prototypes,
#'   or the values drawn by the `"prototypes"` and `"data"` displays.
#' @param units the unit of each row of `values`.
#' @param size the number of units.
#' @param glyph the glyph, `"stars"`, `"lines"` or `"bars"`, or the
#'   glyphs switched by the buttons of a display (see `glyphs_plotly()`),
#'   the first one shown.
#' @param glyph_size the width of the glyphs, in pixels.
#' @param global_scale whether the variables are rescaled together.
#' @param clock whether the axes of the stars turn clockwise from the top.
#' @param max_names the largest number of variables named on the axes.
#' @param members `NULL` or the observations drawn behind the prototypes, a
#'   list: their `values`, a matrix with the columns of `values`, and their
#'   `units`.
#' @param max_members the largest number of observations drawn in a unit,
#'   evenly spread among them.
#' @returns A list: `values`, for each unit, the list of the rescaled rows
#'   of `values` (series of the glyphs, kept as arrays by `I()`), in
#'   thousandths; `members`, `NULL` or, for each unit, the list of the
#'   rescaled rows of its observations; and `meta`, the information shared
#'   by the glyphs: the glyph and its size, the rescaled mean of the rows,
#'   the direction of the axes of the stars, the names of the variables and
#'   the colours of the bars, those of the variables on the map.
#' @noRd
tooltip_glyphs <- function(values, units, size, glyph, glyph_size,
                           global_scale, clock, max_names = 8L,
                           members = NULL, max_members = 50L) {
  n <- nrow(values)
  ## the mean is within the range of the rows: it does not change their
  ## scale; the observations widen it
  scaled <- glyph_scale(
    rbind(values, colMeans(values, na.rm = TRUE), members$values),
    global_scale
  )
  ## in thousandths: plotly writes every double with 17 digits
  scaled <- round(1000 * scaled)
  storage.mode(scaled) <- "integer"
  rows <- split(seq_len(n), factor(units, levels = seq_len(size)))
  names <- colnames(values)
  if (is.null(names)) {
    names <- prototype_variable_names(values)
  }
  series <- function(groups) {
    lapply(unname(groups), function(group) {
      if (length(group) > max_members) {
        group <- group[round(seq(1, length(group), length.out = max_members))]
      }
      lapply(group, function(row) I(scaled[row, ]))
    })
  }
  if (!is.null(members)) {
    members <- series(split(
      n + 1L + seq_len(nrow(members$values)),
      factor(members$units, levels = seq_len(size))
    ))
  }
  list(
    values = series(rows),
    members = members,
    meta = compact_list(list(
      tooltip = "glyph", glyph = glyph[1], size = glyph_size,
      mean = scaled[n + 1L, ], clock = clock,
      variables = if (length(names) <= max_names) names,
      colours = if ("bars" %in% glyph) hue_colours(ncol(values))
    ))
  )
}

#' Text of the tooltips of units
#'
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param units the units.
#' @param value `NULL` or the HTML text of the values displayed, one per
#'   unit of `units` (empty for none), shown when the tooltips have the
#'   `"value"` part.
#' @returns The HTML text of the tooltips.
#' @noRd
tip_text <- function(tips, units, value = NULL) {
  text <- tips$text[units]
  if (!is.null(value) && "value" %in% tips$parts) {
    shown <- value != ""
    text[shown] <- paste0(text[shown], "<br>", value[shown])
  }
  paste0(text, tips$prototype[units])
}

#' Values of the units in their tooltips
#'
#' @param fill `NULL` or the values of the units.
#' @param fill_label the title of their scale.
#' @returns `NULL`, or the HTML text of the value of each unit, for
#'   `tip_text()`.
#' @noRd
fill_value <- function(fill, fill_label) {
  if (!is.null(fill)) {
    paste0(html_escape(fill_label), ": ", format_values(fill))
  }
}

#' Values of the gradient fields in the tooltips of the units
#'
#' @param display the display of the gradient fields (see
#'   `gradient_display()`).
#' @returns The HTML text of the value of each unit, for `tip_text()`: the
#'   length of the difference between the fields of two groups, or the mean
#'   distance to the neighbours (the u-matrix drawn) and the length of the
#'   vector of each field, as drawn (weighted for groups of variables),
#'   with the meridian of the vectors of the units drawn without arrow on a
#'   sphere (see `field_meridians()`).
#' @noRd
gradient_value <- function(display) {
  if (display$form == "difference") {
    return(fill_value(display$values, display$label))
  }
  data <- display$data
  lengths <- format_values(field_lengths(data))
  names <- if (is.null(data$group)) {
    "gradient"
  } else {
    paste("gradient of", html_escape(as.character(data$group)))
  }
  lines <- matrix(paste0(names, ": ", lengths, display$meridians),
    nrow = length(display$distance)
  )
  paste0(
    "mean distance to the neighbours: ", format_values(display$distance),
    "<br>", apply(lines, 1L, paste, collapse = "<br>")
  )
}

#' Counts of the levels of a factor in the tooltips of the units
#'
#' @param display the display of the glyphs (see `glyph_display()`).
#' @param size the number of units.
#' @returns `NULL` when the glyphs are not the counts of the levels of a
#'   factor, or the HTML text of the counts of the levels present in each
#'   unit, one per line, for `tip_text()`.
#' @noRd
counts_value <- function(display, size) {
  counts <- display$counts
  if (is.null(counts)) {
    return(NULL)
  }
  value <- rep("", size)
  ## one level per line: their names may hold commas
  value[display$units] <- apply(counts, 1, function(n) {
    present <- n > 0
    paste0(html_escape(colnames(counts)[present]), ": ", n[present],
      collapse = "<br>"
    )
  })
  value
}

#' Tooltips of the cells of a u-matrix
#'
#' @param um the u-matrix (see `u_matrix()`), with a row per unit, and a
#'   row per cell between two units for the full form.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns The HTML text of the tooltip of each row of `um`: the tooltip
#'   of its unit with its mean distance to the neighbours, or the distance
#'   between the two neighbours of a cell between units.
#' @noRd
u_matrix_text <- function(um, tips) {
  distance <- format_values(um$distance)
  ## the cells between the units have no tooltip of a unit
  mean_distance <- paste0("mean distance to the neighbours: ", distance)
  ifelse(is.na(um$unit),
    paste0("distance between neighbours: ", distance),
    tip_text(tips, um$unit, mean_distance)
  )
}

#' Attributes of a trace that carries tooltips
#'
#' Without glyphs, plotly.js writes the tooltips. With glyphs, plotly.js
#' writes none (`hoverinfo = "none"`, its events still fire) and the script
#' of `tooltip_script()` draws them from `hovertext`, `customdata` and
#' `meta`.
#'
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param units the unit of each point, `NA` for a point that is not a
#'   unit.
#' @param text the HTML text of the tooltip of each point.
#' @param highlight `NULL` or the index of the variable to highlight on the
#'   glyphs.
#' @returns A list of attributes of a trace, whose `meta$unit_of` gives the
#'   unit of each point: that of a tap on a linked map (see `with_touch()`),
#'   and the observations that the glyphs draw in it, when they draw those
#'   of the units, which the figure holds once (see `with_tooltip_script()`).
#' @noRd
tip_attributes <- function(tips, units, text, highlight = NULL) {
  if (is.null(tips$glyphs)) {
    return(list(
      hovertext = text, hoverinfo = "text", meta = list(unit_of = I(units))
    ))
  }
  values <- lapply(units, function(unit) {
    if (is.na(unit)) list() else tips$glyphs$values[[unit]]
  })
  meta <- tips$glyphs$meta
  if (!is.null(highlight) && !is.na(highlight)) {
    meta$highlight <- highlight
  }
  meta$unit_of <- I(units)
  list(
    hovertext = text, hoverinfo = "none", customdata = values, meta = meta
  )
}

#' Attach the script of the tooltips to a figure
#'
#' @param figure a plotly figure.
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @returns The figure, with the script of `tooltip_script()` when its
#'   tooltips have glyphs, and the observations their glyphs draw in each
#'   unit, if any, in `layout$meta$members`: once for all the points of the
#'   figure, whatever the number of points of each unit (the labels, the
#'   observations of the landscape).
#' @noRd
with_tooltip_script <- function(figure, tips) {
  if (is.null(tips$glyphs)) {
    return(figure)
  }
  if (!is.null(tips$glyphs$members)) {
    figure$x$layout$meta$members <- tips$glyphs$members
  }
  htmlwidgets::onRender(figure, tooltip_script())
}

#' Script that draws the tooltips with glyphs
#'
#' @returns The JavaScript function, a string, called by
#'   [htmlwidgets::onRender()] when the figure is drawn.
#' @noRd
tooltip_script <- function() {
  file <- system.file("js", "plotly-tooltips.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}

#' Support of touch screens
#'
#' @param figure a plotly figure of `som_plotly()`.
#' @returns The figure with the stylesheet of the figures of yasomi
#'   (`inst/css/yasomi-plotly.css`) and the script of `touch_script()`: a
#'   tap shows the tooltip of the point tapped (a tap on the tooltip hides
#'   it) and, on a linked map, selects the observations of its unit; on a
#'   device whose main pointer is a finger, a swipe scrolls the page, two
#'   fingers zoom and move a figure in two dimensions, the dropdown menus
#'   are select elements and narrow figures have a compact layout (see
#'   `inst/js/plotly-touch.js`).
#' @noRd
with_touch <- function(figure) {
  style <- htmltools::htmlDependency(
    "yasomi-plotly", as.character(utils::packageVersion("yasomi")),
    src = system.file("css", package = "yasomi"),
    stylesheet = "yasomi-plotly.css", all_files = FALSE
  )
  figure$dependencies <- c(figure$dependencies, list(style))
  htmlwidgets::onRender(figure, touch_script())
}

#' Script of the touch screens
#'
#' @returns The JavaScript code of `inst/js/plotly-touch.js`.
#' @noRd
touch_script <- function() {
  file <- system.file("js", "plotly-touch.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}

#' Names listed in a tooltip
#'
#' @param items the names.
#' @param max_items the largest number of names listed.
#' @param width the largest number of characters of a line, a longer name
#'   being alone on its line; `NULL` to leave the lines to the box of the
#'   tooltip, which breaks them between the names.
#' @returns The HTML text listing the first names, separated by commas,
#'   starting with a line break, or `""` without names.
#' @noRd
item_lines <- function(items, max_items, width = 30L) {
  if (length(items) == 0L) {
    return("")
  }
  more <- length(items) - max_items
  items <- utils::head(items, max_items)
  if (is.null(width)) {
    names <- paste0(
      "<span style=\"white-space: nowrap\">", html_escape(items), "</span>"
    )
    text <- paste0("<br>", paste(names, collapse = ", "))
  } else {
    ## the names are added to a line while it holds them
    line <- integer(length(items))
    used <- nchar(items[1])
    for (k in seq_along(items)[-1]) {
      used <- used + 2L + nchar(items[k])
      line[k] <- line[k - 1L]
      if (used > width) {
        line[k] <- line[k] + 1L
        used <- nchar(items[k])
      }
    }
    lines <- vapply(split(html_escape(items), line), paste, character(1),
      collapse = ", "
    )
    text <- paste0("<br>", paste(lines, collapse = ",<br>"))
  }
  if (more > 0L) {
    text <- paste0(text, "<br>and ", more, " more")
  }
  text
}

#' Numbers of observations in a tooltip
#'
#' @param n the numbers of observations.
#' @returns The text of each number, `"no observation"`, `"1 observation"`,
#'   `"2 observations"`...
#' @noRd
observation_count <- function(n) {
  ifelse(n == 0L, "no observation",
    paste0(n, ifelse(n == 1L, " observation", " observations"))
  )
}

#' Labels of the training observations of a map
#'
#' @param object a fitted map.
#' @returns The names of the training observations (see
#'   `map_observation_names()`), or `observation 1`, `observation 2`, ...,
#'   escaped for HTML.
#' @noRd
observation_labels <- function(object) {
  names <- map_observation_names(object)
  if (is.null(names)) {
    names <- paste("observation", seq_along(object$unit))
  }
  html_escape(names)
}

#' Escape text for HTML
#'
#' @param x a character vector.
#' @returns `x` with `&`, `<` and `>` replaced by their HTML entities.
#' @noRd
html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

#' Format values for a tooltip
#'
#' @param x a vector.
#' @returns A character vector: numbers with three significant digits, other
#'   values as they are.
#' @noRd
format_values <- function(x) {
  if (is.numeric(x)) {
    x <- signif(x, 3)
  }
  as.character(x)
}

#' Scale of a numerical colour
#'
#' @param values numbers.
#' @returns Their range, widened to a unit interval centred on them when
#'   they are all equal, or `c(0, 1)` when they are all missing.
#' @noRd
scale_limits <- function(values) {
  if (all(is.na(values))) {
    return(c(0, 1))
  }
  limits <- range(values, na.rm = TRUE)
  if (limits[1] == limits[2]) {
    limits <- limits + c(-0.5, 0.5)
  }
  limits
}

#' Colours of the viridis scale
#'
#' @param n the number of colours.
#' @returns `n` colours of the viridis scale, as `#RRGGBB` strings.
#' @noRd
viridis_colours <- function(n) {
  rlang::check_installed("viridisLite")
  substr(viridisLite::viridis(n), 1L, 7L)
}

#' Colours of numbers on the viridis scale
#'
#' @param values numbers.
#' @param limits the range of the scale.
#' @returns The colour of each value, grey for missing values.
#' @noRd
scale_colours <- function(values, limits) {
  position <- (values - limits[1]) / (limits[2] - limits[1])
  position <- pmin(pmax(position, 0), 1)
  colours <- viridis_colours(256L)[1L + round(255 * position)]
  colours[is.na(values)] <- "#7F7F7F"
  colours
}

#' Colour scale of plotly
#'
#' @param n the number of colours.
#' @returns The viridis scale as a plotly colour scale: a list of pairs of a
#'   position in \[0, 1\] and a colour.
#' @noRd
colour_scale <- function(n = 33L) {
  colours <- viridis_colours(n)
  lapply(seq_len(n), function(k) list((k - 1) / (n - 1), colours[k]))
}

#' Groups of the levels of a factor
#'
#' @param values a factor.
#' @param colours `NULL` or the colours of all the levels of `values`.
#' @returns A list with the `name`, the `colour` and the `rows` in `values`
#'   of each level present, and of the missing values if any. The colours
#'   come from `colours`, by default the hues of ggplot2 of the levels
#'   present, grey for the missing values.
#' @noRd
level_groups <- function(values, colours = NULL) {
  present <- levels(values) %in% values
  values <- droplevels(values)
  levels <- levels(values)
  n <- length(levels)
  colours <- if (is.null(colours)) hue_colours(n) else colours[present]
  groups <- lapply(seq_len(n), function(k) {
    list(
      name = levels[k], colour = colours[k], rows = which(values == levels[k])
    )
  })
  if (anyNA(values)) {
    groups <- c(groups, list(list(
      name = "NA", colour = "#7F7F7F", rows = which(is.na(values))
    )))
  }
  groups
}

#' Coordinates of closed polygons in one trace
#'
#' @param x,y the coordinates of the vertices.
#' @param group the polygon of each vertex.
#' @returns A list with `x` and `y`: the vertices of each polygon, closed by
#'   its first vertex and followed by a missing value, which separates the
#'   polygons in a plotly trace.
#' @noRd
polygon_coordinates <- function(x, y, group) {
  rows <- split(seq_along(x), factor(group, levels = unique(group)))
  index <- unlist(lapply(rows, function(i) c(i, i[1L], NA)), use.names = FALSE)
  list(x = x[index], y = y[index])
}

#' Coordinates of paths in a single trace
#'
#' @param x,y the coordinates of the points.
#' @param group the path of each point.
#' @returns A list of the coordinates `x` and `y` of the paths, in the
#'   order of their first points, each followed by `NA`.
#' @noRd
path_coordinates <- function(x, y, group) {
  rows <- split(seq_along(x), factor(group, levels = unique(group)))
  index <- unlist(lapply(rows, function(i) c(i, NA)), use.names = FALSE)
  list(x = x[index], y = y[index])
}

#' Polygons as plotly shapes
#'
#' @param polygons a data frame with the coordinates `x` and `y` of the
#'   vertices.
#' @param group the polygon of each vertex.
#' @param colours the colour of each polygon, in the order of their first
#'   vertices.
#' @returns A list of plotly shapes: SVG paths filled by the colours, without
#'   outline, below the traces.
#' @noRd
polygon_shapes <- function(polygons, group, colours) {
  rows <- split(seq_len(nrow(polygons)), factor(group, levels = unique(group)))
  unname(Map(function(i, colour) {
    list(
      type = "path",
      path = paste0(
        "M", paste(sprintf("%.4f,%.4f", polygons$x[i], polygons$y[i]),
          collapse = "L"
        ), "Z"
      ),
      fillcolor = colour, line = list(width = 0), layer = "below"
    )
  }, rows, colours))
}

#' Trace of the outlines of cells
#'
#' @param cells the cells (see [grid_cells()]).
#' @param colour the colour of the outlines.
#' @returns A plotly trace: the outlines of the cells.
#' @noRd
outline_trace <- function(cells, colour = "#B3B3B3") {
  xy <- polygon_coordinates(cells$x, cells$y, cells$unit)
  list(
    type = "scatter", mode = "lines", x = xy$x, y = xy$y,
    line = list(color = colour, width = 1), hoverinfo = "skip",
    showlegend = FALSE
  )
}

#' Trace of filled cells
#'
#' @param cells the cells, with columns `unit`, `x` and `y`.
#' @param colour their colour.
#' @param name `NULL` or the name of the trace in the legend.
#' @returns A plotly trace.
#' @noRd
filled_trace <- function(cells, colour, name = NULL) {
  xy <- polygon_coordinates(cells$x, cells$y, cells$unit)
  compact_list(list(
    type = "scatter", mode = "lines", x = xy$x, y = xy$y, fill = "toself",
    fillcolor = colour, line = list(width = 0, color = colour),
    ## the fills would catch the pointer, and hide the tooltips of the units
    hoveron = "points", hoverinfo = "skip", name = name,
    showlegend = !is.null(name)
  ))
}

#' Colours of the levels of a factor
#'
#' @param n the number of levels.
#' @returns The `n` colours of the discrete scales of ggplot2, equally
#'   spaced hues.
#' @noRd
hue_colours <- function(n) {
  hues <- seq(15, 375, length.out = n + 1L)[seq_len(n)]
  grDevices::hcl(h = hues, c = 100, l = 65)
}

#' Traces of cells coloured by the levels of a factor
#'
#' @param cells the cells, with columns `unit`, `x` and `y`.
#' @param values the level of each vertex.
#' @param colours `NULL` or the colours of all the levels of `values` (see
#'   `level_groups()`).
#' @returns A list of plotly traces, one per level.
#' @noRd
level_traces <- function(cells, values, colours = NULL) {
  lapply(level_groups(values, colours), function(level) {
    filled_trace(cells[level$rows, ], level$colour, level$name)
  })
}

#' Trace of the tooltips of the units
#'
#' @param positions a two-column matrix of the positions of the tooltips.
#' @param tooltips the attributes of the tooltips (see `tip_attributes()`).
#' @param scale `NULL` or a list with the `values` of the units, the
#'   `limits` of their scale and its `label`, for the colour bar, and
#'   optionally its `colours` (a plotly colour scale, viridis by default)
#'   and the labels of its `ticks` at 1, 2, ... (the levels of a factor).
#' @returns A plotly trace: invisible points carrying the tooltips (and the
#'   colour bar).
#' @noRd
hover_trace <- function(positions, tooltips, scale = NULL) {
  marker <- list(opacity = 0, size = 10)
  if (!is.null(scale)) {
    marker <- c(marker, list(
      color = scale$values, colorscale = scale$colours %||% colour_scale(),
      cmin = scale$limits[1], cmax = scale$limits[2], showscale = TRUE,
      colorbar = c(
        list(title = list(text = scale$label)),
        if (!is.null(scale$ticks)) {
          list(
            tickmode = "array", tickvals = I(seq_along(scale$ticks)),
            ticktext = I(scale$ticks)
          )
        }
      )
    ))
  }
  c(
    list(
      type = "scatter", mode = "markers", x = positions[, 1],
      y = positions[, 2], marker = marker
    ),
    tooltips, list(showlegend = FALSE)
  )
}

#' Trace of segments
#'
#' @param segments a data frame with columns `x`, `y`, `xend` and `yend`.
#' @param colour the colour of the segments.
#' @param width their width.
#' @returns A plotly trace, or `NULL` without segments.
#' @noRd
segments_trace <- function(segments, colour, width = 1) {
  if (nrow(segments) == 0L) {
    return(NULL)
  }
  list(
    type = "scatter", mode = "lines",
    x = as.vector(rbind(segments$x, segments$xend, NA)),
    y = as.vector(rbind(segments$y, segments$yend, NA)),
    line = list(color = colour, width = width), hoverinfo = "skip",
    showlegend = FALSE
  )
}

#' Trace of the borders between groups of units
#'
#' @param grid the prior structure of the map.
#' @param groups `NULL` or the group of each unit.
#' @param outline `NULL`, or the outline of a map drawn without its cells,
#'   to which the borders are clipped (see `with_borders()`).
#' @returns A plotly trace of the borders (see [grid_borders()]), or `NULL`
#'   without groups or borders.
#' @noRd
borders_trace <- function(grid, groups, outline = NULL) {
  if (is.null(groups)) {
    return(NULL)
  }
  segments <- grid_borders(grid, groups)
  if (!is.null(outline)) {
    segments <- clip_segments(segments, outline)
  }
  segments_trace(segments, "#000000", width = 3)
}

#' Keep the ranges given to the axes of a plotly figure
#'
#' With equal scales (`scaleanchor`), plotly widens the range of an axis to
#' fill the plot and writes the widened range back into the layout: each
#' change of the size of the plot then widened it again, and the map shrank
#' at each change (#179). Such changes were a legend shown or hidden by the
#' switch of the glyphs, or a narrower window. With `constrain = "domain"`,
#' plotly narrows the domain of the axis instead, and the ranges stay those
#' given.
#'
#' @param layout a plotly layout whose axes have their ranges given.
#' @returns `layout`, both axes constrained by their domain.
#' @noRd
fixed_ranges <- function(layout) {
  layout$xaxis$constrain <- "domain"
  layout$yaxis$constrain <- "domain"
  layout
}

#' Layout of the displays on the grid
#'
#' @param shapes `NULL` or the shapes of the cells.
#' @param legend `NULL` or the title of the legend.
#' @returns A plotly layout with equal scales on both axes, without axes,
#'   and with the tooltip of the nearest unit wherever the pointer is.
#' @noRd
map_layout <- function(shapes = NULL, legend = NULL) {
  compact_list(list(
    xaxis = list(visible = FALSE, scaleanchor = "y", scaleratio = 1),
    yaxis = list(visible = FALSE),
    shapes = shapes, hovermode = "closest", hoverdistance = -1L,
    hoverlabel = tooltip_style(),
    legend = if (!is.null(legend)) list(title = list(text = legend))
  ))
}

#' Layout of the scatter displays
#'
#' @param axes the titles of the axes.
#' @returns A plotly layout with equal scales on both axes.
#' @noRd
scatter_layout <- function(axes) {
  list(
    xaxis = list(title = list(text = axes[1]), zeroline = FALSE),
    yaxis = list(
      title = list(text = axes[2]), scaleanchor = "x", scaleratio = 1,
      zeroline = FALSE
    ),
    hovermode = "closest", hoverlabel = tooltip_style()
  )
}

#' Style of the tooltips
#'
#' @returns The `hoverlabel` attribute of a plotly layout: black text on
#'   white, aligned on the left.
#' @noRd
tooltip_style <- function() {
  list(bgcolor = "#FFFFFF", font = list(color = "#000000"), align = "left")
}

#' Observations linked with other views
#'
#' @param object a fitted map.
#' @param link `NULL` or a [crosstalk::SharedData] object, with one row per
#'   training observation.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` without `link`, or a list with `key`, the keys of the
#'   training observations, and `group`, the name of the group of crosstalk
#'   that links the views.
#' @noRd
linked_observations <- function(object, link, call) {
  if (is.null(link)) {
    return(NULL)
  }
  if (!inherits(link, "SharedData")) {
    cli::cli_abort(
      c("{.arg link} must be a {.cls SharedData} object of crosstalk",
        "x" = "{.arg link} is {.obj_type_friendly {link}}."
      ),
      call = call
    )
  }
  n <- length(object$unit)
  rows <- nrow(link$origData())
  if (rows != n) {
    cli::cli_abort(
      c("{.arg link} must have one row per training observation",
        "x" = "{.arg link} has {rows} row{?s}, expected {n}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  list(key = as.character(link$key()), group = link$groupName())
}

#' Trace of the observations linked with other views
#'
#' @param positions the positions of the observations, a two-column
#'   matrix.
#' @param link the keys and the group of the observations (see
#'   `linked_observations()`).
#' @returns A trace of invisible points, without tooltips, which carry the
#'   keys of the observations: selected, they select the observations in
#'   the other views; the observations selected in the other views show
#'   (see `with_link()`).
#' @noRd
link_trace <- function(positions, link) {
  list(
    type = "scatter", mode = "markers", x = positions[, 1],
    y = positions[, 2], marker = list(opacity = 0, size = 7),
    hoverinfo = "skip", showlegend = FALSE, key = I(link$key),
    set = link$group
  )
}

#' Selection of the linked observations
#'
#' @param figure a plotly figure.
#' @param link `NULL` or the keys and the group of the observations (see
#'   `linked_observations()`).
#' @param three_d whether the figure is in three dimensions, where the
#'   observations are selected by a click rather than by a box.
#' @returns The figure, whose selected observations are red dots, with a
#'   button of the toolbar that clears the selection. The script of
#'   `link_script()` removes the box of a selection once made (see
#'   `inst/js/plotly-link.js`). The red dots do not copy the points selected
#'   by plotly (`selectedpoints = NULL`): their indices are those of the
#'   whole trace, and they faded some of the dots. Nor do they copy the keys
#'   (`key = NULL`): a box selected them with the points under them, and
#'   their keys twice.
#' @noRd
with_link <- function(figure, link, three_d = FALSE) {
  if (is.null(link)) {
    return(figure)
  }
  marker <- list(opacity = 1, size = 7, color = "#D62728")
  if (three_d) {
    marker$size <- 5
  } else {
    marker$line <- list(color = "#FFFFFF", width = 1)
  }
  figure <- plotly::highlight(figure,
    on = if (three_d) "plotly_click" else "plotly_selected",
    off = if (three_d) "plotly_doubleclick" else "plotly_deselect",
    selected = plotly::attrs_selected(
      marker = marker, selectedpoints = NULL, key = NULL
    )
  )
  figure <- plotly::config(figure, modeBarButtonsToAdd = list(list(
    name = "Clear the selection",
    icon = htmlwidgets::JS("Plotly.Icons.eraseshape"),
    click = htmlwidgets::JS(
      "function(gd) { if (gd.yasomiLink) { gd.yasomiLink.clear(); } }"
    )
  )))
  htmlwidgets::onRender(figure, link_script())
}

#' Script of the selections of a linked figure
#'
#' @returns The JavaScript code of `inst/js/plotly-link.js`.
#' @noRd
link_script <- function() {
  file <- system.file("js", "plotly-link.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}

#' Menu of the groups of a linked figure
#'
#' @param figure a plotly figure on the grid, whose observations are linked
#'   with other views (see `link_trace()`).
#' @param groups the group of each unit.
#' @returns The figure with a menu below the map, whose items select the
#'   observations of the units of a group in the other views, or clear the
#'   selection. The menu emits only an event (method "skip"), which the
#'   script of `group_script()`, attached by `plotly_display()`, turns into
#'   a selection of crosstalk.
#' @noRd
with_group_menu <- function(figure, groups) {
  labels <- group_labels(groups)
  buttons <- c(
    list(list(method = "skip", label = "no group", args = list(NULL))),
    lapply(labels, function(label) {
      list(method = "skip", label = paste("group", label), args = list(label))
    })
  )
  menu <- list(
    name = "yasomi-groups", type = "dropdown", active = 0L,
    buttons = buttons, direction = "up", x = 0, xanchor = "left", y = 0,
    yanchor = "top"
  )
  figure$x$layout$updatemenus <- c(figure$x$layout$updatemenus, list(menu))
  figure
}

#' Script of the groups of the units
#'
#' @returns The JavaScript function, attached by [htmlwidgets::onRender()],
#'   that selects the observations of a group chosen in the menu of the
#'   groups (see `with_group_menu()`), and that changes the groups of the
#'   tooltips and of the menu when the slider of the partitions or the
#'   editor of the groups change them.
#' @noRd
group_script <- function() {
  file <- system.file("js", "plotly-groups.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
