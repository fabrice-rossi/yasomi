## Interactive displays of a GTM with ggiraph: som_girafe() draws the
## displays of autoplot.gtm_fit() and adds, over them, the interactive layer
## of ggiraph. The smooth displays have no cells: their units are
## transparent points, hovered from anywhere (the nearest one) and shown
## only when hovered, so that the latent grid is not drawn; the displays in
## cells keep the cells of the units. The posterior means carry the
## tooltips of the observations, with a small map of their
## responsibilities.

#' Interactive displays of a generative topographic mapping with ggiraph
#'
#' This method of [som_girafe()] draws the displays of a generative
#' topographic mapping (GTM, see [autoplot.gtm_fit()]) as interactive
#' figures of ggiraph.
#'
#' The posterior means of the observations (`type = "means"`) have the
#' tooltips of the observations: the name of each observation, its unit of
#' largest responsibility and that responsibility, and the parts chosen by
#' `tooltip`: `"value"`, the value of `colour`; `"group"`, the group of its
#' unit (see `borders`); `"responsibilities"`, a small map of its
#' responsibilities, a disc on each unit whose area is proportional to its
#' responsibility (the units of less than 2% of the largest one are left
#' out), with the posterior mean as a white dot; `"glyph"`, the glyph of the
#' prototype of its unit. An observation hovered is outlined with the other
#' observations of its unit.
#'
#' The displays on the map have the tooltips of the units of
#' [som_plotly()]: the index of a unit, its number of observations (those
#' whose unit of largest responsibility it is) and the parts chosen by
#' `tooltip`, `"value"` being the value displayed at the unit (the
#' magnification factor, the posterior mass, the responsibility, the
#' variable of a component plane). The units of the smooth displays only
#' sample the latent space and are not drawn: the nearest unit of the
#' pointer is shown as a dot, in every component plane; the displays in
#' cells (`form = "cells"`) outline the cell of the unit. The units of the
#' projection are its prototypes.
#'
#' @param object a fitted GTM, an object of class `"gtm_fit"` (see
#'   [fit.gtm_model()]).
#' @param type the display (see [autoplot.gtm_fit()]).
#' @param new_data,colour,labels,background,form,observation the options of
#'   the displays of the observations and of the values on the map (see
#'   [autoplot.gtm_fit()]).
#' @param variables,planes,data,common_scale,order,fade the options of the
#'   component planes (see [autoplot.gtm_fit()]).
#' @param values,glyph,global_scale,clock the glyphs of the `"prototypes"`
#'   display (see [autoplot.gtm_fit()]), and of the tooltips, stars by
#'   default on the other displays (see [som_plotly()]).
#' @param borders the borders between groups of units (see
#'   [autoplot.gtm_fit()]).
#' @param tooltip the parts of the tooltips, among `"observations"`,
#'   `"group"`, `"value"`, `"glyph"`, `"prototype"` and `"responsibilities"`
#'   (see Details); `NULL` or `character()` for the index and the number of
#'   observations of the units, and the names and units of the
#'   observations, only. The glyphs are left out of the tooltips of the
#'   component planes and of the posterior means unless `tooltip` is given.
#' @param glyph_size the width of the glyphs and of the maps of the
#'   responsibilities of the tooltips, in pixels, 120 by default.
#' @param ggplot whether to return the ggplot object, with the interactive
#'   layer, rather than the figure of ggiraph.
#' @param ... not used.
#' @returns A figure of ggiraph (an htmlwidget, see [ggiraph::girafe()]), or
#'   with `ggplot = TRUE` a ggplot object.
#' @seealso [autoplot.gtm_fit()] for the static displays.
#' @family graphical tools
#' @family GTM
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
#'
#' som_girafe(gtm, colour = iris$Species)
#' som_girafe(gtm, type = "magnification")
#' som_girafe(gtm, type = "components")
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph", "patchwork"))
#'
#' # the posterior means and the component planes: an observation hovered
#' # shows its unit in every plane
#' combined <- patchwork::wrap_plots(
#'   som_girafe(gtm, colour = iris$Species, ggplot = TRUE),
#'   som_girafe(gtm, type = "components", ggplot = TRUE)
#' )
#' ggiraph::girafe(ggobj = combined, options = som_girafe_options())
#' @export
som_girafe.gtm_fit <- function(object,
                               type = c(
                                 "means", "responsibilities", "magnification",
                                 "mass", "components", "prototypes",
                                 "projection", "training", "saliency"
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
                               tooltip = c(
                                 "observations", "group", "value", "glyph",
                                 "responsibilities"
                               ),
                               glyph_size = 120,
                               ggplot = FALSE,
                               ...) {
  rlang::check_dots_empty()
  ## the label must be taken before the argument is evaluated
  colour_label <- argument_label(rlang::enquo(colour))
  type <- match.arg(type)
  given <- given_arguments(
    c(gtm_display_arguments(), "tooltip", "glyph_size")
  )
  tooltip <- gtm_girafe_tooltip(tooltip, type, "tooltip" %in% given)
  check_flag(ggplot)
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  options <- list(
    new_data = new_data, colour = colour, labels = labels,
    background = background, form = form, observation = observation,
    variables = variables, planes = planes, data = data,
    common_scale = common_scale, order = order,
    fade = fade, values = values, glyph = glyph,
    global_scale = global_scale, clock = clock, borders = borders,
    tooltip = tooltip, glyph_size = glyph_size,
    colour_label = colour_label, values_label = "values"
  )
  plot <- gtm_girafe_display(object, type, options, given)
  if (ggplot) {
    return(plot)
  }
  ggiraph::girafe(ggobj = plot, options = som_girafe_options())
}

#' Parts of the tooltips of an interactive display of a GTM
#'
#' @param tooltip the `tooltip` argument of `som_girafe.gtm_fit()`.
#' @param type the display.
#' @param given whether the argument was given.
#' @param call the environment of the call, for the error messages.
#' @returns The parts: by default, no glyph in the displays that hold a
#'   tooltip per cell of each plane, or per observation.
#' @noRd
gtm_girafe_tooltip <- function(tooltip, type, given,
                               call = rlang::caller_env()) {
  tooltip <- tooltip_parts(tooltip, gtm_tooltip_parts(), call)
  if (type %in% c("components", "means") && !given) {
    tooltip <- setdiff(tooltip, "glyph")
  }
  tooltip
}

#' Parts of the tooltips of the interactive displays of a GTM
#'
#' @returns The parts of the tooltips of `som_girafe()` (see
#'   `girafe_tooltip_parts()`), and the maps of the responsibilities of the
#'   observations.
#' @noRd
gtm_tooltip_parts <- function() {
  c(girafe_tooltip_parts(), "responsibilities")
}

#' Interactive display of ggiraph of a fitted GTM
#'
#' @param object a fitted GTM.
#' @param type the display.
#' @param options a list of the arguments of `som_girafe.gtm_fit()`, plus
#'   the label of the `colour` argument.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @returns The ggplot object of the display, with the interactive layer of
#'   ggiraph.
#' @noRd
gtm_girafe_display <- function(object, type, options, given,
                               call = rlang::caller_env()) {
  ## the arguments of the tooltips; those of the glyphs are already used
  ## by the display of the prototypes
  extra <- if (type == "prototypes") {
    c("tooltip", "glyph_size")
  } else if (!type %in% c("training", "saliency")) {
    c("tooltip", "glyph", "glyph_size", "global_scale", "clock")
  }
  display <- gtm_display(object, type, options, given, call, extra)
  plot <- display$draw()
  if (type %in% c("training", "saliency")) {
    return(plot)
  }
  grid <- object$model$grid
  size <- grid$size
  bordered <- "borders" %in% gtm_display_used(type) &&
    !is.null(options$borders)
  groups <- if (bordered) {
    check_unit_values(options$borders, size, arg = "borders", call = call)
  }
  ## the tooltips of the display of the prototypes draw its glyphs
  drawn <- if (type == "prototypes") display
  tips <- unit_tips(object, options, given, groups, call,
    drawn = drawn, shown = gtm_shown_variables(type, display)
  )
  units <- seq_len(size)
  cells <- if (!is.null(display$smooth)) {
    ## the planes of a formula, whose forms include those of the factors
    !display$smooth
  } else {
    type != "prototypes" &&
      match.arg(options$form, c("smooth", "cells")) == "cells"
  }
  unit_tooltips <- function(value) {
    girafe_tooltips(tips, units, tip_text(tips, units, value))
  }
  hover <- switch(type,
    means = gtm_means_hover(object, display$data, options, tips, groups, call),
    responsibilities = gtm_responsibility_hover(
      object, options, unit_tooltips, cells, call
    ),
    magnification = gtm_unit_hover(grid, unit_tooltips(
      fill_value(magnification(object), "magnification")
    ), cells),
    mass = gtm_unit_hover(grid, unit_tooltips(fill_value(
      gtm_mass(object, options$new_data, call), "posterior mass"
    )), cells),
    components = gtm_planes_hover(
      object, display, tips, cells, inherits(plot, "patchwork")
    ),
    prototypes = gtm_unit_hover(
      grid, unit_tooltips(counts_value(display, size)),
      cells = FALSE
    ),
    projection = projection_hover(object, display$data, tips)
  )
  if (inherits(plot, "patchwork")) {
    ## the planes of several kinds, a plot each (see `gtm_planes_display()`)
    for (k in seq_along(hover)) {
      plot[[k]] <- plot[[k]] + hover[[k]]
    }
    return(plot)
  }
  plot + hover
}

#' Interactive component planes of a GTM
#'
#' @param object a fitted GTM.
#' @param display the display of the planes (see `gtm_components_display()`
#'   and `gtm_planes_display()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param cells whether the planes are drawn in cells.
#' @param split whether the planes are plots combined by patchwork.
#' @returns A layer of ggiraph, or a list of layers, one per plot, when
#'   `split` is `TRUE`: the cells of the units (see `components_hover()`)
#'   or transparent points at the units (see `gtm_components_hover()`),
#'   whose tooltips give the value of each plane at the unit, its prototype
#'   or the planes of a formula (see `gtm_plane_tips()`).
#' @noRd
gtm_planes_hover <- function(object, display, tips, cells, split) {
  planes <- if (is.null(display$specs)) {
    prototype_plane_tips(object, levels(display$data$variable))
  } else {
    gtm_plane_tips(display$specs)
  }
  if (cells) {
    return(components_hover(object, display, tips, split, planes))
  }
  gtm_components_hover(object, planes, tips, split)
}

#' Values of the component planes of the variables of a GTM in the
#' tooltips of the units
#'
#' @param object a fitted GTM of vector data.
#' @param variables the names of the variables.
#' @returns A list with one element per variable, as `plane_tips()`: its
#'   `label`, its `kind` (`"value"`) and `value`, the HTML text of the
#'   prototype of each unit.
#' @noRd
prototype_plane_tips <- function(object, variables) {
  prototypes <- original_prototypes(
    object, match(variables, original_variable_names(object))
  )
  lapply(seq_along(variables), function(k) {
    list(
      label = variables[k], kind = "value",
      value = paste0(
        "<b>", html_escape(variables[k]), ": ",
        format_values(prototypes[, k]), "</b>"
      )
    )
  })
}

#' Interactive units of a display of a GTM
#'
#' @param grid the prior structure.
#' @param tooltips the HTML of the tooltip of each unit.
#' @param cells whether the display draws the cells of the units.
#' @returns A layer of ggiraph: the transparent cells of the units, or
#'   transparent points at the units, hovered from anywhere (the nearest
#'   one), which carry their tooltips, the unit being their `data_id`.
#' @noRd
gtm_unit_hover <- function(grid, tooltips, cells) {
  if (cells) {
    return(unit_hover(grid, tooltips))
  }
  points <- unit_points(grid)
  points$.tooltip <- tooltips
  hover_points(points, size = 1.5)
}

#' Positions of the units in the displays
#'
#' @param grid the prior structure.
#' @returns A data frame with one row per unit and columns `x`, `y` and
#'   `unit`.
#' @noRd
unit_points <- function(grid) {
  data.frame(
    x = grid$pts[, 1], y = grid$pts[, 2], unit = seq_len(grid$size)
  )
}

#' Interactive display of the responsibilities for an observation
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`new_data`, `observation`).
#' @param unit_tooltips a function giving the tooltips of the units from
#'   the HTML text of their values.
#' @param cells whether the display draws the cells of the units.
#' @param call the environment of the call, for the error messages.
#' @returns Layers of ggiraph: the units, with their responsibility for the
#'   observation in their tooltips, and the posterior mean of the
#'   observation, with its name.
#' @noRd
gtm_responsibility_hover <- function(object, options, unit_tooltips, cells,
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
  mean$unit <- which.max(row)
  mean$.tooltip <- paste0(
    "<b>", tooltip_names(names, nrow(responsibilities))[index],
    "</b><br>posterior mean"
  )
  list(
    gtm_unit_hover(
      grid, unit_tooltips(fill_value(row, "responsibility")), cells
    ),
    hover_points(mean, size = 3)
  )
}

#' Names of observations for the tooltips
#'
#' @param names `NULL` or the names of the observations.
#' @param n the number of observations.
#' @returns The names, or `observation 1`, `observation 2`, ..., escaped
#'   for HTML.
#' @noRd
tooltip_names <- function(names, n) {
  if (is.null(names)) {
    names <- paste("observation", seq_len(n))
  }
  html_escape(names)
}

#' Interactive smooth component planes of a GTM
#'
#' @param object a fitted GTM.
#' @param planes the values of the planes in the tooltips (see
#'   `plane_tips()`).
#' @param tips the tooltips of the units (see `unit_tips()`).
#' @param split whether the planes are plots combined by patchwork.
#' @returns A layer of ggiraph, or a list of layers, one per plane, when
#'   `split` is `TRUE`: transparent points at the units in each plane,
#'   whose tooltips give the value of the plane at the unit, the variable
#'   of a plane being highlighted on the glyphs, the unit being their
#'   `data_id`.
#' @noRd
gtm_components_hover <- function(object, planes, tips, split = FALSE) {
  labels <- vapply(planes, `[[`, "", "label")
  names <- if (inherits(object, "som_numeric")) {
    original_variable_names(object)
  }
  ## the variables highlighted on the glyphs of the tooltips
  axes <- match(labels, tips$variables %||% names)
  grid <- object$model$grid
  units <- seq_len(grid$size)
  pieces <- lapply(seq_along(planes), function(k) {
    plane <- unit_points(grid)
    plane$variable <- factor(labels[k], levels = labels)
    plane$.tooltip <- girafe_tooltips(
      tips, units, tip_text(tips, units, planes[[k]]$value),
      highlight = axes[k]
    )
    plane
  })
  if (split) {
    return(lapply(pieces, hover_points, size = 1.5))
  }
  hover_points(do.call(rbind, pieces), size = 1.5)
}

#' Interactive posterior means of the observations of a GTM
#'
#' @param object a fitted GTM.
#' @param points the data of the display of the means (see
#'   `gtm_means_display()`).
#' @param options the options of the display (`new_data`, `tooltip`,
#'   `glyph_size` and `colour_label`).
#' @param tips the tooltips of the units (see `unit_tips()`), for the
#'   glyphs of the prototypes.
#' @param groups `NULL` or the group of each unit.
#' @param call the environment of the call, for the error messages.
#' @returns A layer of ggiraph: transparent points over the posterior means,
#'   whose tooltips describe the observations (see `som_girafe.gtm_fit()`),
#'   their unit being their `data_id`.
#' @noRd
gtm_means_hover <- function(object, points, options, tips, groups, call) {
  parts <- options$tooltip
  responsibilities <- gtm_responsibilities(
    object, options$new_data,
    call = call
  )$responsibilities
  n <- nrow(responsibilities)
  names <- tooltip_names(rownames(responsibilities), n)
  largest <- responsibilities[cbind(seq_len(n), points$unit)]
  text <- paste0(
    "<b>", names, "</b><br>unit ", points$unit, ", responsibility ",
    format_values(largest)
  )
  if ("group" %in% parts && !is.null(groups)) {
    group <- groups[points$unit]
    grouped <- !is.na(group)
    text[grouped] <- paste0(
      text[grouped], ", group ", html_escape(format_values(group[grouped]))
    )
  }
  if ("value" %in% parts && !is.null(points$colour)) {
    text <- paste0(
      text, "<br>", html_escape(options$colour_label), ": ",
      html_escape(format_values(points$colour))
    )
  }
  svg <- character(n)
  width <- rep(180, n)
  if ("responsibilities" %in% parts) {
    check_number(options$glyph_size,
      positive = TRUE, arg = "glyph_size", call = call
    )
    maps <- responsibility_svg(
      object$model$grid, responsibilities, as.matrix(points[c("x", "y")]),
      options$glyph_size
    )
    svg <- maps$svg
    width <- pmax(width, maps$width)
  }
  if (!is.null(tips$glyphs)) {
    glyphs <- lapply(points$unit, function(unit) {
      glyph_svg(tips$glyphs$values[[unit]], tips$glyphs$meta)
    })
    svg <- paste0(svg, vapply(glyphs, `[[`, character(1), "svg"))
    width <- pmax(width, vapply(glyphs, `[[`, numeric(1), "width"))
  }
  points$.tooltip <- paste0(
    "<div style=\"max-width:", svg_number(width), "px\">", text, "</div>",
    svg
  )
  hover_points(points, size = 1.5)
}

#' Maps of the responsibilities of observations, as SVG
#'
#' Each map draws the outline of the latent space and a disc on each unit,
#' whose area is proportional to the responsibility of the unit, the
#' largest one filling a disc of the spacing of the units, and the
#' posterior mean as a white dot.
#'
#' @param grid the prior structure.
#' @param responsibilities the responsibilities (observations x units).
#' @param means the posterior means of the observations, a two-column
#'   matrix in the coordinates of the displays.
#' @param size the width of the maps, in pixels.
#' @param threshold the units of less than `threshold` times the largest
#'   responsibility are left out.
#' @param max_units the largest number of discs drawn, the largest
#'   responsibilities first.
#' @returns A list: `svg`, the SVG element of the map of each observation,
#'   and `width`, its width in pixels.
#' @noRd
responsibility_svg <- function(grid, responsibilities, means, size,
                               threshold = 0.02, max_units = 80L) {
  outline <- latent_outline(grid)
  box <- apply(outline, 2, range)
  span <- box[2, ] - box[1, ]
  ## pixels per unit of the coordinates of the displays, in which
  ## neighbouring units are about one apart
  scale <- size / span[1]
  height <- span[2] * scale
  margin <- 4
  px <- function(x) margin + (x - box[1, 1]) * scale
  py <- function(y) margin + (box[2, 2] - y) * scale
  frame <- sprintf(
    "<polygon points=\"%s\" fill=\"#F4F4F4\" stroke=\"#BBBBBB\"/>",
    svg_points(px(outline[, 1]), py(outline[, 2]))
  )
  radius <- 0.5 * scale
  x <- px(grid$pts[, 1])
  y <- py(grid$pts[, 2])
  accent <- highlight_colour()
  svg <- vapply(seq_len(nrow(responsibilities)), function(i) {
    row <- responsibilities[i, ]
    top <- max(row)
    shown <- which(row >= threshold * top)
    shown <- shown[order(row[shown], decreasing = TRUE)]
    shown <- utils::head(shown, max_units)
    discs <- sprintf(
      "<circle cx=\"%s\" cy=\"%s\" r=\"%s\"/>",
      svg_number(x[shown]), svg_number(y[shown]),
      svg_number(radius * sqrt(row[shown] / top))
    )
    sprintf(
      paste0(
        "<svg width=\"%s\" height=\"%s\"",
        " style=\"display:block;margin:6px auto 2px\">%s",
        "<g fill=\"%s\" fill-opacity=\"0.75\">%s</g>",
        "<circle cx=\"%s\" cy=\"%s\" r=\"2.5\" fill=\"#FFFFFF\"",
        " stroke=\"#000000\"/></svg>"
      ),
      svg_number(size + 2 * margin), svg_number(height + 2 * margin), frame,
      accent, paste(discs, collapse = ""),
      svg_number(px(means[i, 1])), svg_number(py(means[i, 2]))
    )
  }, character(1))
  list(svg = svg, width = size + 2 * margin)
}
