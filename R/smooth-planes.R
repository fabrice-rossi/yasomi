## Smooth component planes, shared by the self-organising maps and the GTM:
## the values of the units interpolated at the nodes of a regular grid, and
## their plot.

#' Smooth surfaces of values of the units of a map
#'
#' The values of the units are interpolated at the nodes of the smooth
#' displays of a GTM (see `surface_grid()`), by Gaussian radial basis
#' functions on overlapping boxes (see `terrain_interp()`): from the
#' positions of the units, continued across the edges of a cylinder or a
#' torus (see `wrap_copies()`) or of the map of a sphere (see
#' `sphere_edge_copies()`), and along the row of a line or a ring, over the
#' height of a unit. A unit without a value (`NA`) is left out of the
#' interpolation of its column, whose boxes still cover all the units. The
#' values are centred on their mean before the interpolation, which is
#' linear: the Gaussian functions have no constant term, and the surface
#' of values far from 0 would dip between the units and away from them.
#'
#' @param grid the prior structure.
#' @param values a matrix of values, one row per unit and one column per
#'   surface.
#' @returns A data frame with one row per node, columns `x` and `y`, then
#'   one column per column of `values`, named `value1`, `value2`, ...,
#'   and `inside`, whether the node is on the map (always, but on a
#'   sphere).
#' @noRd
unit_surface <- function(grid, values) {
  values <- as.matrix(values)
  nodes <- surface_grid(grid, magnification_nodes(grid))
  targets <- nodes$positions
  points <- unname(grid$pts)
  rows <- seq_len(grid$size)
  copies <- if (is_sphere(grid)) {
    sphere_edge_copies(grid, grid$sphere)
  } else if (is_wrapped(grid)) {
    wrap_copies(grid, points, margin = 2)
  }
  if (length(copies$index) > 0L) {
    points <- rbind(points, copies$points)
    rows <- c(rows, copies$index)
  }
  if (!is_sphere(grid) && grid$ydim == 1L) {
    ## the values along the row, repeated over the height of a unit
    targets[, 2] <- points[1, 2]
  }
  known <- !is.na(values[rows, , drop = FALSE])
  centres <- colMeans(values, na.rm = TRUE)
  values <- sweep(values, 2L, centres)
  surfaces <- matrix(NA_real_, nrow(targets), ncol(values))
  complete <- colSums(!known) == 0L
  ## the complete columns share the boxes of a single interpolant
  if (any(complete)) {
    model <- terrain_interp(points, values[rows, complete, drop = FALSE],
      depth = choose_depth(nrow(points)), delta = 1.1
    )
    surfaces[, complete] <- stats::predict(model, targets)
  }
  for (j in which(!complete & colSums(known) > 0L)) {
    kept <- known[, j]
    model <- terrain_interp(points[kept, , drop = FALSE],
      values[rows[kept], j],
      depth = choose_depth(sum(kept)), delta = 1.1, region = points
    )
    surfaces[, j] <- stats::predict(model, targets)
  }
  result <- data.frame(x = nodes$positions[, 1], y = nodes$positions[, 2])
  for (j in seq_len(ncol(values))) {
    result[[paste0("value", j)]] <- surfaces[, j] + centres[j]
  }
  result$inside <- nodes$inside %||% rep(TRUE, nrow(targets))
  result
}

#' Smooth component planes from their surfaces
#'
#' @param surface the surfaces, with columns `x`, `y`, `value1`, `value2`,
#'   ... and optionally `inside` (see `unit_surface()` and
#'   `latent_surface()`).
#' @param labels the name of each plane.
#' @returns A data frame with one row per node of each plane and columns
#'   `x`, `y`, `variable` (a factor of the labels, in their order),
#'   `value`, `relative` (the values of each plane rescaled to \[0, 1\]
#'   over the nodes on the map, 0.5 for a constant plane, `NA` where the
#'   value is missing) and `inside`.
#' @noRd
smooth_planes_frame <- function(surface, labels) {
  inside <- surface$inside %||% rep(TRUE, nrow(surface))
  pieces <- lapply(seq_along(labels), function(j) {
    value <- surface[[paste0("value", j)]]
    on_map <- inside & !is.na(value)
    relative <- rep(0.5, length(value))
    if (any(on_map)) {
      limits <- range(value[on_map])
      if (limits[2] > limits[1]) {
        relative <- (value - limits[1]) / (limits[2] - limits[1])
      }
    }
    relative[is.na(value)] <- NA
    data.frame(
      x = surface$x, y = surface$y, variable = labels[j],
      value = value, relative = relative, inside = inside
    )
  })
  full <- do.call(rbind, pieces)
  full$variable <- factor(full$variable, levels = labels)
  full
}

#' Data of smooth component planes
#'
#' @param full the planes (see `smooth_planes_frame()`).
#' @returns Its columns `x`, `y`, `variable`, `value` and `relative`, the
#'   values of the nodes outside the map of a sphere set to `NA`.
#' @noRd
smooth_planes_data <- function(full) {
  data <- full[c("x", "y", "variable", "value", "relative")]
  data$value[!full$inside] <- NA
  data$relative[!full$inside] <- NA
  rownames(data) <- NULL
  data
}

#' Plot of smooth component planes
#'
#' @param full the planes (see `smooth_planes_frame()`); the values outside
#'   the map of a sphere continue it, for its bands.
#' @param grid the prior structure.
#' @param common_scale whether the planes share their scale, rather than
#'   being rescaled one by one.
#' @param grey whether the planes are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @returns A ggplot, one facet per plane: a raster of the nodes, or on a
#'   sphere fine bands clipped to the outline of the map (see
#'   `plane_bands()`).
#' @noRd
smooth_planes_plot <- function(full, grid, common_scale, grey = FALSE) {
  column <- if (common_scale) "value" else "relative"
  scale <- if (common_scale) {
    continuous_fill(grey, na.value = NA)
  } else {
    ## the limits keep the breaks when every value is 0.5
    continuous_fill(grey,
      limits = c(0, 1), breaks = c(0, 1), labels = c("min", "max"),
      na.value = NA
    )
  }
  layer <- if (is_sphere(grid)) {
    ## the edges in the colour of the band hide the seams between bands
    ggplot2::geom_polygon(
      ggplot2::aes(
        group = .data$group, subgroup = .data$subgroup, fill = .data$fill,
        colour = ggplot2::after_scale(.data$fill)
      ),
      data = plane_bands(full, grid, column), linewidth = 0.2
    )
  } else {
    ggplot2::geom_raster(ggplot2::aes(fill = .data[[column]]),
      data = smooth_planes_data(full)
    )
  }
  ggplot2::ggplot(mapping = ggplot2::aes(.data$x, .data$y)) +
    layer +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable)) +
    scale +
    ggplot2::labs(fill = "value") +
    map_layers()
}

#' The forms of the component planes
#'
#' @param form `NULL`, or the forms chosen: at most one of `"cells"` and
#'   `"smooth"` for the numerical planes, and one of `"bars"`, `"main"` and
#'   `"props"` for the factors.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `smooth`, whether the numerical planes are smooth,
#'   and `factor`, the form of the factors or `NULL` (see `factor_form()`).
#' @noRd
plane_forms <- function(form, call) {
  if (is.null(form)) {
    return(list(smooth = FALSE, factor = NULL))
  }
  form <- rlang::arg_match(form, c("cells", "smooth", "bars", "main", "props"),
    multiple = TRUE, error_call = call
  )
  numerical <- intersect(form, c("cells", "smooth"))
  factor <- intersect(form, c("bars", "main", "props"))
  if (length(numerical) > 1L || length(factor) > 1L) {
    cli::cli_abort(
      c("{.arg form} gives a single form to each kind of plane",
        "x" = "{.arg form} is {.val {form}}.",
        "i" = "Choose {.val cells} or {.val smooth} for the numerical
               planes, and {.val bars}, {.val main} or {.val props} for the
               factors."
      ),
      call = call
    )
  }
  list(
    smooth = identical(numerical, "smooth"),
    factor = if (length(factor) == 1L) factor
  )
}

#' Smooth planes of values of the units
#'
#' @param grid the prior structure.
#' @param values a list of planes: the value of each unit (`NA` for a unit
#'   without one).
#' @param labels the name of each plane.
#' @param common_scale whether the planes share their scale.
#' @param grey whether the planes are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` (see `smooth_planes_data()`), `draw` (see
#'   `smooth_planes_plot()`), `full` (see `smooth_planes_frame()`),
#'   `smooth` (`TRUE`), `planes`: for each plane, named by its label, its
#'   `kind` (`"value"`) and the `values` of the units, for the tooltips (see
#'   `plane_tips()`), and `outline`, the outline of the surfaces (see
#'   `latent_outline()`), to which the borders are clipped.
#' @noRd
smooth_unit_planes <- function(grid, values, labels, common_scale, grey,
                               call) {
  if (grid$size < 2L) {
    cli::cli_abort(
      c("The smooth planes need a map with at least two units",
        "x" = "The map has a single unit."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  full <- smooth_planes_frame(
    unit_surface(grid, do.call(cbind, values)), labels
  )
  planes <- lapply(values, function(value) {
    list(kind = "value", values = value)
  })
  list(
    data = smooth_planes_data(full),
    draw = function() smooth_planes_plot(full, grid, common_scale, grey),
    full = full, smooth = TRUE,
    planes = stats::setNames(planes, labels),
    outline = latent_outline(grid)
  )
}
