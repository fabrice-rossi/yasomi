#' Share the scales of several plots
#'
#' `share_scales()` gives several plots, such as the displays of
#' [autoplot()][autoplot.som_fit()] of several maps, the same limits for the
#' scales of some aesthetics, so that their colours can be compared, e.g. in
#' a figure that combines them with patchwork.
#'
#' Each plot is built, which trains its scales on its own data; the limits
#' of a scale shared by the plots are then the range of the trained limits
#' (numerical values, in the units of the data, whatever the transformation
#' of each scale, e.g. `transform = "log10"`), or the union of their levels
#' in their order of appearance (factors). Each plot gets a copy of its
#' own scale (its palette, name, breaks and labels) with the shared limits,
#' without the message of ggplot2 about a replaced scale, so that the
#' displays keep their colours: the viridis scale, or the shades of grey
#' under the observations. The legends of the shared scales are then
#' identical, and patchwork collects them into one (`guides = "collect"` of
#' [patchwork::wrap_plots()] or [patchwork::plot_layout()]). Their titles
#' can then be changed by `& labs()`.
#'
#' A plot without a scale for an aesthetic is left as it is. The bands of
#' filled contours, such as those of the smooth u-matrix (`form =
#' "smooth"`), are computed plot by plot from the range of each one: unless
#' they are the same in every plot, they cannot be shared, and these plots
#' are left as they are, with a warning.
#' The component planes rescaled plane by plane (`common_scale = FALSE`)
#' all have the limits 0 and 1: give `common_scale = TRUE` to compare the
#' values.
#'
#' @param plots a list of ggplot objects.
#' @param aesthetics the aesthetics whose scales are shared, by default
#'   `"fill"` and `"colour"` (`"color"` is understood).
#' @param limits `NULL` (default) or a named list of limits, imposed instead
#'   of the shared limits for the aesthetics they name, e.g. `list(fill =
#'   c(0, 1))`: a numerical range, in the units of the data, or the levels
#'   of a factor.
#' @returns The list of plots, with the same names, the scales of
#'   `aesthetics` and of `limits` having the same limits.
#' @seealso [autoplot.som_fit()] for the displays of fitted maps.
#' @export
#' @examplesIf rlang::is_installed(c("ggplot2", "patchwork"))
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' maps <- list(
#'   small = fit(som_model(som_grid(5, 4, topology = "hexagonal")), X),
#'   large = fit(som_model(som_grid(12, 9, topology = "hexagonal")), X)
#' )
#' plots <- lapply(names(maps), function(name) {
#'   autoplot(maps[[name]], type = "u_matrix", form = "full") + ggtitle(name)
#' })
#' # the same colours for the same distances, a single legend
#' patchwork::wrap_plots(share_scales(plots), guides = "collect")
share_scales <- function(plots, aesthetics = c("fill", "colour"),
                         limits = NULL) {
  rlang::check_installed("ggplot2", reason = "to share the scales of plots.")
  check_plot_list(plots)
  if (!is.character(aesthetics) || anyNA(aesthetics)) {
    cli::cli_abort(
      c("{.arg aesthetics} must be a character vector",
        "x" = "{.arg aesthetics} is {.obj_type_friendly {aesthetics}}."
      )
    )
  }
  limits <- check_shared_limits(limits)
  aesthetics <- unique(c(
    ggplot2::standardise_aes_names(aesthetics), names(limits)
  ))
  built <- lapply(plots, ggplot2::ggplot_build)
  for (aesthetic in aesthetics) {
    scales <- lapply(built, function(plot) {
      plot$plot$scales$get_scales(aesthetic)
    })
    banded <- vapply(scales, is_band_scale, logical(1))
    if (!same_bands(scales[banded])) {
      warn_filled_contours(which(banded), aesthetic)
      scales[banded] <- list(NULL)
    }
    present <- !vapply(scales, is.null, logical(1))
    if (!any(present)) {
      next
    }
    shared <- limits[[aesthetic]] %||% union_limits(scales[present], aesthetic)
    for (i in which(present)) {
      discrete <- scales[[i]]$is_discrete()
      scale <- plot_scale(plots[[i]], aesthetic, discrete)
      ## a continuous scale keeps its limits transformed
      scale$limits <- if (discrete) {
        shared
      } else {
        scale$get_transformation()$transform(shared)
      }
      ## the scale of the plot is replaced: ggplot2 says so
      plots[[i]] <- suppressMessages(plots[[i]] + scale)
    }
  }
  plots
}

#' The scale of an aesthetic of a plot, to be changed
#'
#' @param plot a ggplot object.
#' @param aesthetic the name of an aesthetic, mapped by `plot`.
#' @param discrete whether the scale of `plot` for `aesthetic` is discrete.
#' @returns A copy of the scale given to `plot`, untrained, or, when it has
#'   none, the default scale of ggplot2 for `aesthetic` (e.g.
#'   [ggplot2::scale_fill_continuous()]): not the trained scale of the built
#'   plot, which keeps its palette for its own levels.
#' @noRd
plot_scale <- function(plot, aesthetic, discrete) {
  own <- plot$scales$get_scales(aesthetic)
  if (!is.null(own)) {
    return(own$clone())
  }
  name <- paste0(
    "scale_", aesthetic, if (discrete) "_discrete" else "_continuous"
  )
  getExportedValue("ggplot2", name)()
}

#' Check a list of plots
#'
#' @param plots the argument `plots` of `share_scales()`.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL`, invisibly; aborts unless `plots` is a list of ggplot
#'   objects.
#' @noRd
check_plot_list <- function(plots, call = rlang::caller_env()) {
  if (inherits(plots, "ggplot") || !is.list(plots)) {
    cli::cli_abort(
      c("{.arg plots} must be a list of ggplot objects",
        "x" = "{.arg plots} is {.obj_type_friendly {plots}}.",
        "i" = "Combine the plots with patchwork after sharing their
               scales."
      ),
      call = call
    )
  }
  ## characters: cli takes their number as the quantity of the plurals
  # nolint next: object_usage_linter. Used in a cli message.
  not_plots <- as.character(
    which(!vapply(plots, inherits, logical(1), what = "ggplot"))
  )
  if (length(not_plots) > 0L) {
    cli::cli_abort(
      c("{.arg plots} must be a list of ggplot objects",
        "x" = "Element{?s} {not_plots} of {.arg plots} {?is/are} not
               {?a ggplot object/ggplot objects}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check the limits imposed on shared scales
#'
#' @param limits the argument `limits` of `share_scales()`.
#' @param call the environment of the call, for the error messages.
#' @returns `limits`, its names standardised (`"color"` becoming
#'   `"colour"`).
#' @noRd
check_shared_limits <- function(limits, call = rlang::caller_env()) {
  if (is.null(limits)) {
    return(NULL)
  }
  named <- is.list(limits) && !is.null(names(limits)) &&
    all(nzchar(names(limits)))
  if (!named) {
    cli::cli_abort(
      c("{.arg limits} must be a named list",
        "x" = "{.arg limits} is {.obj_type_friendly {limits}}.",
        "i" = "Name the limits by aesthetic, e.g.
               {.code list(fill = c(0, 1))}."
      ),
      call = call
    )
  }
  names(limits) <- ggplot2::standardise_aes_names(names(limits))
  limits
}

#' Whether a trained scale is that of filled contours
#'
#' @param scale a trained scale, or `NULL`.
#' @returns Whether `scale` is discrete with levels that are all intervals,
#'   such as `"(0.6, 0.8]"`: the bands of filled contours
#'   ([ggplot2::geom_contour_filled()], and those of the smooth u-matrix of
#'   a sphere), which depend on the range of the data of each plot.
#' @noRd
is_band_scale <- function(scale) {
  if (is.null(scale) || !scale$is_discrete()) {
    return(FALSE)
  }
  levels <- scale$get_limits()
  length(levels) > 0L && all(grepl("^[[(].*,.*[])]$", levels))
}

#' Whether bands are the same in every plot
#'
#' @param scales trained scales of filled contours.
#' @returns Whether they all have the same levels: their union, which
#'   shares them, is then meaningful.
#' @noRd
same_bands <- function(scales) {
  levels <- lapply(scales, function(scale) scale$get_limits())
  length(levels) < 2L ||
    all(vapply(levels[-1], identical, logical(1), levels[[1]]))
}

#' Warn that the bands of filled contours are not shared
#'
#' @param indices the indices of the plots whose bands are not shared.
#' @param aesthetic the name of the aesthetic.
#' @param call the environment of the call, for the warning.
#' @returns `NULL`, invisibly, after the warning.
#' @noRd
warn_filled_contours <- function(indices, aesthetic,
                                 call = rlang::caller_env()) {
  ## characters: cli takes their number as the quantity of the plurals
  # nolint next: object_usage_linter. Used in a cli message.
  plots <- as.character(indices)
  cli::cli_warn(
    c("The {.field {aesthetic}} scale of filled contours is not shared",
      "i" = "Plot{?s} {plots} {?draws/draw} bands computed from
             {?its/their} own range{?s}, left as {?it is/they are}."
    ),
    class = "yasomi_warning_unshared_scale",
    call = call
  )
  invisible(NULL)
}

#' Union of the limits of trained scales
#'
#' @param scales the trained scales of an aesthetic, one per plot.
#' @param aesthetic the name of the aesthetic, for the error message.
#' @param call the environment of the call, for the error messages.
#' @returns The range of their limits in the units of the data (continuous
#'   scales, whose trained limits are transformed), or the union of their
#'   levels in their order of appearance (discrete scales).
#' @noRd
union_limits <- function(scales, aesthetic, call = rlang::caller_env()) {
  discrete <- vapply(scales, function(scale) scale$is_discrete(), logical(1))
  if (any(discrete) && !all(discrete)) {
    cli::cli_abort(
      c("The {.field {aesthetic}} scales of the plots cannot be shared",
        "x" = "Some are discrete, others continuous."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  values <- unlist(lapply(scales, function(scale) {
    limits <- scale$get_limits()
    if (scale$is_discrete()) {
      limits
    } else {
      scale$get_transformation()$inverse(limits)
    }
  }))
  if (all(discrete)) unique(values) else range(values, na.rm = TRUE)
}
