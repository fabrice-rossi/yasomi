## Interactive versions of the charts of groups of observations: the
## displays of a k-means, the `"bars"` display of a description and the
## `"bars"` and `"profiles"` displays of super-clusters. plotly converts the
## chart drawn by `autoplot()`, whose elements carry the text of their
## tooltips; ggiraph adds to it a transparent layer of interactive elements,
## as for the displays of the maps (see R/girafe.R).

#' Start a chart whose elements can carry tooltips
#'
#' @param data the data of the chart.
#' @param mapping its aesthetics.
#' @param tips `NULL`, or the text of the tooltip of each row of `data`,
#'   which plotly reads in the `text` aesthetic.
#' @returns A ggplot object without layer.
#' @noRd
chart_plot <- function(data, mapping, tips = NULL) {
  if (!is.null(tips)) {
    data$.tooltip <- tips
    mapping$text <- ggplot2::aes(text = .data$.tooltip)$text
  }
  ggplot2::ggplot(data, mapping)
}

#' Numbers of a tooltip
#'
#' @param x a numeric vector.
#' @returns The values with three significant digits, as strings.
#' @noRd
tip_number <- function(x) {
  vapply(x, function(value) format(signif(value, 3)), character(1))
}

#' Tooltips of the charts
#'
#' @param display a display of a chart (a list with `data`, see the top of
#'   `R/autoplot.R`).
#' @param type the chart: `"bars"`, `"profiles"`, `"sizes"` or
#'   `"projection"`.
#' @returns The HTML of the tooltip of each row of the data of the chart:
#'   for `"bars"`, the variable, the group, its mean, the overall mean, the
#'   deviation and the test value; for `"profiles"`, the observation, its
#'   group and its value; for `"sizes"`, the cluster, the level and the
#'   size; for `"projection"`, the observation and its cluster.
#' @noRd
chart_tips <- function(display, type) {
  data <- display$data
  observation_names <- function(indices) {
    names <- display$names %||% paste("observation", seq_len(max(indices)))
    html_escape(names[indices])
  }
  switch(type,
    bars = paste0(
      "<b>", html_escape(as.character(data$label)), "</b><br>",
      html_escape(as.character(data$panel)),
      ## the means of centred variables are zero, not rounding errors
      "<br>mean ", tip_number(zapsmall(c(1, data$mean), 10)[-1]),
      " (overall ", tip_number(zapsmall(c(1, data$overall), 10)[-1]),
      ")<br>",
      sprintf("%+.2f", data$deviation), " standard deviations",
      "<br>test value ", sprintf("%.1f", data$test_value)
    ),
    profiles = paste0(
      "<b>", observation_names(data$observation), "</b><br>",
      html_escape(as.character(data$panel)), "<br>",
      html_escape(as.character(data$variable)), ": ",
      ifelse(is.na(data$value), "missing", sprintf("%+.2f", data$value))
    ),
    sizes = paste0(
      "<b>cluster ", data$cluster, "</b><br>",
      if (!is.null(data$level)) {
        paste0(html_escape(as.character(data$level)), ": ")
      },
      tip_number(data$size)
    ),
    projection = {
      observed <- data$kind == "observation"
      tips <- paste("prototype of cluster", data$cluster)
      tips[observed] <- paste0(
        "<b>", observation_names(seq_len(sum(observed))), "</b><br>cluster ",
        data$cluster[observed]
      )
      tips
    }
  )
}

#' plotly figure of a chart
#'
#' @param display the display of the chart.
#' @param type the chart, or another display without tooltips.
#' @returns A plotly figure, converted from the chart by
#'   `plotly::ggplotly()`.
#' @noRd
chart_plotly <- function(display, type) {
  rlang::check_installed(c("plotly", "ggplot2"),
    reason = "to draw interactive displays."
  )
  figure <- if (type %in% c("bars", "profiles", "sizes", "projection")) {
    plotly::ggplotly(
      display$draw(chart_tips(display, type)),
      tooltip = "text"
    )
  } else {
    plotly::ggplotly(display$draw())
  }
  with_touch(figure)
}

#' Interactive layer of a chart for ggiraph
#'
#' @inheritParams chart_tips
#' @returns A layer of ggiraph, transparent, or `NULL` for the displays
#'   without tooltips. The rows of the bars are hovered as a whole, a
#'   variable being outlined in every panel; an observation is hovered
#'   along its profile; the bars of the sizes and the points of the
#'   projection carry their tooltips.
#' @noRd
chart_hover <- function(display, type) {
  if (!type %in% c("bars", "profiles", "sizes", "projection")) {
    return(NULL)
  }
  data <- display$data
  data$.tooltip <- chart_tips(display, type)
  switch(type,
    bars = {
      extent <- range(c(0, data$deviation))
      data$.centre <- mean(extent)
      data$.width <- diff(extent)
      data$.data_id <- as.character(data$label)
      ggiraph::geom_tile_interactive(
        ggplot2::aes(.data$.centre, .data$label,
          width = .data$.width, tooltip = .data$.tooltip,
          data_id = .data$.data_id
        ),
        data = data, inherit.aes = FALSE, height = 0.9, fill = "#FFFFFF",
        alpha = 0, colour = NA
      )
    },
    profiles = {
      ## one tooltip per observation: its name and its group
      data$.tooltip <- sub("<br>[^<]*$", "", data$.tooltip)
      if (nlevels(data$variable) > 1L) {
        ggiraph::geom_path_interactive(
          ggplot2::aes(.data$value, .data$variable,
            group = .data$observation, tooltip = .data$.tooltip,
            data_id = .data$observation
          ),
          data = data, inherit.aes = FALSE, alpha = 0, linewidth = 1.5,
          na.rm = TRUE
        )
      } else {
        ggiraph::geom_point_interactive(
          ggplot2::aes(.data$value, .data$variable,
            tooltip = .data$.tooltip, data_id = .data$observation
          ),
          data = data, inherit.aes = FALSE, alpha = 0, size = 3,
          na.rm = TRUE
        )
      }
    },
    sizes = {
      data$.data_id <- seq_len(nrow(data))
      data$.group <- if (is.null(data$level)) 1L else data$level
      ggiraph::geom_col_interactive(
        ggplot2::aes(.data$cluster, .data$size,
          group = .data$.group, tooltip = .data$.tooltip,
          data_id = .data$.data_id
        ),
        data = data, inherit.aes = FALSE, fill = "#FFFFFF", alpha = 0,
        colour = NA
      )
    },
    projection = {
      data$.data_id <- seq_len(nrow(data))
      ggiraph::geom_point_interactive(
        ggplot2::aes(.data$x, .data$y,
          tooltip = .data$.tooltip, data_id = .data$.data_id
        ),
        data = data, inherit.aes = FALSE, size = 3, alpha = 0,
        hover_nearest = TRUE
      )
    }
  )
}

#' Figure of ggiraph of a chart
#'
#' @inheritParams chart_plotly
#' @param ggplot whether the ggplot object is returned.
#' @returns A figure of ggiraph, or the ggplot object with its interactive
#'   layer.
#' @noRd
chart_girafe <- function(display, type, ggplot) {
  rlang::check_installed(c("ggplot2", "ggiraph"),
    reason = "to draw interactive displays."
  )
  plot <- display$draw() + chart_hover(display, type)
  if (ggplot) {
    return(plot)
  }
  ggiraph::girafe(ggobj = plot, options = som_girafe_options())
}

#' Interactive displays of a k-means clustering
#'
#' `som_plotly()` and `som_girafe()` draw the displays of a k-means (see
#' [autoplot()][autoplot.kmeans_fit()]) as interactive figures of plotly
#' and of ggiraph, with the same arguments.
#'
#' The tooltips give, for the bars, the mean of the cluster, the overall
#' mean, their difference in standard deviations and the test value; for
#' the profiles and the projection, the names of the observations (the row
#' names of the data); for the sizes, the size of each cluster and level.
#' With ggiraph, hovering a variable of the bars outlines it in every
#' cluster, and hovering a profile outlines the observation.
#'
#' The figures of plotly are converted from the charts of `autoplot()` by
#' [plotly::ggplotly()], which draws their legends on the right.
#'
#' @inheritParams autoplot.kmeans_fit
#' @param object a k-means clustering, an object of class `"kmeans_fit"`
#'   (see [fit()][fit.kmeans_model()]).
#' @param ggplot for `som_girafe()`: whether the ggplot object is returned
#'   rather than the figure, with its interactive layer, e.g. to combine
#'   several displays with patchwork (see [som_girafe()]).
#' @returns A plotly figure or a figure of ggiraph (an htmlwidget, see
#'   [plotly::plot_ly()] and [ggiraph::girafe()]), or with `ggplot = TRUE` a
#'   ggplot object.
#' @seealso [autoplot()][autoplot.kmeans_fit()] for the static displays.
#' @family k-means
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("ggplot2", "plotly"))
#' km <- fit(kmeans_model(3, scaling = "unit_variance"), iris[1:4])
#' som_plotly(km)
#' som_plotly(km, type = "sizes", fill = iris$Species)
#' @examplesIf rlang::is_installed(c("ggplot2", "ggiraph"))
#' som_girafe(km)
#' som_girafe(km, type = "profiles")
#' @name som_plotly.kmeans_fit
#' @export
som_plotly.kmeans_fit <- function(object,
                                  type = c(
                                    "bars", "profiles", "sizes",
                                    "projection", "training", "weights"
                                  ),
                                  data = NULL, fill = NULL, form = NULL,
                                  threshold = 2, ...) {
  rlang::check_dots_empty()
  fill_label <- argument_label(rlang::enquo(fill))
  type <- if (missing(type)) {
    kmeans_default_type(object, data)
  } else {
    match.arg(type)
  }
  given <- given_arguments(kmeans_display_arguments())
  options <- list(
    data = data, fill = fill, form = form, threshold = threshold,
    fill_label = fill_label
  )
  chart_plotly(kmeans_display(object, type, options, given), type)
}

#' @rdname som_plotly.kmeans_fit
#' @export
som_girafe.kmeans_fit <- function(object,
                                  type = c(
                                    "bars", "profiles", "sizes",
                                    "projection", "training", "weights"
                                  ),
                                  data = NULL, fill = NULL, form = NULL,
                                  threshold = 2, ..., ggplot = FALSE) {
  rlang::check_dots_empty()
  check_flag(ggplot)
  fill_label <- argument_label(rlang::enquo(fill))
  type <- if (missing(type)) {
    kmeans_default_type(object, data)
  } else {
    match.arg(type)
  }
  given <- given_arguments(kmeans_display_arguments())
  options <- list(
    data = data, fill = fill, form = form, threshold = threshold,
    fill_label = fill_label
  )
  chart_girafe(kmeans_display(object, type, options, given), type, ggplot)
}
