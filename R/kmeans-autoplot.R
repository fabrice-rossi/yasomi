## Displays of a k-means, and of groups of observations: the clusters of a
## k-means and the super-clusters of a map share the bars of their
## description (see `description_bars()` in R/explain.R) and the profiles of
## their observations. Each display is built by an internal function
## returning `list(data, draw)` (see the top of R/autoplot.R).

#' Display a k-means clustering
#'
#' `autoplot()` draws a k-means clustering, and `fortify()` gives the data
#' of its displays as a data frame. A k-means has no map: its displays are
#' charts of its clusters, whose axes name the variables.
#'
#' The display is chosen by `type`:
#'
#' - `"bars"` (default for vector data, or when `data` is given): one panel
#'   per cluster, with one horizontal bar per variable, or per level of a
#'   factor: the difference between the mean of the cluster and the overall
#'   mean, in standard deviations, red above the mean and blue below. The
#'   bars whose test value is below `threshold` in absolute value are pale.
#'   It is the `"bars"` display of the description of the clusters (see
#'   [describe_units()] and [autoplot()][autoplot.som_description()]): the
#'   prototypes of a standard k-means are the means of its clusters;
#' - `"profiles"`: one panel per cluster, with one line per observation of
#'   the cluster, through its values of the numerical variables in standard
#'   deviations from their overall means, and a thick line through the
#'   means of the cluster;
#' - `"sizes"` (default otherwise): the sizes of the clusters, as bars. With
#'   `fill`, a categorical variable, each bar is split between its levels;
#' - `"projection"`: the observations, coloured by cluster, and the
#'   prototypes, as numbered discs, on the first two principal axes of the
#'   data (vector data only);
#' - `"training"`: the quantisation error after each assignment of the
#'   observations, for the start that is kept;
#' - `"weights"`: the adaptive weights of the variables, or of several
#'   dissimilarities, as for a map (see [autoplot()][autoplot.som_fit()]):
#'   the share of each one in the dispersion during the training (`form =
#'   "history"`, default) or at its end (`form = "bars"`).
#'
#' `"bars"` and `"profiles"` describe the clusters by the training
#' variables of a k-means of vector data, in the units of the data, or by
#' the variables of `data`. The means and the standard deviations are
#' weighted by the weights of the observations.
#'
#' @param object,model a k-means clustering, an object of class
#'   `"kmeans_fit"` (see [fit()][fit.kmeans_model()]).
#' @param type the display (see Details).
#' @param data for `"bars"` and `"profiles"`: `NULL` (default) for the
#'   training variables of a k-means of vector data, or a data frame, a
#'   matrix or a vector of variables, with one row per training observation
#'   (see [describe_units()]).
#' @param fill for `"sizes"`: `NULL` (default) or a factor, a character or
#'   a logical vector with one value per training observation.
#' @param form for `"weights"`: `"history"` (default) or `"bars"`.
#' @param threshold for `"bars"`: the absolute test value below which a bar
#'   is pale.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame:
#'
#'   - `"bars"`: the description of the clusters (see [describe_units()]),
#'     with the columns of its `"bars"` display (see
#'     [fortify()][fortify.som_description()]);
#'   - `"profiles"`: one row per observation and numerical variable, with
#'     columns `group` (the cluster), `panel` (the title of its panel, with
#'     its size), `observation` (the index of the observation), `variable`,
#'     `value` (in standard deviations from the overall mean) and `centre`
#'     (the mean of the cluster);
#'   - `"sizes"`: one row per cluster, or per cluster and level of `fill`,
#'     with columns `cluster`, `level` (with `fill`) and `size` (the total
#'     weight of the observations);
#'   - `"projection"`: one row per observation, when the data are kept,
#'     then one per prototype, with columns `kind` (`"observation"` or
#'     `"prototype"`), `cluster`, `x` and `y`;
#'   - `"training"`: the training trace, with the index of each
#'     `assignment`;
#'   - `"weights"`: as for a map (see [fortify()][fortify.som_fit()]).
#' @seealso [describe_units()], [summary()][summary.kmeans_fit()] and
#'   [variable_importance()] to describe a k-means by numbers.
#' @family k-means
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' km <- fit(kmeans_model(3, scaling = "unit_variance"), iris[1:4])
#' autoplot(km)
#' autoplot(km, type = "profiles")
#' autoplot(km, type = "sizes", fill = iris$Species)
#' autoplot(km, type = "projection")
#' # described by a variable that was not used to fit it
#' autoplot(km, data = iris["Species"])
#' head(fortify(km, type = "sizes"))
#' @exportS3Method ggplot2::autoplot
autoplot.kmeans_fit <- function(object,
                                type = c(
                                  "bars", "profiles", "sizes", "projection",
                                  "training", "weights"
                                ),
                                data = NULL, fill = NULL, form = NULL,
                                threshold = 2, ...) {
  rlang::check_dots_empty()
  ## the label must be taken before the argument is evaluated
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
  kmeans_display(object, type, options, given)$draw()
}

#' @rdname autoplot.kmeans_fit
#' @exportS3Method ggplot2::fortify
fortify.kmeans_fit <- function(model, data,
                               type = c(
                                 "bars", "profiles", "sizes", "projection",
                                 "training", "weights"
                               ),
                               fill = NULL, form = NULL, threshold = 2,
                               ...) {
  rlang::check_dots_empty()
  variables <- if (!missing(data)) data
  type <- if (missing(type)) {
    kmeans_default_type(model, variables)
  } else {
    match.arg(type)
  }
  given <- given_arguments(kmeans_display_arguments())
  options <- list(
    data = variables, fill = fill, form = form, threshold = threshold,
    fill_label = "fill"
  )
  kmeans_display(model, type, options, given)$data
}

#' Arguments of the displays of a k-means
#'
#' @returns The names of the arguments of `autoplot.kmeans_fit()` that only
#'   some displays use.
#' @noRd
kmeans_display_arguments <- function() {
  c("data", "fill", "form", "threshold")
}

#' Default display of a k-means
#'
#' @param object a fitted k-means.
#' @param data the `data` argument of the display.
#' @returns `"bars"` when variables describe the clusters, `"sizes"`
#'   otherwise.
#' @noRd
kmeans_default_type <- function(object, data) {
  if (inherits(object, "kmeans_numeric") || !is.null(data)) {
    "bars"
  } else {
    "sizes"
  }
}

#' Display of a k-means
#'
#' @param object a fitted k-means.
#' @param type the display.
#' @param options the arguments of the displays, a list with components
#'   `data`, `fill`, `form`, `threshold` and `fill_label`.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
kmeans_display <- function(object, type, options, given,
                           call = rlang::caller_env()) {
  if (!inherits(object, "kmeans_fit")) {
    cli::cli_abort(
      c("{.arg object} must be a k-means clustering",
        "x" = "{.arg object} is {.obj_type_friendly {object}}."
      ),
      call = call
    )
  }
  used <- list(
    bars = c("data", "threshold"), profiles = "data", sizes = "fill",
    projection = character(), training = character(), weights = "form"
  )
  warn_unused_arguments(type, given, call, used = used[[type]])
  map <- kmeans_map(object)
  switch(type,
    bars = description_display(
      describe_units(object, data = options$data), "bars", 2,
      options$threshold,
      call = call
    ),
    profiles = profiles_display(map, NULL, options$data, "cluster", call),
    sizes = sizes_display(object, options$fill, options$fill_label, call),
    projection = cluster_projection_display(map, call),
    training = kmeans_training_display(object),
    weights = weights_display(map, options$form, call)
  )
}

#' Profiles of the observations of groups
#'
#' One panel per group, with a line per observation through its values of
#' the numerical variables, standardised by their overall (weighted) means
#' and standard deviations, and the line of the means of the group. The
#' variables are on the vertical axis, as in the bars of a description.
#'
#' @param map a fitted map (that of a k-means is given by `kmeans_map()`).
#' @param clusters `NULL` for the units of the map, or its super-clusters.
#' @param data `NULL` for the training variables, or the variables that
#'   describe the groups.
#' @param call the environment of the call, for the error messages.
#' @param group_name what the groups are (`"cluster"` or
#'   `"super-cluster"`), for the titles of the panels.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   and `names`, the names of the observations (or `NULL`).
#' @noRd
profiles_display <- function(map, clusters, data, group_name, call) {
  groups <- observation_groups(map, clusters, call = call)
  frame <- description_data(map, data, call = call)
  numerical <- vapply(frame, is.numeric, logical(1))
  if (!any(numerical)) {
    cli::cli_abort(
      c("The {.val profiles} display needs numerical variables",
        "x" = "{.arg data} holds none.",
        "i" = "Use the {.val bars} display for categorical variables."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  values <- as.matrix(frame[numerical])
  n <- nrow(values)
  weights <- map$weights %||% rep(1, n)
  standardised <- apply(values, 2, function(x) {
    observed <- !is.na(x)
    w <- weights[observed]
    centre <- sum(w * x[observed]) / sum(w)
    scale <- sqrt(sum(w * (x[observed] - centre)^2) / sum(w))
    if (scale > 0) (x - centre) / scale else x - centre
  })
  group <- match(groups$group, groups$levels)
  sizes <- weighted_counts(group, weights, length(groups$levels))
  panels <- sprintf(
    "%s %s (%s)", group_name, groups$levels,
    vapply(sizes, format, character(1), digits = 3)
  )
  centres <- apply(standardised, 2, function(z) {
    observed <- !is.na(z)
    weighted_counts(
      group[observed], (weights * z)[observed], length(panels)
    ) / weighted_counts(group[observed], weights[observed], length(panels))
  })
  centres <- matrix(centres, length(panels))
  p <- ncol(standardised)
  variables <- colnames(values)
  profiles <- data.frame(
    group = rep(groups$group, times = p),
    panel = factor(rep(panels[group], times = p), levels = panels),
    observation = rep(seq_len(n), times = p),
    variable = factor(rep(variables, each = n), levels = rev(variables)),
    value = c(standardised),
    centre = c(centres[group, , drop = FALSE])
  )
  ## fainter lines in crowded panels
  alpha <- min(0.6, max(0.05, 30 / max(table(group))))
  ## a line through the variables, or a point for a single variable
  trace <- function(mapping, colour, width, alpha = 1, ...) {
    if (p > 1L) {
      ggplot2::geom_path(mapping,
        colour = colour, alpha = alpha, linewidth = width, na.rm = TRUE, ...
      )
    } else {
      ggplot2::geom_point(mapping,
        colour = colour, alpha = alpha, size = 4 * width, na.rm = TRUE, ...
      )
    }
  }
  draw <- function(tips = NULL) {
    means <- unique(profiles[c("group", "panel", "variable", "centre")])
    chart_plot(profiles, ggplot2::aes(.data$value, .data$variable), tips) +
      trace(ggplot2::aes(group = .data$observation),
        colour = "grey35", alpha = alpha, width = 0.3
      ) +
      ggplot2::geom_vline(xintercept = 0, linewidth = 0.3) +
      trace(
        ggplot2::aes(.data$centre, .data$variable, group = .data$group),
        data = means, colour = highlight_colour(), width = 0.9,
        inherit.aes = FALSE
      ) +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$panel),
        nrow = if (length(panels) <= 6L) 1L
      ) +
      ggplot2::labs(
        x = "difference to the overall mean (standard deviations)", y = NULL
      )
  }
  list(data = profiles, draw = draw, names = map_observation_names(map))
}

#' Sizes of the clusters of a k-means
#'
#' @param object a fitted k-means.
#' @param fill `NULL`, or a categorical variable with one value per
#'   training observation.
#' @param fill_label the title of the legend of `fill`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
sizes_display <- function(object, fill, fill_label, call) {
  k <- nrow(object$prototypes)
  n <- length(object$cluster)
  weights <- object$weights %||% rep(1, n)
  # nolint next: object_usage_linter. Used by draw().
  size_label <- if (is.null(object$weights)) "observations" else "weight"
  clusters <- factor(seq_len(k))
  if (is.null(fill)) {
    sizes <- data.frame(
      cluster = clusters, size = weighted_counts(object$cluster, weights, k)
    )
  } else {
    categorical <- is.factor(fill) || is.character(fill) || is.logical(fill)
    if (!categorical || length(fill) != n) {
      cli::cli_abort(
        c("{.arg fill} must be a categorical variable with one value per
           training observation",
          "x" = if (categorical) {
            "It has {length(fill)} value{?s}, expected {n}."
          } else {
            "It is {.obj_type_friendly {fill}}."
          },
          "i" = if (!categorical) {
            "Describe the clusters by a numerical variable with the
             {.val bars} display and {.arg data}."
          }
        ),
        class = if (categorical) {
          "yasomi_error_dimension"
        } else {
          "yasomi_error_unsupported"
        },
        call = call
      )
    }
    level <- as.factor(fill)
    if (anyNA(level)) {
      levels(level) <- c(levels(level), "NA")
      level[is.na(level)] <- "NA"
    }
    counts <- rowsum(
      weights, paste(object$cluster, as.integer(level)),
      reorder = FALSE
    )
    sizes <- expand.grid(
      cluster = clusters, level = factor(levels(level), levels(level)),
      KEEP.OUT.ATTRS = FALSE
    )
    keys <- paste(as.integer(sizes$cluster), as.integer(sizes$level))
    sizes$size <- unname(counts[, 1][keys])
    sizes$size[is.na(sizes$size)] <- 0
  }
  draw <- function(tips = NULL) {
    plot <- if (is.null(fill)) {
      chart_plot(sizes, ggplot2::aes(.data$cluster, .data$size), tips) +
        ggplot2::geom_col()
    } else {
      chart_plot(
        sizes, ggplot2::aes(.data$cluster, .data$size, fill = .data$level),
        tips
      ) +
        ggplot2::geom_col(show.legend = TRUE) +
        ggplot2::scale_fill_discrete(drop = FALSE) +
        ggplot2::labs(fill = fill_label)
    }
    plot + ggplot2::labs(x = "cluster", y = size_label)
  }
  list(data = sizes, draw = draw)
}

#' Projection of a k-means on the principal axes of its data
#'
#' The projection of a map (see `projection_display()`), without its grid:
#' the observations are coloured by cluster, and the prototypes are discs
#' of the colours of their clusters, with their numbers.
#'
#' @param map the map of a k-means (see `kmeans_map()`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   and `axes`, the titles of the axes.
#' @noRd
cluster_projection_display <- function(map, call) {
  display <- projection_display(map, call)
  projected <- display$data
  names(projected)[names(projected) == "unit"] <- "cluster"
  projected$cluster <- factor(
    projected$cluster,
    levels = seq_len(nrow(map$prototypes))
  )
  draw <- function(tips = NULL) {
    prototypes <- projected[projected$kind == "prototype", ]
    observed <- projected$kind == "observation"
    chart_plot(
      projected[observed, ], ggplot2::aes(.data$x, .data$y), tips[observed]
    ) +
      ggplot2::geom_point(
        ggplot2::aes(colour = .data$cluster),
        size = 1, show.legend = TRUE
      ) +
      ## discs and texts, which plotly converts (not labels)
      ggplot2::geom_point(
        ggplot2::aes(.data$x, .data$y, fill = .data$cluster),
        data = prototypes, shape = 21, size = 6, colour = "black",
        show.legend = FALSE, inherit.aes = FALSE
      ) +
      ggplot2::geom_text(
        ggplot2::aes(.data$x, .data$y, label = .data$cluster),
        data = prototypes, fontface = "bold", size = 3.5,
        inherit.aes = FALSE
      ) +
      ggplot2::scale_colour_discrete(drop = FALSE) +
      ggplot2::scale_fill_discrete(drop = FALSE) +
      ggplot2::coord_equal() +
      ggplot2::labs(x = display$axes[1], y = display$axes[2])
  }
  list(
    data = projected, draw = draw, axes = display$axes,
    names = map_observation_names(map)
  )
}

#' Quantisation error of the assignments of a k-means
#'
#' @param object a fitted k-means.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
kmeans_training_display <- function(object) {
  trace <- object$trace
  trace <- cbind(assignment = seq_len(nrow(trace)), trace)
  draw <- function() {
    ggplot2::ggplot(trace, ggplot2::aes(.data$assignment, .data$error)) +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::scale_x_continuous(
        breaks = function(limits) unique(round(pretty(limits)))
      ) +
      ggplot2::labs(x = "assignment", y = "quantisation error")
  }
  list(data = trace, draw = draw)
}
