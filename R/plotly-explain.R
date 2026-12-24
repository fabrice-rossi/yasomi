## Interactive displays of the interpretation of a map: the som_plotly()
## methods for the descriptions of describe_units(), the graphs of
## project_graph() and the importance of the variables of
## variable_importance(), built from the data of their autoplot() methods
## as the displays of R/plotly.R.

#' Interactive displays of the interpretation of a map
#'
#' These methods of [som_plotly()] draw the displays of the tools that
#' interpret a map as interactive plotly figures, whose tooltips give what
#' the static displays leave out: the descriptions of the units or of the
#' super-clusters given by [describe_units()] (see
#' [autoplot.som_description()]), the graphs projected onto the map by
#' [project_graph()] (see [autoplot.som_graph()]) and the importance of the
#' variables given by [variable_importance()] (see
#' [autoplot.som_importance()]).
#'
#' The `"labels"` display of a description writes the labels on the map as
#' [autoplot.som_description()]. The tooltip of a unit gives its group
#' (when the description is of super-clusters), the number of observations
#' of the group, and the parts chosen by `tooltip`:
#'
#' * `"glyph"`: the test values of the variables and levels in the group,
#'   as horizontal bars from zero, in the order of the heat map, red above
#'   the mean and blue below, pale when they are smaller than `threshold` in
#'   absolute value (the dashed lines), on a scale common to the groups;
#'   `glyph_size` sets the width of the bars, in pixels. The glyphs draw the
#'   same variables and levels in every group, 30 at most: when there are
#'   more, such as the words of documents, those of the largest test values
#'   in absolute value of each group, as many of each group as fit;
#' * `"values"`: the test values larger than `threshold` in absolute value,
#'   the largest first (eight at most).
#'
#' The tooltip of each tile of the `"heatmap"` display gives the mean of
#' the variable (or the proportion of the level) in the group and over all
#' the observations, the test value and its p-value.
#'
#' The `"bars"` display is converted from the chart of `autoplot()` by
#' [plotly::ggplotly()]. The tooltip of each bar gives the mean of the
#' variable in the group and over all the observations, their difference in
#' standard deviations and the test value.
#'
#' The tooltip of a vertex of a projected graph gives its number of
#' observations, the weight of the edges within it (their number, in a
#' graph without weights) and its heaviest edges to other vertices; that of
#' an edge, at its middle, its weight.
#'
#' The tooltip of a variable of the display of its importance gives the two
#' measures of importance, with their standard deviations.
#'
#' @param object a description of the units or of the super-clusters of a
#'   map, an object of class `"som_description"` (see [describe_units()]),
#'   a graph projected onto a map (class `"som_graph"`, see
#'   [project_graph()]), or the importance of the variables of a map (class
#'   `"som_importance"`, see [variable_importance()]).
#' @param type,n,threshold for a description, the display and its options
#'   (see [autoplot.som_description()]).
#' @param tooltip for the `"labels"` display of a description, the parts of
#'   the tooltips, among `"glyph"` and `"values"` (see Details); `NULL` or
#'   `character()` for the group and its number of observations only.
#' @param glyph_size for the `"labels"` display of a description, the width
#'   of the bars of the tooltips, in pixels, 120 by default.
#' @param measure for the importance of the variables, the measure drawn
#'   (see [autoplot.som_importance()]).
#' @param ... not used.
#' @returns A plotly figure (an htmlwidget, see [plotly::plot_ly()]).
#' @seealso [som_plotly()] for the displays of the maps themselves.
#' @family graphical tools
#' @examplesIf requireNamespace("plotly", quietly = TRUE)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' clusters <- super_cluster(map, k = 3)
#'
#' description <- describe_units(map, clusters = clusters)
#' som_plotly(description)
#' som_plotly(description, tooltip = c("values", "glyph"))
#' som_plotly(description, type = "heatmap")
#'
#' D <- as.matrix(dist(X))
#' diag(D) <- Inf
#' neighbours <- t(apply(D, 1, order))[, 1:3]
#' edges <- cbind(rep(1:150, 3), c(neighbours))
#' som_plotly(project_graph(map, edges))
#'
#' set.seed(1)
#' som_plotly(variable_importance(map))
#' @export
som_plotly.som_description <- function(object,
                                       type = c("labels", "heatmap", "bars"),
                                       n = 2, threshold = 2,
                                       tooltip = "glyph",
                                       glyph_size = 120,
                                       ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  call <- rlang::current_env()
  tooltip <- tooltip_parts(tooltip, c("glyph", "values"), call = call)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  display <- description_display(object, type, n, threshold, call = call)
  if (type == "heatmap") {
    return(with_touch(description_heatmap_plotly(display$data)))
  }
  if (type == "bars") {
    return(chart_plotly(display, type))
  }
  if ("glyph" %in% tooltip) {
    check_number(glyph_size, positive = TRUE, arg = "glyph_size", call = call)
  }
  tips <- description_tips(object, tooltip, threshold, glyph_size)
  grid <- attr(object, "grid")
  unit_groups <- attr(object, "unit_groups")
  labels <- display$data
  ## the font sizes of ggplot2 (in mm) in pixels of 1/96 inch
  font <- pmax(6, labels$size * 96 / 25.4)
  signs <- list(
    list(sign = "+", name = "above the mean", colour = "#B2182B"),
    list(sign = "-", name = "below the mean", colour = "#2166AC")
  )
  texts <- lapply(signs, function(sign) {
    rows <- which(labels$sign == sign$sign)
    if (length(rows) == 0L) {
      return(NULL)
    }
    unit <- labels$unit[rows]
    c(
      list(
        type = "scatter", mode = "text", x = labels$x[rows],
        y = labels$y[rows], text = html_escape(labels$label[rows]),
        textfont = list(size = font[rows], color = sign$colour),
        name = sign$name
      ),
      tip_attributes(tips, unit, tips$text[unit])
    )
  })
  units <- seq_len(grid$size)
  traces <- c(
    list(outline_trace(grid_cells(grid), "#D1D1D1")),
    if (tips$clustered) {
      list(segments_trace(
        grid_borders(grid, unit_groups), "#9E9E9E",
        width = 2.5
      ))
    },
    texts,
    list(hover_trace(grid$pts, tip_attributes(tips, units, tips$text)))
  )
  with_touch(with_tooltip_script(plotly_figure(traces, map_layout()), tips))
}

#' Tooltips of the units of a description
#'
#' @param object an object of class `"som_description"`.
#' @param parts the parts of the tooltips.
#' @param threshold the smallest absolute test value of the labels.
#' @param glyph_size the width of the bars of the glyphs, in pixels.
#' @param max_values the largest number of test values listed.
#' @param max_glyph the largest number of variables and levels of the
#'   glyphs (see `glyph_labels()`).
#' @returns A list, as `unit_tips()`: `parts`, the parts of the tooltips;
#'   `text`, the HTML text of the tooltip of each unit; `glyphs`, `NULL` or
#'   the glyphs of the units, the test values of their group (in
#'   thousandths of the largest one, see `tip_attributes()`); and
#'   `clustered`, whether the groups are super-clusters.
#' @noRd
description_tips <- function(object, parts, threshold, glyph_size,
                             max_values = 8L, max_glyph = 30L) {
  grid <- attr(object, "grid")
  unit_groups <- as.vector(attr(object, "unit_groups"))
  clustered <- !identical(unit_groups, seq_len(grid$size))
  object <- as.data.frame(object)
  object$label <- description_labels(object)
  labels <- description_order(object)
  groups <- unique(as.character(unit_groups))
  members <- split(
    seq_len(nrow(object)), factor(as.character(object$group), groups)
  )
  sizes <- vapply(members, function(rows) {
    if (length(rows) == 0L) 0L else as.integer(object$size[rows[1]])
  }, integer(1))
  text <- if (clustered) {
    units <- table(factor(as.character(unit_groups), groups))
    paste0(
      "<b>Group ", html_escape(groups), "</b><br>",
      observation_count(sizes), " in ", units,
      ifelse(units == 1L, " unit", " units")
    )
  } else {
    paste0("<b>Unit ", groups, "</b><br>", observation_count(sizes))
  }
  if ("values" %in% parts) {
    text <- paste0(text, vapply(members, function(rows) {
      test_value_lines(object[rows, ], threshold, max_values)
    }, character(1)))
  }
  glyphs <- NULL
  if ("glyph" %in% parts) {
    labels <- glyph_labels(object, labels, max_glyph)
    limit <- max(abs(object$test_value), 1)
    values <- lapply(members, function(rows) {
      if (length(rows) == 0L) {
        return(list())
      }
      tests <- rep(0, length(labels))
      kept <- match(object$label[rows], labels)
      tests[kept[!is.na(kept)]] <- object$test_value[rows][!is.na(kept)]
      list(I(round(1000 * tests / limit)))
    })
    glyphs <- list(
      values = unname(values),
      meta = list(
        tooltip = "glyph", glyph = "tests", size = glyph_size,
        threshold = round(threshold / limit, 3), variables = labels
      )
    )
  }
  ## from the groups to the units
  group <- match(as.character(unit_groups), groups)
  if (!is.null(glyphs)) {
    glyphs$values <- glyphs$values[group]
  }
  list(
    parts = parts, text = text[group], glyphs = glyphs, clustered = clustered
  )
}

#' Variables and levels of the glyphs of a description
#'
#' A glyph draws the test values of the same variables and levels in every
#' group. When there are more than `max_glyph` of them, as the words of
#' documents, the glyphs keep those among the `k` largest test values in
#' absolute value of each group, for the largest `k` that keeps at most
#' `max_glyph` of them, so that each group keeps its own; when the largest
#' test value of each group already makes too many (the description of
#' many units), the `max_glyph` largest test values of all the groups.
#'
#' @param object a description, as a data frame with a `label` column.
#' @param labels the labels of the variables and levels, in their order.
#' @param max_glyph the largest number of variables and levels drawn.
#' @returns The labels kept, in the order of `labels`.
#' @noRd
glyph_labels <- function(object, labels, max_glyph) {
  if (length(labels) <= max_glyph) {
    return(labels)
  }
  ## the rank of each test value within its group, the largest first
  size <- abs(object$test_value)
  rank <- stats::ave(-size, as.character(object$group),
    FUN = function(v) rank(v, ties.method = "first")
  )
  ## the best rank of each label in any group
  best <- tapply(rank, factor(object$label, labels), min)
  counts <- table(best)
  ranks <- as.numeric(names(counts))[cumsum(counts) <= max_glyph]
  kept <- best <= max(c(0, ranks))
  if (!any(kept)) {
    largest <- tapply(size, factor(object$label, labels), max)
    kept <- rank(-largest, ties.method = "first") <= max_glyph
  }
  labels[kept]
}

#' Test values listed in a tooltip
#'
#' @param rows the rows of a description of one group, with a `label`
#'   column.
#' @param threshold the smallest absolute test value listed.
#' @param max_values the largest number of test values listed.
#' @returns The HTML text listing the labels of the largest test values in
#'   absolute value, preceded by their sign in the colours of the labels,
#'   one per line, after a line break, or `""` without such test values.
#' @noRd
test_value_lines <- function(rows, threshold, max_values) {
  rows <- rows[abs(rows$test_value) >= threshold, ]
  if (nrow(rows) == 0L) {
    return("")
  }
  rows <- rows[order(-abs(rows$test_value)), ]
  more <- nrow(rows) - max_values
  rows <- utils::head(rows, max_values)
  above <- rows$test_value > 0
  lines <- paste0(
    "<span style=\"color: ", ifelse(above, "#B2182B", "#2166AC"), "\">",
    ifelse(above, "+", "-"), html_escape(rows$label), "</span> ",
    format_values(rows$test_value)
  )
  text <- paste0("<br>", paste(lines, collapse = "<br>"))
  if (more > 0L) {
    text <- paste0(text, "<br>and ", more, " more")
  }
  text
}

#' Interactive heat map of the test values of a description
#'
#' @param description the data of the heat map (see
#'   `description_heatmap()`): the description, whose `label` and `group`
#'   are factors in the order of the display.
#' @returns A plotly figure.
#' @noRd
description_heatmap_plotly <- function(description) {
  groups <- levels(description$group)
  labels <- levels(description$label)
  cells <- cbind(
    match(description$label, labels), match(description$group, groups)
  )
  z <- matrix(NA_real_, length(labels), length(groups))
  z[cells] <- description$test_value
  text <- matrix("", length(labels), length(groups))
  text[cells] <- heatmap_tips(description)
  limit <- max(abs(description$test_value), 1)
  trace <- list(
    type = "heatmap", x = groups, y = labels, z = z, zmin = -limit,
    zmax = limit,
    colorscale = list(
      list(0, "#2166AC"), list(0.5, "#FFFFFF"), list(1, "#B2182B")
    ),
    colorbar = list(title = list(text = "test value")),
    hovertext = text, hoverinfo = "text", hoverongaps = FALSE
  )
  layout <- list(
    xaxis = list(title = list(text = "group"), type = "category"),
    yaxis = list(type = "category", automargin = TRUE),
    hoverlabel = tooltip_style()
  )
  plotly_figure(list(trace), layout)
}

#' Tooltips of the tiles of the heat map of a description
#'
#' @param description a description, with a `label` column.
#' @returns The HTML text of the tooltip of each row.
#' @noRd
heatmap_tips <- function(description) {
  what <- ifelse(is.na(description$level), "mean", "proportion")
  ## the overall mean of a centred variable is a rounding error
  means <- mapply(function(mean, overall) zapsmall(c(mean, overall)),
    description$mean, description$overall,
    SIMPLIFY = FALSE, USE.NAMES = FALSE
  )
  description$mean <- vapply(means, `[`, numeric(1), 1L)
  description$overall <- vapply(means, `[`, numeric(1), 2L)
  paste0(
    "<b>", html_escape(as.character(description$label)), "</b><br>",
    "group ", html_escape(as.character(description$group)), ", ",
    observation_count(description$size), "<br>",
    what, ": ", format_values(description$mean), " (overall ",
    format_values(description$overall), ")<br>",
    "test value: ", format_values(description$test_value), "<br>",
    "p-value: ", format_values(description$p_value)
  )
}

#' @rdname som_plotly.som_description
#' @export
som_plotly.som_graph <- function(object, ...) {
  rlang::check_dots_empty()
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  grid <- object$grid
  unit_groups <- as.vector(object$unit_groups)
  clustered <- !identical(unit_groups, seq_len(grid$size))
  kind <- if (clustered) "Group" else "Unit"
  ## the numbers of observations are whole numbers, as the weights of the
  ## edges of an unweighted graph
  counted <- all(object$edges$weight == round(object$edges$weight))
  segments <- graph_segments(object)
  traces <- c(
    list(outline_trace(grid_cells(grid), "#CCCCCC")),
    if (clustered) {
      list(segments_trace(
        grid_borders(grid, unit_groups), "#666666",
        width = 2.5
      ))
    },
    graph_edge_traces(segments),
    list(
      graph_edge_tips(segments, kind, counted),
      graph_vertex_trace(object$vertices, object$edges, kind, counted)
    )
  )
  with_touch(plotly_figure(traces, map_layout()))
}

#' Traces of the edges of a projected graph
#'
#' @param segments the segments of the edges (see `graph_segments()`).
#' @returns A list of plotly traces, one per width of the edges: from 0.5
#'   to 8.5 pixels (0.2 to 3 mm, as [autoplot.som_graph()]) in steps of half
#'   a pixel, increasing with the weight. `NULL` without edges.
#' @noRd
graph_edge_traces <- function(segments) {
  if (nrow(segments) == 0L) {
    return(NULL)
  }
  weights <- segments$weight
  span <- diff(range(weights))
  relative <- if (span > 0) (weights - min(weights)) / span else 0.5
  width <- round(2 * (0.5 + 8 * relative)) / 2
  width <- rep_len(width, length(weights))
  unname(lapply(split(seq_along(weights), width), function(rows) {
    segments_trace(
      segments[rows, ], "rgba(77, 77, 77, 0.7)",
      width = width[rows[1]]
    )
  }))
}

#' Weights of edges in a tooltip
#'
#' @param weights the weights.
#' @param counted whether the weights are numbers of edges.
#' @returns The text of each weight: a number of edges, or a weight.
#' @noRd
edge_weight <- function(weights, counted) {
  if (counted) {
    ifelse(weights == 0, "no edge",
      paste0(weights, ifelse(weights == 1, " edge", " edges"))
    )
  } else {
    paste("weight", format_values(weights))
  }
}

#' Trace of the tooltips of the edges of a projected graph
#'
#' @param segments the segments of the edges (see `graph_segments()`).
#' @param kind `"Unit"` or `"Group"`, the vertices.
#' @param counted whether the weights are numbers of edges.
#' @returns A plotly trace: invisible points at the middle of the segments,
#'   carrying their tooltips; `NULL` without edges.
#' @noRd
graph_edge_tips <- function(segments, kind, counted) {
  if (nrow(segments) == 0L) {
    return(NULL)
  }
  list(
    type = "scatter", mode = "markers",
    x = (segments$x + segments$xend) / 2,
    y = (segments$y + segments$yend) / 2,
    marker = list(opacity = 0, size = 8),
    hovertext = paste0(
      "<b>", kind, "s ", html_escape(format_values(segments$from)), " and ",
      html_escape(format_values(segments$to)), "</b><br>",
      edge_weight(segments$weight, counted)
    ),
    hoverinfo = "text", showlegend = FALSE
  )
}

#' Trace of the vertices of a projected graph
#'
#' @param vertices the vertices of the graph, with columns `group`, `size`,
#'   `internal`, `x` and `y`.
#' @param edges the edges of the graph, with columns `from`, `to` and
#'   `weight`.
#' @param kind `"Unit"` or `"Group"`, the vertices.
#' @param counted whether the weights are numbers of edges.
#' @param max_links the largest number of edges to other vertices listed.
#' @returns A plotly trace: points of area proportional to the numbers of
#'   observations, carrying the tooltips of the vertices.
#' @noRd
graph_vertex_trace <- function(vertices, edges, kind, counted,
                               max_links = 4L) {
  links <- vapply(vertices$group, function(group) {
    rows <- which(edges$from == group | edges$to == group)
    if (length(rows) == 0L) {
      return("")
    }
    other <- ifelse(edges$from[rows] == group, edges$to[rows], edges$from[rows])
    weights <- edges$weight[rows]
    order <- order(-weights)
    more <- length(rows) - max_links
    order <- utils::head(order, max_links)
    text <- paste0(
      "<br>edges to ", paste0(
        html_escape(format_values(other[order])), " (",
        format_values(weights[order]), ")",
        collapse = ", "
      )
    )
    if (more > 0L) {
      text <- paste0(text, " and ", more, " more")
    }
    text
  }, character(1))
  size <- vertices$size
  list(
    type = "scatter", mode = "markers", x = vertices$x, y = vertices$y,
    marker = list(
      size = size, sizemode = "area", sizeref = 2 * max(size, 1) / 30^2,
      sizemin = 3, color = "#4393C3",
      line = list(color = "#FFFFFF", width = 1)
    ),
    hovertext = paste0(
      "<b>", kind, " ", html_escape(format_values(vertices$group)),
      "</b><br>", observation_count(size), "<br>",
      edge_weight(vertices$internal, counted), " within", links
    ),
    hoverinfo = "text", showlegend = FALSE
  )
}

#' @rdname som_plotly.som_description
#' @export
som_plotly.som_importance <- function(object,
                                      measure = c("changed", "error_increase"),
                                      ...) {
  rlang::check_dots_empty()
  measure <- match.arg(measure)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  display <- importance_display(object, measure)
  data <- display$data
  text <- paste0(
    "<b>", html_escape(object$variable), "</b><br>",
    "observations assigned to another unit: ", format_values(object$changed),
    " (sd ", format_values(object$changed_sd), ")<br>",
    "relative increase of the quantisation error: ",
    format_values(object$error_increase),
    " (sd ", format_values(object$error_increase_sd), ")"
  )
  trace <- list(
    type = "bar", orientation = "h", x = data$importance, y = data$variable,
    error_x = list(
      type = "data", array = data$sd, color = "#000000", thickness = 1,
      width = 4
    ),
    marker = list(color = "#595959"), hovertext = text,
    hoverinfo = "text", showlegend = FALSE
  )
  layout <- list(
    xaxis = list(title = list(text = display$title)),
    ## the most important variable at the top
    yaxis = list(
      type = "category", categoryorder = "array",
      categoryarray = data$variable[order(data$importance)],
      automargin = TRUE
    ),
    ## the tooltip of a variable along its whole row
    hovermode = "y", hoverlabel = tooltip_style()
  )
  with_touch(plotly_figure(list(trace), layout))
}
