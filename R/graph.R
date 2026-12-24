#' Project a graph onto a self-organising map
#'
#' `project_graph()` projects a graph whose vertices are the training
#' observations of a map onto the map (Olteanu and Villa-Vialaneix, 2015):
#' the projected graph has one vertex per non-empty unit (or per
#' super-cluster), and an edge between two of them when edges of the graph
#' join their observations, weighted by the total weight of these edges.
#' The edges between observations of the same unit are counted in the
#' `internal` weight of its vertex. It shows how the map summarises the
#' graph, or how the observations of neighbouring units of a map of other
#' data are related in the graph. In the first case, the map is typically
#' fitted to a kernel or to dissimilarities computed from the graph.
#'
#' The graph can be given as:
#'
#' - an igraph object (the igraph package must be installed), whose
#'   vertices are the training observations, in their order or matched by
#'   their names when the vertices and the observations have names;
#' - a square adjacency matrix, with one row and one column per training
#'   observation, whose entries are the weights of the edges: a symmetric
#'   matrix is an undirected graph, whose edges are counted once;
#' - an edge list, a matrix or a data frame whose first two columns give
#'   the ends of the edges, as indices or names of the training
#'   observations, and whose optional third column gives their weights (a
#'   square matrix with one row per training observation is an adjacency
#'   matrix, not an edge list).
#'
#' The projected graph is undirected: an edge from an observation of unit
#' \eqn{u} to an observation of unit \eqn{v} and an edge from \eqn{v} to
#' \eqn{u} add to the same edge.
#'
#' @inheritParams describe_units
#' @param graph the graph (see Details).
#' @returns An object of class `"som_graph"`, a list with components:
#'   - `vertices`: a data frame with one row per non-empty group (unit or
#'     super-cluster) and columns `group`, `size` (its number of
#'     observations), `internal` (the total weight of the edges between its
#'     observations), `unit` (the unit where it is drawn: the unit itself,
#'     or the unit of a super-cluster closest to the centre of its units),
#'     `x` and `y` (the position of this unit);
#'   - `edges`: a data frame with one row per pair of groups joined by
#'     edges, and columns `from`, `to` (the groups, `from` before `to`),
#'     `weight` (the total weight of the edges), `x`, `y`, `xend` and
#'     `yend` (the positions of the groups);
#'   - `grid` and `unit_groups` (the group of each unit).
#'
#'   Its [autoplot()][autoplot.som_graph()] method draws it on the map.
#' @references Olteanu, M. and Villa-Vialaneix, N. (2015) Using SOMbrero
#'   for clustering and visualizing graphs, *Journal de la Société
#'   Française de Statistique*, 156(3), 95--119.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' # the graph of the 3 nearest neighbours of each iris
#' D <- as.matrix(dist(X))
#' diag(D) <- Inf
#' neighbours <- t(apply(D, 1, order))[, 1:3]
#' edges <- cbind(rep(1:150, 3), c(neighbours))
#' projection <- project_graph(map, edges)
#' projection
#' head(projection$edges)
#' # on the super-clusters
#' project_graph(map, edges, clusters = super_cluster(map, k = 3))$edges
#' @export
project_graph <- function(object, graph, clusters = NULL) {
  object <- as_fitted_map(object)
  call <- rlang::current_env()
  groups <- observation_groups(object, clusters, call = call)
  edges <- graph_edges(object, graph, call = call)
  grid <- object$model$grid
  group <- match(groups$group, groups$levels)
  ends <- cbind(group[edges$from], group[edges$to])
  internal <- ends[, 1] == ends[, 2]
  anchors <- group_anchors(grid, groups$unit_groups)
  anchors <- unname(anchors[as.character(groups$levels)])
  centres <- unname(grid$pts[anchors, , drop = FALSE])
  vertices <- data.frame(
    group = groups$levels,
    size = tabulate(group, length(groups$levels)),
    internal = as.vector(rowsum(
      c(edges$weight[internal], numeric(length(groups$levels))),
      c(ends[internal, 1], seq_along(groups$levels))
    )),
    unit = anchors, x = centres[, 1], y = centres[, 2]
  )
  between <- ends[!internal, , drop = FALSE]
  between <- cbind(
    pmin(between[, 1], between[, 2]), pmax(between[, 1], between[, 2])
  )
  weights <- edges$weight[!internal]
  if (nrow(between) > 0) {
    key <- paste(between[, 1], between[, 2])
    sums <- rowsum(weights, key, reorder = FALSE)
    pairs <- between[match(rownames(sums), key), , drop = FALSE]
    order <- order(pairs[, 1], pairs[, 2])
    pairs <- pairs[order, , drop = FALSE]
    weights <- as.vector(sums)[order]
  } else {
    pairs <- matrix(integer(), 0, 2)
    weights <- numeric()
  }
  projected <- data.frame(
    from = groups$levels[pairs[, 1]], to = groups$levels[pairs[, 2]],
    weight = weights,
    x = centres[pairs[, 1], 1], y = centres[pairs[, 1], 2],
    xend = centres[pairs[, 2], 1], yend = centres[pairs[, 2], 2]
  )
  structure(
    list(
      vertices = vertices, edges = projected, grid = grid,
      unit_groups = groups$unit_groups
    ),
    class = "som_graph"
  )
}

#' Edges of a graph between the training observations of a map
#'
#' @param object a fitted map.
#' @param graph the graph (see `project_graph()`).
#' @param call the environment of the call, for the error messages.
#' @returns A data frame with columns `from` and `to` (the indices of the
#'   observations) and `weight`.
#' @noRd
graph_edges <- function(object, graph, call) {
  n <- length(object$unit)
  names <- map_observation_names(object)
  if (inherits(graph, "igraph")) {
    rlang::check_installed("igraph", "to project an igraph object.",
      call = call
    )
    vertices <- igraph::V(graph)$name
    by_name <- !is.null(vertices) && !is.null(names)
    ends <- igraph::as_edgelist(graph, names = by_name)
    weights <- igraph::E(graph)$weight
    if (is.null(weights)) {
      weights <- rep(1, nrow(ends))
    }
    if (!by_name && igraph::vcount(graph) != n) {
      abort_graph_size(igraph::vcount(graph), n, call)
    }
    return(edge_list(ends[, 1], ends[, 2], weights, names, n, call))
  }
  if (is.matrix(graph) && nrow(graph) == ncol(graph) && nrow(graph) == n) {
    if (isSymmetric(unname(graph))) {
      graph[lower.tri(graph)] <- 0
    }
    ends <- which(graph != 0, arr.ind = TRUE)
    return(data.frame(
      from = ends[, 1], to = ends[, 2], weight = graph[ends]
    ))
  }
  if ((is.matrix(graph) || is.data.frame(graph)) && ncol(graph) %in% 2:3) {
    graph <- as.data.frame(graph)
    weights <- if (ncol(graph) == 3) graph[[3]] else rep(1, nrow(graph))
    return(edge_list(graph[[1]], graph[[2]], weights, names, n, call))
  }
  if (is.matrix(graph) && nrow(graph) == ncol(graph)) {
    abort_graph_size(nrow(graph), n, call)
  }
  cli::cli_abort(
    c("{.arg graph} must be an igraph object, an adjacency matrix or an
       edge list",
      "x" = "It is {.obj_type_friendly {graph}}."
    ),
    call = call
  )
}

#' Check an edge list
#'
#' @param from,to the ends of the edges, indices or names of observations.
#' @param weights the weights of the edges.
#' @param names the names of the observations, or `NULL`.
#' @param n the number of observations.
#' @param call the environment of the call, for the error messages.
#' @returns A data frame with columns `from`, `to` and `weight`.
#' @noRd
edge_list <- function(from, to, weights, names, n, call) {
  if (is.character(from) || is.factor(from)) {
    from <- match(as.character(from), names)
    to <- match(as.character(to), names)
  }
  valid <- !is.na(from) & !is.na(to) & from >= 1 & from <= n &
    to >= 1 & to <= n & from == round(from) & to == round(to)
  if (!all(valid)) {
    # nolint next: object_usage_linter. Used in a cli message.
    invalid <- sum(!valid)
    cli::cli_abort(
      c("The ends of the edges of {.arg graph} must be training observations",
        "x" = "{invalid} edge{?s} {?has/have} an end that is not an index
               or the name of a training observation."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (!is.numeric(weights) || anyNA(weights)) {
    cli::cli_abort(
      "The weights of the edges of {.arg graph} must be numbers.",
      call = call
    )
  }
  data.frame(from = as.integer(from), to = as.integer(to), weight = weights)
}

#' Abort when a graph has not one vertex per observation
#'
#' @param vertices the number of vertices of the graph.
#' @param n the number of training observations.
#' @param call the environment of the call, for the error message.
#' @noRd
abort_graph_size <- function(vertices, n, call) {
  cli::cli_abort(
    c("{.arg graph} must have one vertex per training observation",
      "x" = "It has {vertices} vertices, expected {n}."
    ),
    class = "yasomi_error_dimension",
    call = call
  )
}

#' @export
format.som_graph <- function(x, ...) {
  # nolint start: object_usage_linter. Used in cli messages.
  units <- if (identical(as.vector(x$unit_groups), seq_len(x$grid$size))) {
    "unit"
  } else {
    "super-cluster"
  }
  vertices <- nrow(x$vertices)
  edges <- nrow(x$edges)
  between <- format(sum(x$edges$weight), digits = 4)
  internal <- format(sum(x$vertices$internal), digits = 4)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Graph projected on a self-organising map")
    cli::cli_bullets(c(
      "*" = "{vertices} vert{?ex/ices}, one per non-empty {units}.",
      "*" = "{edges} edge{?s} between them, of total weight {between}; total
             weight of the edges within the {units}s: {internal}."
    ))
  })
}

#' @export
print.som_graph <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Display a graph projected onto a self-organising map
#'
#' `autoplot()` draws a graph projected onto a map by [project_graph()]:
#' the cells of the map, with the borders between the super-clusters when
#' the graph is projected on them, a point for each vertex, whose area is
#' proportional to its number of observations, and a segment for each
#' edge, whose width grows with its weight. On a cylinder or a torus (see
#' [som_grid()]), an edge across the edges of the map is drawn as two
#' segments, from each of its vertices to the edge of the map. `fortify()`
#' gives the data drawn by `autoplot()`.
#'
#' @param object,model an object of class `"som_graph"` (see
#'   [project_graph()]).
#' @param data not used (an argument of the generic).
#' @param type for `fortify()`, the data: `"edges"` (default) or
#'   `"vertices"`.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns the
#'   `edges` or the `vertices` component of `model`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' D <- as.matrix(dist(X))
#' diag(D) <- Inf
#' neighbours <- t(apply(D, 1, order))[, 1:3]
#' edges <- cbind(rep(1:150, 3), c(neighbours))
#' autoplot(project_graph(map, edges))
#' autoplot(project_graph(map, edges, clusters = super_cluster(map, k = 3)))
#' @exportS3Method ggplot2::autoplot
autoplot.som_graph <- function(object, ...) {
  rlang::check_dots_empty()
  grid <- object$grid
  ## the numbers of observations are whole numbers, as the weights of the
  ## edges of an unweighted graph
  weights <- object$edges$weight
  weight_breaks <- if (all(weights == round(weights))) {
    integer_breaks
  } else {
    ggplot2::waiver()
  }
  plot <- ggplot2::ggplot(object$vertices, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y, group = .data$unit),
      data = grid_cells(grid), fill = NA, colour = "grey80",
      inherit.aes = FALSE
    )
  if (!identical(as.vector(object$unit_groups), seq_len(grid$size))) {
    plot <- plot + ggplot2::geom_segment(
      ggplot2::aes(.data$x, .data$y, xend = .data$xend, yend = .data$yend),
      data = grid_borders(grid, object$unit_groups), colour = "grey40",
      linewidth = 1, inherit.aes = FALSE
    )
  }
  plot +
    ggplot2::geom_segment(
      ggplot2::aes(
        .data$x, .data$y,
        xend = .data$xend, yend = .data$yend, linewidth = .data$weight
      ),
      data = graph_segments(object), colour = "grey30", alpha = 0.7,
      lineend = "round",
      inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$size),
      shape = 21, fill = "#4393C3", colour = "white"
    ) +
    ggplot2::scale_linewidth(range = c(0.2, 3), breaks = weight_breaks) +
    ggplot2::scale_size_area(max_size = 8, breaks = integer_breaks) +
    ggplot2::labs(linewidth = "edges", size = "observations") +
    map_layers()
}

#' @rdname autoplot.som_graph
#' @exportS3Method ggplot2::fortify
fortify.som_graph <- function(model, data, type = c("edges", "vertices"),
                              ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  if (type == "edges") graph_segments(model) else model$vertices
}

#' Segments of the edges of a projected graph
#'
#' @param object an object of class `"som_graph"`.
#' @returns The `edges` component of `object`, in which an edge across the
#'   edges of a cylinder or a torus gives two rows, the two segments from
#'   its vertices to the edge of the map (see `wrapped_segments()`).
#' @noRd
graph_segments <- function(object) {
  edges <- object$edges
  if (!is_wrapped(object$grid) && !is_sphere(object$grid)) {
    return(edges)
  }
  vertices <- object$vertices
  segments <- wrapped_segments(
    object$grid,
    vertices$unit[match(edges$from, vertices$group)],
    vertices$unit[match(edges$to, vertices$group)]
  )
  result <- cbind(
    edges[segments$pair, c("from", "to", "weight"), drop = FALSE],
    segments[c("x", "y", "xend", "yend")]
  )
  rownames(result) <- NULL
  result
}
