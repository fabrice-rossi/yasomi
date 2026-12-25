#' Connectivity of the units of a self-organising map
#'
#' `connectivity()` computes the connectivity matrix of a fitted
#' self-organising map (Taşdemir and Merényi, 2009): the units `i` and `j`
#' are connected by the observations whose best matching unit is `i` and
#' second best matching unit is `j`, or conversely. The strength of the
#' connection is the number of these observations (the sum of their
#' weights). The connected units form a graph of the prototypes induced by
#' the data, which approximates their Delaunay graph restricted to the
#' data, and shows how the map lies in the data space: in a well organised
#' map, connected units are neighbours in the prior structure. A connection
#' between units that are not neighbours is a topology violation, a fold of
#' the map in the data space.
#'
#' Two units are neighbours as for [topographic_error()]: adjacent in the
#' lattice of the prior structure, a unit has four neighbours in a
#' rectangular grid (eight with `diagonals = TRUE`) and six in a hexagonal
#' one, whatever the distance of the grid. The number of steps between two
#' units is the length of the shortest path between them in the graph of
#' the neighbours. In a perfectly organised map, the connected units are
#' exactly the neighbours. The best and second best matching units are
#' computed as for [topographic_error()], so that the proportion of the
#' strength of the connections that are violations is the topographic
#' error of the map, with the same `diagonals`.
#'
#' `autoplot()` draws the connections on the prior structure, as in the
#' CONNvis display of Taşdemir and Merényi (2009): a segment joins the
#' centres of the cells of connected units, with a width that grows with
#' the strength of the connection; the violations are coloured. On a
#' cylinder or a torus (see [som_grid()]), a connection across the edges of
#' the map is drawn as two segments, from each unit to the edge of the
#' map. `fortify()` gives
#' the data drawn by `autoplot()`.
#'
#' @inheritParams topographic_error
#' @param object,model,x for `connectivity()`, a fitted map, an object of
#'   class `"som_fit"` (see [fit()]); for the methods, an object of class
#'   `"som_connectivity"` returned by `connectivity()`.
#' @param data not used (an argument of the generic).
#' @returns `connectivity()` returns an object of class `"som_connectivity"`,
#'   a list with components
#'
#'   - `cadj`: the square matrix whose entry `(i, j)` is the strength of the
#'     observations with best matching unit `i` and second best matching
#'     unit `j`;
#'   - `conn`: the symmetric connectivity matrix, `cadj + t(cadj)`;
#'   - `edges`: a data frame with one row per pair of connected units `unit
#'     < other`, with columns `unit`, `other`, `strength` (from `conn`),
#'     `steps` (the number of steps between the units in the prior
#'     structure) and `violation` (whether the units are not neighbours);
#'   - `units`: a data frame with one row per unit, with columns `unit`,
#'     `strength` (the total strength of its connections) and `violation`
#'     (the strength of its connections to units that are not neighbours);
#'   - `violation`: the proportion of the total strength of the connections
#'     that joins units that are not neighbours;
#'   - `grid`: the prior structure of the map;
#'   - `diagonals`: whether the diagonal units of a rectangular grid are
#'     neighbours.
#'
#'   `autoplot()` returns a ggplot object. `fortify()` returns the data frame
#'   `edges`, with the coordinates of the centres of the cells of the units,
#'   `x`, `y`, `xend` and `yend` (two rows, ending on the edge of the map,
#'   for a connection across the edges of a cylinder or a torus).
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @references Taşdemir, K. and Merényi, E. (2009) Exploiting data topology
#'   in visualization and clustering of self-organizing maps, *IEEE
#'   Transactions on Neural Networks*, 20(4), 549--562.
#' @seealso [topographic_function()], which summarises the violations by
#'   their lengths.
#' @family topology preservation measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' map <- fit(som_model(grid, min_radius = 1), X)
#' links <- connectivity(map)
#' links
#' head(links$edges)
#'
#' # a final radius of 0 folds the map
#' connectivity(fit(som_model(grid), X))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(links)
#' @export
connectivity <- function(object, new_data = NULL, weights = NULL,
                         diagonals = FALSE, ...) {
  UseMethod("connectivity")
}

#' @export
connectivity.som_fit <- function(object, new_data = NULL, weights = NULL,
                                 diagonals = FALSE, ...) {
  check_flag(diagonals)
  cadj <- winner_pairs(object, new_data, weights, ...,
    what = "The connectivity", call = rlang::current_env()
  )
  new_som_connectivity(cadj, object$model$grid, diagonals)
}

#' Strengths of the pairs of best and second best matching units
#'
#' @param object a fitted map.
#' @param new_data,weights,... as in `connectivity()`.
#' @param what the name of the measure, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The square matrix whose entry `(i, j)` is the sum of the
#'   weights of the observations with best matching unit `i` and second
#'   best matching unit `j`.
#' @noRd
winner_pairs <- function(object, new_data, weights, ..., what, call) {
  if (is.null(new_data)) {
    weights <- measure_weights(object, weights, NULL, call = call)
  }
  distances <- observation_distances(object, new_data, ...,
    what = what, call = call
  )
  if (!is.null(new_data)) {
    weights <- measure_weights(object, weights, new_data, nrow(distances),
      call = call
    )
  }
  if (is.null(weights)) {
    weights <- rep(1, nrow(distances))
  }
  size <- object$model$grid$size
  cadj <- matrix(0, size, size)
  if (size > 1L) {
    winners <- winning_units(distances)
    index <- (winners[, 2] - 1) * size + winners[, 1]
    cadj[sort(unique(index))] <- rowsum(weights, index)[, 1]
  }
  cadj
}

#' Create a connectivity object
#'
#' @param cadj the matrix of the strengths of the ordered pairs of best and
#'   second best matching units.
#' @param grid the prior structure.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours.
#' @returns An object of class `"som_connectivity"` (see `connectivity()`).
#' @noRd
new_som_connectivity <- function(cadj, grid, diagonals = FALSE) {
  conn <- cadj + t(cadj)
  steps <- lattice_steps(grid, diagonals)
  pairs <- which(conn > 0 & upper.tri(conn), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  edges <- data.frame(
    unit = as.integer(pairs[, 1]), other = as.integer(pairs[, 2]),
    strength = conn[pairs], steps = as.integer(round(steps[pairs]))
  )
  edges$violation <- edges$steps > 1L
  far <- conn * (steps > 1.5)
  total <- sum(edges$strength)
  violation <- 0
  if (total > 0) {
    violation <- sum(edges$strength[edges$violation]) / total
  }
  structure(
    list(
      cadj = cadj, conn = conn, edges = edges,
      units = data.frame(
        unit = seq_len(grid$size), strength = rowSums(conn),
        violation = rowSums(far)
      ),
      violation = violation,
      grid = grid,
      diagonals = diagonals
    ),
    class = "som_connectivity"
  )
}

#' @rdname connectivity
#' @export
format.som_connectivity <- function(x, ...) {
  rlang::check_dots_empty()
  edges <- x$edges
  # nolint next: object_usage_linter. Used in a cli message.
  violations <- sum(edges$violation)
  # nolint next: object_usage_linter. Used in a cli message.
  percent <- format(100 * x$violation, digits = 3)
  # connectivities computed before have no diagonals component
  diagonals <- isTRUE(x$diagonals) && x$grid$topology == "rectangular"
  # nolint next: object_usage_linter. Used in a cli message.
  neighbours <- if (diagonals) {
    "neighbours, diagonal units included"
  } else {
    "neighbours"
  }
  cli::cli_format_method({
    cli::cli_text(
      "Connectivity of a self-organising map with {x$grid$size} unit{?s}"
    )
    cli::cli_ul(c(
      "{nrow(edges)} pair{?s} of connected units",
      "{violations} topology violation{?s} (connected units that are not
        {neighbours}), {percent}% of the strength of the connections"
    ))
  })
}

#' @rdname connectivity
#' @export
print.som_connectivity <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Steps between the units of a prior structure
#'
#' The length of the shortest path between two units in the graph of the
#' neighbouring units of the prior structure (adjacent in its lattice,
#' across the edges of a cylinder or a torus too, see `neighbour_pairs()`):
#' six neighbours per unit in a hexagonal grid, four in a rectangular grid,
#' where the number of steps is the sum of the differences of the
#' coordinates (Manhattan distance), eight with the diagonals, where it is
#' the largest difference (maximum distance).
#'
#' @param grid a prior structure.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours.
#' @returns The square matrix of the numbers of steps between the units.
#' @noRd
lattice_steps <- function(grid, diagonals = FALSE) {
  graph_paths(neighbour_pairs(grid, diagonals), grid$size)
}

#' Lengths of the shortest paths in a graph
#'
#' Dijkstra's algorithm from each source (see `cpp_graph_paths()`), fast on
#' the sparse graphs of the prior structures: a few seconds for all the
#' pairs of 4000 units.
#'
#' @param pairs a two-column matrix of the nodes joined by the edges, which
#'   join them both ways.
#' @param n the number of nodes.
#' @param lengths the lengths of the edges, non-negative (1 by default: the
#'   paths count the steps).
#' @param sources the nodes from which the paths start, all by default.
#' @returns The matrix of the lengths of the shortest paths, one row per
#'   source and one column per node, `NA` when there is no path.
#' @noRd
graph_paths <- function(pairs, n, lengths = rep(1, nrow(pairs)),
                        sources = seq_len(n)) {
  cpp_graph_paths(
    as.integer(pairs[, 1]), as.integer(pairs[, 2]), as.double(lengths),
    as.integer(n), as.integer(sources)
  )
}

#' Topographic function of a self-organising map
#'
#' `topographic_function()` computes the topographic function of a fitted
#' self-organising map (Villmann et al., 1997), a profile of the topology
#' violations by their lengths. It compares two graphs on the units: the
#' prior structure, in which the distance between two units is their
#' number of steps (see [connectivity()]: with `diagonals = TRUE`, a step
#' can join diagonal units of a rectangular grid), and the graph induced
#' by the data, in which two units are connected when they are the best
#' and second best matching units of an observation (the connectivity
#' matrix of [connectivity()]).
#'
#' For a positive `k`, \eqn{\Phi(k)}{Phi(k)} is the mean number per unit of
#' the units connected to it in the data but more than `k` steps away in the
#' prior structure: the folds of the map, the prior structure being too
#' small for the data (\eqn{\Phi(k) > 0} for large `k` reveals long range
#' violations). For a negative `k`, \eqn{\Phi(k)}{Phi(k)} is the mean
#' number per unit of its neighbours in the prior structure that are more
#' than `|k|` connections away in the graph of the data (or not connected
#' to it): the prior structure has too many dimensions for the data.
#' \eqn{\Phi(0) = \Phi(1) + \Phi(-1)}{Phi(0) = Phi(1) + Phi(-1)} summarises
#' both. A perfectly organised map has \eqn{\Phi(k) = 0}{Phi(k) = 0} for all
#' `k`.
#'
#' `autoplot()` draws \eqn{\Phi(k)}{Phi(k)} as bars. `fortify()` gives the
#' data drawn by `autoplot()`.
#'
#' @inheritParams topographic_error
#' @param object,model for `topographic_function()`, a fitted map, an object
#'   of class `"som_fit"` (see [fit()]); for the methods, an object of class
#'   `"som_topographic_function"` returned by `topographic_function()`.
#' @param data not used (an argument of the generic).
#' @returns `topographic_function()` returns an object of class
#'   `c("som_topographic_function", "data.frame")`, with columns `k`, from
#'   minus the largest number of connections between units of the graph of
#'   the data to the largest number of steps between units of the prior
#'   structure, and `value`, \eqn{\Phi(k)}{Phi(k)}. `autoplot()` returns a
#'   ggplot object and `fortify()` the data frame.
#' @references Villmann, T., Der, R., Herrmann, M. and Martinetz, T. M.
#'   (1997) Topology preservation in self-organizing feature maps: exact
#'   definition and measurement, *IEEE Transactions on Neural Networks*,
#'   8(2), 256--266.
#' @family topology preservation measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' tf <- topographic_function(fit(som_model(grid, min_radius = 1), X))
#' tf[abs(tf$k) <= 3, ]
#'
#' # long range violations in a folded map
#' folded <- topographic_function(fit(som_model(grid), X))
#' folded[folded$k > 0, ]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(folded)
#' @export
topographic_function <- function(object, new_data = NULL, weights = NULL,
                                 diagonals = FALSE, ...) {
  UseMethod("topographic_function")
}

#' @export
topographic_function.som_fit <- function(object, new_data = NULL,
                                         weights = NULL, diagonals = FALSE,
                                         ...) {
  check_flag(diagonals)
  cadj <- winner_pairs(object, new_data, weights, ...,
    what = "The topographic function", call = rlang::current_env()
  )
  grid <- object$model$grid
  steps <- round(lattice_steps(grid, diagonals))
  ## the hops along the graph of the pairs of best and second best
  ## matching units
  conn <- cadj + t(cadj)
  hops <- graph_paths(
    which(conn > 0 & upper.tri(conn), arr.ind = TRUE),
    grid$size
  )
  hops[is.na(hops)] <- Inf
  positive <- seq_len(max(1, steps))
  negative <- seq_len(max(c(1, hops[is.finite(hops)])))
  ## the ordered pairs of units adjacent in the data more than k steps
  ## apart on the grid, and of neighbouring units more than k hops apart in
  ## the data, for every k at once: those at most k apart are counted by
  ## the cumulative sums of their numbers
  far <- steps[hops == 1]
  phi_pos <- (length(far) - cumsum(tabulate(far, max(positive)))) /
    grid$size
  apart <- hops[steps == 1]
  near <- cumsum(tabulate(apart[is.finite(apart)], max(negative)))
  phi_neg <- (length(apart) - near) / grid$size
  result <- data.frame(
    k = c(-rev(negative), 0L, positive),
    value = c(rev(phi_neg), phi_pos[1] + phi_neg[1], phi_pos)
  )
  class(result) <- c("som_topographic_function", "data.frame")
  result
}

#' Trustworthiness and continuity of a self-organising map or a projection
#'
#' `trustworthiness()` measures how a fitted self-organising map preserves
#' the neighbourhoods of the observations, seen as a projection of the
#' data onto the prior structure (Venna and Kaski, 2001): each observation
#' is placed at its unit. It measures any other projection of the
#' observations the same way, from their coordinates.
#'
#' - The trustworthiness of the map, for neighbourhoods of `k`
#'   observations, is high when the observations close to an observation on
#'   the map are also close to it in the data space: a low trustworthiness
#'   reveals points brought together by the map although they are far apart
#'   in the data.
#' - The continuity is high when the observations close to an observation
#'   in the data space are also close to it on the map: a low continuity
#'   reveals neighbourhoods of the data torn apart by the map.
#'
#' Both are between 0 and 1 (more precisely, about 0.5 for a random
#' projection, 1 for a perfect one). For each observation `i`, the
#' trustworthiness penalises the observations among the `k` closest to `i`
#' on the map that are not among its `k` closest in the data space, by
#' their rank in the data space minus `k`; the continuity conversely, with
#' their ranks on the map.
#'
#' The distances on the map are the distances between the units in the
#' prior structure; the distances in the data space are the Euclidean
#' distances for vector data, the dissimilarities for a relational map and
#' the distances in the feature space for a kernel map. As the observations
#' of a unit are at the same place on the map, the distances on the map
#' have ties: the neighbourhoods on the map are then completed with tied
#' observations taken at random, and the measures are the expected values
#' over these random choices (computed exactly). The ties of the distances
#' in the data space are broken by the order of the observations. The
#' weights of the observations are not used.
#'
#' With `level = "prototypes"`, the points are the units instead of the
#' observations: the prototypes, ranked by the distances between them
#' ([prototype_distances()]), against the units, ranked by their distances
#' in the prior structure. The measures then assess the organisation of the
#' prototypes alone, whatever the quantisation of the data, and need no
#' data. All the units count, those without observations included. With
#' the observations, the neighbours of an observation in its own unit tie
#' on the map: the smallest neighbourhoods mostly measure whether the
#' neighbours of an observation in the data share its unit, that is the
#' quantisation of the data.
#'
#' With `new_data`, the points are new observations, placed at their best
#' matching units (see [predict()][predict.som_numeric()]), and their
#' neighbours are the training observations, as for [co_ranking()]: the
#' measures assess the placement of new data among the training data. The
#' penalties are normalised by their largest values with \eqn{N}{N}
#' candidate neighbours instead of \eqn{N - 1}{N - 1}.
#'
#' Any projection of the observations is measured as a map, from the
#' coordinates of the observations or their distances in the projection,
#' against the observations of `data`, as for [co_ranking()]. It can be a
#' principal component analysis, t-SNE, UMAP, another map... The ties of
#' the distances in the projection, rare, are handled as those of a map,
#' and a projection has no level and no new data.
#'
#' @inheritParams co_ranking
#' @param k the sizes of the neighbourhoods, whole numbers between 1 and
#'   half the number of candidate neighbours of a point (by default, the
#'   sizes up to 20 or the largest possible size).
#' @param new_data for a fitted map, optional new observations,
#'   represented as for [predict()][predict.som_numeric()], whose
#'   neighbourhoods among the training observations are compared, with
#'   `level = "observations"`.
#' @returns A data frame of class `c("som_trustworthiness", "data.frame")`,
#'   with columns `k`, `trustworthiness` and `continuity`. `autoplot()`
#'   ([autoplot.som_trustworthiness()]) displays them. Its attribute
#'   `level` is the level, `"new observations"` with `new_data`,
#'   `"observations"` for a projection.
#' @references Venna, J. and Kaski, S. (2001) Neighborhood preservation in
#'   nonlinear projection methods: an experimental study, in: G. Dorffner,
#'   H. Bischof and K. Hornik (eds.), *Artificial Neural Networks — ICANN
#'   2001*, vol. 2130 of Lecture Notes in Computer Science, Springer, pp.
#'   485--491.
#' @family topology preservation measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' map <- fit(som_model(grid, min_radius = 1), X)
#' trustworthiness(map, k = c(1, 5, 10, 20))
#'
#' # a map trained with a final radius of 0 is folded: less trustworthy
#' trustworthiness(fit(som_model(grid), X), k = c(1, 5, 10, 20))
#'
#' # the organisation of the prototypes alone
#' trustworthiness(map, k = c(1, 5, 10, 20), level = "prototypes")
#'
#' # the first two principal components
#' trustworthiness(prcomp(X)$x[, 1:2], X, k = c(1, 5, 10, 20))
#' @export
trustworthiness <- function(object, ...) {
  UseMethod("trustworthiness")
}

#' @rdname trustworthiness
#' @export
trustworthiness.som_fit <- function(object, k = NULL,
                                    level = c("observations", "prototypes"),
                                    new_data = NULL, ...) {
  level <- match.arg(level)
  distances <- topology_distances(object, level, "trustworthiness", 3,
    new_data = new_data, ...
  )
  if (!is.null(new_data)) {
    level <- "new observations"
  }
  neighbourhood_preservation(distances, k, level)
}

#' @rdname trustworthiness
#' @export
trustworthiness.default <- function(object, data, k = NULL, ...) {
  check_projected(object)
  rlang::check_required(data)
  rlang::check_dots_empty()
  distances <- projection_distances(object, data, "trustworthiness", 3)
  neighbourhood_preservation(distances, k, "observations")
}

#' Trustworthiness and continuity of the points of a topology measure
#'
#' @param distances the list returned by `topology_distances()` or
#'   `projection_distances()`.
#' @param k the sizes of the neighbourhoods, or `NULL` for the default.
#' @param level the points, `"observations"`, `"prototypes"` or `"new
#'   observations"`.
#' @param call the environment of the call, for the error messages.
#' @returns The data frame of class `"som_trustworthiness"` of
#'   `trustworthiness()`.
#' @noRd
neighbourhood_preservation <- function(distances, k, level,
                                       call = rlang::caller_env()) {
  input <- distances$input
  output <- distances$output
  n <- nrow(input)
  ## the number of candidate neighbours of each point
  candidates <- ncol(input) - distances$self
  largest <- floor(candidates / 2)
  if (is.null(k)) {
    k <- seq_len(min(20, largest))
  } else {
    valid <- is.numeric(k) && length(k) > 0 && !anyNA(k) &&
      all(k == round(k)) && all(k >= 1) && all(k <= largest)
    if (!valid) {
      # nolint next: object_usage_linter. Used in a cli message.
      reference <- if (distances$self) {
        paste("other", level_noun(level, 2))
      } else {
        "training observations"
      }
      cli::cli_abort(
        c("{.arg k} must contain whole numbers between 1 and {largest}",
          "i" = "The sizes of the neighbourhoods must be at most half the
            number of {reference} ({candidates})."
        ),
        call = call
      )
    }
  }
  penalties <- matrix(0, length(k), 2)
  for (i in seq_len(n)) {
    others <- topology_candidates(distances, i)
    rank_input <- rank(input[i, others], ties.method = "first")
    penalties <- penalties + neighbourhood_penalties(
      rank_input, output[i, others], k
    )
  }
  ## the largest penalty of a point, the k farthest candidates of the data
  ## being its k nearest on the map
  scale <- 2 / (n * k * (2 * candidates - 3 * k + 1))
  structure(
    data.frame(
      k = as.integer(k),
      trustworthiness = 1 - scale * penalties[, 1],
      continuity = 1 - scale * penalties[, 2]
    ),
    class = c("som_trustworthiness", "data.frame"),
    level = level
  )
}

#' Distances between the points of a topology measure
#'
#' The distances in the data space and on the map between the training
#' observations, each placed at its unit, or between the prototypes, or
#' between new observations, placed at their best matching units, and the
#' training observations.
#'
#' @param object a fitted map.
#' @param level `"observations"` or `"prototypes"`.
#' @param what the name of the function, for the error messages.
#' @param fewest the smallest number of points the measure needs.
#' @param new_data new observations, represented as for `predict()`, or
#'   `NULL`.
#' @param ... `new_data_norms` for a kernel map with new data, nothing
#'   otherwise.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `input`, the distances in the data space (squared
#'   distances for the observations of kernel maps, which have the same
#'   order), and `output`, the distances on the map, between the points (in
#'   rows) and their candidate neighbours (in columns), and `self`, whether
#'   the points are their own candidates, to leave out of their ranks
#'   (square matrices), or not (new data).
#' @noRd
topology_distances <- function(object, level, what, fewest, new_data = NULL,
                               ..., call = rlang::caller_env()) {
  check_model_metric(
    object, paste0("{.fn ", what, "} needs"),
    if (level == "prototypes") "prototypes" else "observations",
    call = call
  )
  if (!is.null(new_data)) {
    if (level == "prototypes") {
      cli::cli_abort(
        c("{.arg new_data} needs {.code level = \"observations\"}",
          "i" = "New observations are compared with the training
            observations, not with the prototypes."
        ),
        call = call
      )
    }
    return(new_data_distances(object, new_data, ..., what = what, call = call))
  }
  rlang::check_dots_empty(call = call)
  grid_dist <- grid_distances(object$model$grid)
  if (level == "prototypes") {
    input <- as.matrix(prototype_distances(object))
    output <- grid_dist
  } else {
    if (is.null(object$data)) {
      abort_missing_data(paste0("{.fn ", what, "}"),
        hint = "Fit the map with {.code keep_data = TRUE}, or use
          {.code level = \"prototypes\"}.",
        call = call
      )
    }
    input <- data_space_distances(object)
    output <- grid_dist[object$unit, object$unit]
  }
  n <- nrow(input)
  if (n < fewest) {
    # nolint start: object_usage_linter. Used in a cli message.
    needed <- level_points(level, fewest)
    points <- level_points(level, n)
    # nolint end
    cli::cli_abort(
      c("{.fn {what}} needs at least {needed}",
        "x" = "The map has {points}."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  list(input = unname(input), output = unname(output), self = TRUE)
}

#' Distances between the observations in the data space and in a projection
#'
#' @param projection the coordinates of the observations in the projection
#'   (a numeric matrix, data frame or vector) or their distances there (a
#'   `"dist"` object).
#' @param data the observations: a numeric matrix or data frame, a `"dist"`
#'   object or a kernel matrix.
#' @inheritParams topology_distances
#' @returns The list of `topology_distances()`, with `self = TRUE`.
#' @noRd
projection_distances <- function(projection, data, what, fewest,
                                 call = rlang::caller_env()) {
  output <- point_distances(
    prepare_data(projection, arg = "object", call = call)
  )
  input <- point_distances(prepare_data(data, call = call))
  if (nrow(output) != nrow(input)) {
    # nolint start: object_usage_linter. Used in a cli message.
    placed <- level_points("observations", nrow(output))
    given <- level_points("observations", nrow(input))
    # nolint end
    cli::cli_abort(
      c("{.arg object} must place the observations of {.arg data}",
        "x" = "{.arg object} places {placed}, {.arg data} has {given}."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  n <- nrow(input)
  if (n < fewest) {
    # nolint start: object_usage_linter. Used in a cli message.
    needed <- level_points("observations", fewest)
    points <- level_points("observations", n)
    # nolint end
    cli::cli_abort(
      c("{.fn {what}} needs at least {needed}",
        "x" = "{.arg data} has {points}."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  list(input = unname(input), output = unname(output), self = TRUE)
}

#' Check the projection of a topology measure
#'
#' The other checks of the coordinates are those of `prepare_data()`:
#' numeric columns, no missing values.
#'
#' @param projection the `object` of the measure, which is not a fitted
#'   map.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect (an error when
#'   `projection` is neither a matrix, a data frame, a vector nor a `"dist"`
#'   object).
#' @noRd
check_projected <- function(projection, call = rlang::caller_env()) {
  accepted <- inherits(projection, c("dist", "kernel_matrix")) ||
    is.data.frame(projection) || is.numeric(projection)
  if (!accepted) {
    cli::cli_abort(
      c("{.arg object} must be a fitted map or a projection of the
        observations",
        "x" = "{.arg object} is {.obj_type_friendly {projection}}.",
        "i" = "Fit a map with {.fn fit}, or give the coordinates of the
          observations in the projection (a numeric matrix or data frame)
          or a {.cls dist} object of their distances."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Distances between points
#'
#' @param x a numeric matrix of points, a `"dist"` object or a kernel
#'   matrix.
#' @returns The square matrix of the Euclidean distances between the rows
#'   of a matrix, of the dissimilarities of a `"dist"` object, or of the
#'   squared distances in the feature space of a kernel, which have the
#'   same order.
#' @noRd
point_distances <- function(x) {
  if (inherits(x, "dist")) {
    as.matrix(x)
  } else if (inherits(x, "kernel_matrix")) {
    feature_distances(unclass(x))
  } else {
    as.matrix(stats::dist(x))
  }
}

#' Squared distances in the feature space of a kernel
#'
#' @param gram a Gram matrix.
#' @returns The square matrix of the squared distances between the points
#'   in the feature space.
#' @noRd
feature_distances <- function(gram) {
  norms <- diag(gram)
  outer(norms, norms, "+") - 2 * gram
}

#' Distances between new and training observations
#'
#' The new observations are placed at their best matching units; the
#' missing values of new vectors are completed by the prototypes of these
#' units, as those of the training observations.
#'
#' @inheritParams topology_distances
#' @returns The list of `topology_distances()`, the new observations in
#'   rows and the training observations in columns, with `self = FALSE`.
#' @noRd
new_data_distances <- function(object, new_data, ..., what, call) {
  if (inherits(object, "som_korresp")) {
    abort_korresp_new_data(call)
  }
  if (!inherits(object, "som_relational") && is.null(object$data)) {
    abort_missing_data(paste0("{.fn ", what, "} with {.arg new_data}"),
      hint = "Fit the map with {.code keep_data = TRUE}.",
      call = call
    )
  }
  if (inherits(object, "som_kernel")) {
    unit <- new_data_units(object, new_data, ..., call = call)$.unit
    norms <- list(...)$new_data_norms
    input <- sweep(-2 * t(new_data), 2, diag(unclass(object$data)), "+") +
      norms
  } else if (inherits(object, "som_relational")) {
    unit <- new_data_units(object, new_data, ..., call = call)$.unit
    input <- t(combine_new_dissimilarities(object, new_data, call))
  } else {
    rlang::check_dots_empty(call = call)
    vectors <- prepare_new_vectors(object, new_data, call = call)
    unit <- vector_units(object, vectors)
    missing <- which(is.na(vectors), arr.ind = TRUE)
    vectors[missing] <- object$prototypes[
      cbind(unit[missing[, 1]], missing[, 2])
    ]
    input <- cross_distances(vectors, completed_data(object))
  }
  grid_dist <- grid_distances(object$model$grid)
  list(
    input = unname(input),
    output = unname(grid_dist[unit, object$unit, drop = FALSE]),
    self = FALSE
  )
}

#' Candidate neighbours of a point of a topology measure
#'
#' @param distances the list returned by `topology_distances()`.
#' @param i the index of the point.
#' @returns The columns of the candidate neighbours of the point.
#' @noRd
topology_candidates <- function(distances, i) {
  columns <- seq_len(ncol(distances$input))
  if (distances$self) columns[-i] else columns
}

#' Number of points of a level, in words
#'
#' @param level `"observations"`, `"prototypes"` or `"new observations"`.
#' @param n the number of points.
#' @returns A string such as `"3 observations"` or `"1 unit"`.
#' @noRd
level_points <- function(level, n) {
  paste(n, level_noun(level, n))
}

#' Name of the points of a level
#'
#' @param level `"observations"`, `"prototypes"` or `"new observations"`.
#' @param n the number of points, which decides the plural.
#' @returns `"observation"`, `"unit"` or `"new observation"`, in the plural
#'   when `n` is not 1.
#' @noRd
level_noun <- function(level, n) {
  noun <- switch(level,
    prototypes = "unit",
    "new observations" = "new observation",
    "observation"
  )
  if (n == 1) noun else paste0(noun, "s")
}

#' Penalties of the trustworthiness and of the continuity of one observation
#'
#' The neighbourhoods on the map are completed at random among the tied
#' observations: the penalties are their expected values.
#'
#' @param rank_input the ranks of the other observations by their distances
#'   to the observation in the data space (without ties).
#' @param output the distances of the other observations to the observation
#'   on the map (with ties).
#' @param k the sizes of the neighbourhoods.
#' @returns A matrix with one row per size and two columns, the penalties of
#'   the trustworthiness and of the continuity.
#' @noRd
neighbourhood_penalties <- function(rank_input, output, k) {
  r <- plain_ranks(output)
  if (!is.null(r)) {
    ## no ties on the map, as in most projections: the same whole penalties
    return(t(vapply(k, function(size) {
      c(
        sum(pmax(rank_input[r <= size] - size, 0)),
        sum(pmax(r[rank_input <= size] - size, 0))
      )
    }, double(2))))
  }
  ## the numbers of observations strictly closer and tied on the map
  closer <- rank(output, ties.method = "min") - 1
  values <- unique(output)
  tied <- tabulate(match(output, values))[match(output, values)]
  sorted <- sort(output)
  t(vapply(k, function(size) {
    threshold <- sorted[size]
    inside <- output < threshold
    boundary <- output == threshold
    s <- sum(inside)
    m <- sum(boundary)
    ## trustworthiness: in the neighbourhood on the map, not in the data
    far <- pmax(rank_input - size, 0)
    trust <- sum(far[inside]) + (size - s) / m * sum(far[boundary])
    ## continuity: in the neighbourhood in the data, not on the map
    near <- rank_input <= size
    beyond <- near & output > threshold
    excess <- s + m - size
    cont <- sum(closer[beyond] + (tied[beyond] + 1) / 2 - size) +
      sum(near & boundary) * excess * (excess + 1) / (2 * m)
    c(trust, cont)
  }, double(2)))
}

#' Distances between the training observations of a map
#'
#' @param object a fitted map with its training data.
#' @returns The square matrix of the distances between the observations in
#'   the data space (squared distances for kernel maps, which have the same
#'   order).
#' @noRd
data_space_distances <- function(object) {
  if (inherits(object, "som_relational")) {
    as.matrix(object$data)
  } else if (inherits(object, "som_kernel")) {
    feature_distances(unclass(object$data))
  } else {
    as.matrix(stats::dist(completed_data(object)))
  }
}

#' Distances between the units of a prior structure, without rounding errors
#'
#' Equal distances between different pairs of units can differ by rounding
#' errors (e.g. in hexagonal grids): they are rounded so that they tie
#' exactly.
#'
#' @param grid a prior structure.
#' @returns The square matrix of the distances between the units,
#'   rounded to 8 decimal places.
#' @noRd
grid_distances <- function(grid) {
  round(grid$dist, 8)
}

#' Topographic product of a self-organising map
#'
#' `topographic_product()` computes the topographic product of a fitted
#' self-organising map (Bauer and Pawelzik, 1992), which compares, for each
#' unit, the order of the other units by the distances between their
#' prototypes in the data space and by their distances in the prior
#' structure. It needs only the prototypes of the map, not the data.
#'
#' For a unit \eqn{j} and \eqn{l = 1, \dots, K - 1}{l = 1, ..., K - 1}
#' (\eqn{K} units), let \eqn{n^A_l(j)}{nA_l(j)} be the \eqn{l}-th closest
#' unit to \eqn{j} in the prior structure and \eqn{n^V_l(j)}{nV_l(j)} the
#' \eqn{l}-th closest by the distances between the prototypes. The ratios
#' \eqn{Q_1(j, l) = d^V(j, n^A_l(j)) / d^V(j, n^V_l(j))}{Q1(j, l) = dV(j,
#' nA_l(j)) / dV(j, nV_l(j))} and \eqn{Q_2(j, l) = d^A(j, n^A_l(j)) / d^A(j,
#' n^V_l(j))}{Q2(j, l) = dA(j, nA_l(j)) / dA(j, nV_l(j))} equal 1 when the
#' two orders agree, where \eqn{d^V}{dV} is the distance between the
#' prototypes and \eqn{d^A}{dA} the distance in the prior structure. The
#' topographic product is
#' \deqn{P = \frac{1}{K (K - 1)} \sum_j \sum_{k = 1}^{K - 1}
#' \frac{1}{2k} \sum_{l = 1}^k \log(Q_1(j, l) Q_2(j, l)).}{P = 1 / (K (K -
#' 1)) sum_j sum_k (1 / (2k)) sum_{l <= k} log(Q1(j, l) Q2(j, l)).} It is 0
#' when the orders agree, negative when the prior structure has too few
#' dimensions for the data (the map is folded), positive when it has too
#' many.
#'
#' The distances between the prototypes are those of
#' [prototype_distances()]; the distances in the prior structure are the
#' Euclidean distances between the positions of the units (see
#' [som_grid()]). Their ties, frequent in a grid, are broken by the
#' distances between the prototypes (and conversely), so that the product
#' does not depend on the numbering of the units. The product is not
#' defined when two prototypes are equal: it is then `NA`, with a warning.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @returns The topographic product, a single number.
#' @references Bauer, H.-U. and Pawelzik, K. R. (1992) Quantifying the
#'   neighborhood preservation of self-organizing feature maps, *IEEE
#'   Transactions on Neural Networks*, 3(4), 570--579.
#' @family topology preservation measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' # a chain of units is too short for the data
#' chain <- fit(som_model(som_grid(48, 1)), X)
#' topographic_product(chain)
#' # a two-dimensional grid is closer to the dimension of the data
#' grid <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' topographic_product(grid)
#' @export
topographic_product <- function(object) {
  check_som_fit(object)
  check_model_metric(object, "The topographic product needs")
  prototype_dist <- as.matrix(prototype_distances(object))
  grid_dist <- grid_distances(object$model$grid)
  size <- nrow(grid_dist)
  if (size < 2L) {
    return(0)
  }
  if (any(prototype_dist[upper.tri(prototype_dist)] == 0)) {
    cli::cli_warn(
      c("The topographic product is not defined",
        "x" = "Some units have the same prototype."
      ),
      class = "yasomi_warning_equal_prototypes"
    )
    return(NA_real_)
  }
  total <- 0
  for (j in seq_len(size)) {
    others <- seq_len(size)[-j]
    by_grid <- others[order(grid_dist[j, others], prototype_dist[j, others])]
    by_data <- others[order(prototype_dist[j, others], grid_dist[j, others])]
    terms <- log(prototype_dist[j, by_grid] / prototype_dist[j, by_data]) +
      log(grid_dist[j, by_grid] / grid_dist[j, by_data])
    total <- total + sum(cumsum(terms) / (2 * seq_along(terms)))
  }
  total / (size * (size - 1))
}

#' @rdname connectivity
#' @exportS3Method ggplot2::autoplot
autoplot.som_connectivity <- function(object, ...) {
  rlang::check_dots_empty()
  connectivity_display(object)$draw()
}

#' @rdname connectivity
#' @exportS3Method ggplot2::fortify
fortify.som_connectivity <- function(model, data, ...) {
  rlang::check_dots_empty()
  connectivity_display(model)$data
}

#' Display of the connectivity of a map
#'
#' @param x an object of class `"som_connectivity"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
connectivity_display <- function(x) {
  ## a connection across the edges of a cylinder or a torus is drawn as two
  ## segments, from each unit to the edge of the map
  segments <- wrapped_segments(x$grid, x$edges$unit, x$edges$other)
  data <- cbind(
    x$edges[segments$pair, , drop = FALSE],
    segments[c("x", "y", "xend", "yend")]
  )
  rownames(data) <- NULL
  cells <- grid_cells(x$grid)
  draw <- function() {
    ## the violations are drawn last, above the other connections
    ordered <- data[order(data$violation), ]
    plot <- ggplot2::ggplot() +
      ggplot2::geom_polygon(
        data = cells,
        ggplot2::aes(.data$x, .data$y, group = .data$unit),
        fill = "white", colour = "grey85"
      )
    ## a map with a single unit has no connection
    if (nrow(ordered) > 0L) {
      plot <- plot +
        ggplot2::geom_segment(
          data = ordered,
          ggplot2::aes(.data$x, .data$y,
            xend = .data$xend, yend = .data$yend,
            linewidth = .data$strength, colour = .data$violation
          ),
          lineend = "round"
        ) +
        ggplot2::scale_linewidth(range = c(0.2, 2.5), name = "strength") +
        ggplot2::scale_colour_manual(
          values = c("FALSE" = "grey25", "TRUE" = "#D55E00"),
          labels = c("FALSE" = "neighbours", "TRUE" = "violation"),
          name = "connection"
        )
    }
    plot + map_layers()
  }
  list(data = data, draw = draw)
}

#' @rdname topographic_function
#' @exportS3Method ggplot2::autoplot
autoplot.som_topographic_function <- function(object, ...) {
  rlang::check_dots_empty()
  topographic_function_display(object)$draw()
}

#' @rdname topographic_function
#' @exportS3Method ggplot2::fortify
fortify.som_topographic_function <- function(model, data, ...) {
  rlang::check_dots_empty()
  topographic_function_display(model)$data
}

#' Display of the topographic function of a map
#'
#' @param x an object of class `"som_topographic_function"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
topographic_function_display <- function(x) {
  data <- data.frame(k = x$k, value = x$value)
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$k, .data$value)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
      ggplot2::scale_x_continuous(breaks = integer_breaks) +
      ggplot2::labs(x = "k", y = quote(Phi(k)))
  }
  list(data = data, draw = draw)
}

#' Plot the trustworthiness and the continuity of a map
#'
#' `autoplot()` displays the trustworthiness and the continuity of a
#' self-organising map computed by [trustworthiness()], against the size of
#' the neighbourhoods. `fortify()` gives the data drawn by `autoplot()`.
#'
#' @param object,model an object of class `"som_trustworthiness"` returned
#'   by [trustworthiness()].
#' @param data not used (an argument of the generic).
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame with columns `k`, `measure` (a factor) and `value`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' X <- scale(na.omit(countries[, 8:26]))
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' ggplot2::autoplot(trustworthiness(map))
#' @exportS3Method ggplot2::autoplot
autoplot.som_trustworthiness <- function(object, ...) {
  rlang::check_dots_empty()
  trustworthiness_display(object)$draw()
}

#' @rdname autoplot.som_trustworthiness
#' @exportS3Method ggplot2::fortify
fortify.som_trustworthiness <- function(model, data, ...) {
  rlang::check_dots_empty()
  trustworthiness_display(model)$data
}

#' Display of the trustworthiness and continuity of a map
#'
#' @param x an object of class `"som_trustworthiness"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
trustworthiness_display <- function(x) {
  measures <- c("trustworthiness", "continuity")
  data <- data.frame(
    k = rep(x$k, times = 2),
    measure = factor(rep(measures, each = nrow(x)), levels = measures),
    value = c(x$trustworthiness, x$continuity)
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$k, .data$value,
      colour = .data$measure
    )) +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::scale_x_continuous(breaks = integer_breaks) +
      ggplot2::labs(x = "size of the neighbourhoods", y = NULL, colour = NULL)
  }
  list(data = data, draw = draw)
}

#' Integer breaks of an axis
#'
#' @param limits the limits of the axis.
#' @returns Pretty breaks that are whole numbers.
#' @noRd
integer_breaks <- function(limits) {
  breaks <- pretty(limits)
  unique(round(breaks[breaks == round(breaks)]))
}
