#' Distances between the prototypes of a self-organising map
#'
#' `prototype_distances()` computes the distances between all the prototypes
#' of a fitted self-organising map, in the data space. They are the basis of
#' the u-matrix (see [u_matrix()] and [distance_surface()]) and of Kaski and
#' Lagus' error measure ([kaski_lagus_error()]), and can be used to display the
#' prototypes with a non-linear projection method such as Sammon's mapping
#' ([MASS::sammon()]) or to cluster them ([stats::hclust()]).
#'
#' The distances are computed in the space where the map was trained, that
#' of its prototypes:
#'
#' - for vector data, the Euclidean distances between the prototypes, in
#'   the space of the data scaled by `scaling` (see [som_model()]) and, for
#'   a map with adaptive weights ([som_adaptive()]), weighted by the weights of
#'   the variables, which are folded into the scaling. A GTM with
#'   multinomial factors has no such distances: its model defines none
#'   between distant prototypes (see the section "Multinomial factors" of
#'   [fit()][fit.gtm_model()]), and `prototype_distances()` stops with an
#'   error of class `"yasomi_error_unsupported"`;
#' - for a relational map, the distances given by the relational formula
#'   (Rossi, 2014), which can give negative squared distances when the
#'   dissimilarities are not Euclidean. For a map of several dissimilarities,
#'   the dissimilarity is their combination with the weights of the map
#'   (`dissimilarity_weights`, all equal to 1 without adaptive weights); for
#'   a median map ([som_median()]), whose prototypes are observations, the
#'   distances are the dissimilarities between these observations;
#' - for a kernel map, the distances in the feature space of the kernel,
#'   where negative squared distances can appear when the kernel is not
#'   positive semi-definite;
#' - for a map of a contingency table (KORRESP), the distances between the
#'   whole prototypes, on the parts of the row and of the column profiles
#'   together: the rows and the columns of the table are compared with the
#'   prototypes on their own part only, but the prototypes describe both.
#'
#' Negative squared distances are replaced by zero, with a warning. The
#' displays and the measures built on the distances between the prototypes
#' share this geometry: the u-matrix, the distance surfaces, the projections
#' of the prototypes of [autoplot()][autoplot.som_fit()], the super-clusters
#' of [super_cluster()] and [topographic_product()].
#'
#' The result is a `"dist"` object, which also holds the prior structure of
#' the map. With `path = TRUE`, its `as.matrix()` method gives instead the
#' distances along the prior structure: the length of the shortest path
#' between two units in the graph whose nodes are the units, whose edges link
#' neighbouring units in the prior structure and whose edge lengths are the
#' distances between their prototypes (the distance used by
#' [kaski_lagus_error()]). The neighbours are those of
#' [topographic_error()]: the four direct neighbours of a unit in a
#' rectangular grid, eight with `diagonals = TRUE`, and six in a hexagonal
#' grid.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   or a k-means clustering (see [fit()][fit.kmeans_model()]), whose
#'   clusters are the units of a map in a row.
#' @param ... not used.
#' @returns `prototype_distances()` returns an object of class
#'   `c("som_prototype_dist", "dist")`, with the prior structure of the map in
#'   its `"grid"` attribute. The distances of a GTM have the class
#'   `"gtm_prototype_dist"` first: a GTM has no u-matrix, and
#'   [u_matrix()], [distance_surface()] and
#'   [autoplot()][autoplot.som_prototype_dist()] refuse them.
#'   `as.matrix()` returns a square matrix.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#'
#'   Rossi, F. (2014) How many dissimilarity/kernel self organizing map
#'   variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
#'   Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
#'   Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
#'   and Computing, Springer, pp. 3--23.
#' @seealso [u_matrix()] and [distance_surface()] for the distances between
#'   neighbouring units, and [autoplot()][autoplot.som_prototype_dist()] to
#'   display them.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 8, topology = "hexagonal")), X)
#' pd <- prototype_distances(map)
#'
#' # a hierarchical clustering of the prototypes
#' plot(hclust(pd, method = "ward.D2"))
#'
#' # the distances along the prior structure
#' image(as.matrix(pd, path = TRUE))
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' # display the prototypes with Sammon's mapping
#' proto_sam <- MASS::sammon(pd, trace = FALSE)
#' plot(proto_sam$points, asp = 1)
#'
#' # overlay the prior structure
#' edges <- grid_edges(map, positions = proto_sam$points)
#' segments(edges$x, edges$y, edges$xend, edges$yend)
#' @export
prototype_distances <- function(object, ...) {
  rlang::check_dots_empty()
  object <- as_fitted_map(object)
  check_model_metric(object, "{.fn prototype_distances} gives")
  all_prototype_distances(object)
}

#' Distances between all the prototypes of a fitted map
#'
#' The computation of `prototype_distances()`, without its check: for a GTM
#' with multinomial factors, the distances are those of the embedding of
#' `metric_prototypes()`, which the model defines between neighbouring
#' latent points only. They serve what reads the neighbours alone
#' (`ridge_shift()`).
#'
#' @param object a fitted map (not a k-means).
#' @returns An object of class `"som_prototype_dist"`, with the class
#'   `"gtm_prototype_dist"` first for a GTM.
#' @noRd
all_prototype_distances <- function(object) {
  prototypes <- object$prototypes
  if (inherits(object, "som_relational")) {
    squared <- prototypes %*% object$cache$Dalpha
    squared <- sweep(
      sweep(squared, 1, object$cache$nf, "-"),
      2, object$cache$nf, "-"
    )
  } else if (inherits(object, "som_kernel")) {
    pnorms <- object$cache$pnorms
    squared <- outer(pnorms, pnorms, "+") -
      2 * prototypes %*% object$cache$Kp
  } else {
    squared <- NULL
  }
  if (is.null(squared)) {
    ## in the geometry of the model for a generalised GTM
    distances <- c(stats::dist(metric_prototypes(object)))
  } else {
    ## the distance between units i < j is computed from row i, as the
    ## distances between neighbouring units of yasomi 0.3
    distances <- relational_sqrt(t(squared)[lower.tri(squared)])
  }
  result <- new_som_prototype_dist(distances, object$model$grid)
  if (inherits(object, "gtm_fit")) {
    ## the u-matrix refuses them (see `check_no_gtm()`)
    class(result) <- c("gtm_prototype_dist", class(result))
  }
  result
}

#' Build a `"som_prototype_dist"` object
#'
#' @param distances the distances between the prototypes, in the order of a
#'   `"dist"` object.
#' @param grid the prior structure of the map.
#' @returns An object of class `c("som_prototype_dist", "dist")`.
#' @noRd
new_som_prototype_dist <- function(distances, grid) {
  structure(distances,
    Size = grid$size, Diag = FALSE, Upper = FALSE, grid = grid,
    class = c("som_prototype_dist", "dist")
  )
}

#' @rdname prototype_distances
#' @param x an object of class `"som_prototype_dist"`.
#' @param path whether to give the distances along the prior structure,
#'   the lengths of shortest paths between the units (see Details).
#' @param diagonals with `path = TRUE`, whether the diagonal units of a
#'   rectangular grid are neighbours (see [topographic_error()]).
#' @export
as.matrix.som_prototype_dist <- function(x, ..., path = FALSE,
                                         diagonals = FALSE) {
  check_flag(path)
  check_flag(diagonals)
  if (!path) {
    return(NextMethod())
  }
  prototype_paths(x, diagonals)
}

#' Lengths of the paths along the prior structure between prototypes
#'
#' @param x an object of class `"som_prototype_dist"`.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours.
#' @param sources `NULL` (all the units) or the units from which the paths
#'   start.
#' @returns The matrix of the lengths of the shortest paths between the
#'   units in the graph of the neighbouring units (across the edges of a
#'   cylinder or a torus too), each edge as long as the distance between
#'   the prototypes of its units: one row per source and one column per
#'   unit.
#' @noRd
prototype_paths <- function(x, diagonals = FALSE, sources = NULL) {
  grid <- attr(x, "grid")
  pairs <- neighbour_pairs(grid, diagonals)
  graph_paths(
    pairs, grid$size, dist_entries(x, pairs),
    sources %||% seq_len(grid$size)
  )
}

#' Lengths of the paths along the prior structure between pairs of units
#'
#' @param x an object of class `"som_prototype_dist"`.
#' @param units a two-column matrix of units, whose second column may hold
#'   `NA`.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours.
#' @returns The length of the shortest path (see `prototype_paths()`) from
#'   the first unit of each row of `units` to its second unit, from the
#'   paths of the distinct first units only (the best matching units, for
#'   Kaski and Lagus' error).
#' @noRd
prototype_path_lengths <- function(x, units, diagonals = FALSE) {
  sources <- unique(units[, 1])
  paths <- prototype_paths(x, diagonals, sources)
  paths[cbind(match(units[, 1], sources), units[, 2])]
}

#' Entries of a distance object
#'
#' @param x an object of class `"dist"`.
#' @param pairs a two-column matrix of distinct points.
#' @returns The distance between the points of each row of `pairs`, read in
#'   the lower triangle stored by `x`, without building the full matrix.
#' @noRd
dist_entries <- function(x, pairs) {
  n <- attr(x, "Size")
  i <- pmin(pairs[, 1], pairs[, 2])
  j <- pmax(pairs[, 1], pairs[, 2])
  unclass(x)[n * (i - 1) - i * (i - 1) / 2 + j - i]
}
