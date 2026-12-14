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
#'   a map with adaptive weights ([som_batch()]), weighted by the weights of
#'   the variables, which are folded into the scaling;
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
#' (the u-matrix, the distance surfaces, the projections of the prototypes
#' of [autoplot()][autoplot.som_fit()], the super-clusters of
#' [super_cluster()], [topographic_product()]) share this geometry.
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
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param ... not used.
#' @returns `prototype_distances()` returns an object of class
#'   `c("som_prototype_dist", "dist")`, with the prior structure of the map in
#'   its `"grid"` attribute. `as.matrix()` returns a square matrix.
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
  check_som_fit(object)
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
    distances <- c(stats::dist(prototypes))
  } else {
    ## the distance between units i < j is computed from row i, as the
    ## distances between neighbouring units of yasomi 0.3
    distances <- relational_sqrt(t(squared)[lower.tri(squared)])
  }
  new_som_prototype_dist(distances, object$model$grid)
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
  sg <- attr(x, "grid")
  ## the edges join the neighbouring units, across the edges of a cylinder
  ## or a torus too
  pairs <- neighbour_pairs(sg, diagonals)
  distances <- as.matrix(x)[pairs]
  edges <- matrix(NA_real_, sg$size, sg$size)
  diag(edges) <- 0
  edges[pairs] <- distances
  edges[pairs[, 2:1, drop = FALSE]] <- distances
  cpp_shortest_paths(edges)
}
