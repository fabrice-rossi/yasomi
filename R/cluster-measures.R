## Measures of a partition of the observations, which do not depend on a
## map: they compare k-means clusterings with different numbers of clusters,
## where the quantisation error always prefers more clusters.

#' Sums of squares of the clusters of a k-means
#'
#' @param object a fitted k-means, with its data.
#' @param call the environment of the call, for the error messages.
#' @returns A list with the `total` sum of squares, the sum `within` the
#'   clusters, the number `n` of observations of positive weight and the
#'   number `g` of clusters that hold some of them, as well as `map`, the
#'   map of the k-means, and `stats` (see `observation_sums()`).
#' @noRd
cluster_sums <- function(object, call = rlang::caller_env()) {
  if (is.null(object$data)) {
    abort_missing_data("The sums of squares of a k-means",
      hint = "Fit it with {.code keep_data = TRUE}.", call = call
    )
  }
  map <- kmeans_map(object)
  stats <- observation_sums(map, call = call)
  labels <- object$cluster
  positive <- stats$weights > 0
  list(
    total = within_sum_squares(stats, rep(1L, length(labels))),
    within = within_sum_squares(stats, labels),
    n = sum(positive), g = length(unique(labels[positive])),
    map = map, stats = stats
  )
}

#' Proportion of variance explained by the clusters of a k-means
#'
#' @param object a fitted k-means, with its data.
#' @returns One minus the ratio of the sum of squares within the clusters
#'   to the total sum of squares.
#' @noRd
clusters_r_squared <- function(object) {
  sums <- cluster_sums(object)
  1 - sums$within / sums$total
}

#' Pseudo-F statistic of the clusters of a k-means
#'
#' @param object a fitted k-means, with its data.
#' @returns The statistic of Caliński and Harabasz (see
#'   `pseudo_f_statistic()`).
#' @noRd
pseudo_f <- function(object) {
  sums <- cluster_sums(object)
  pseudo_f_statistic(sums$total, sums$within, sums$n, sums$g)
}

#' Average silhouette width of the clusters of a k-means
#'
#' The silhouette of an observation (Rousseeuw, 1987) compares its mean
#' distance \eqn{a} to the other observations of its cluster with its
#' smallest mean distance \eqn{b} to the observations of another cluster:
#' \eqn{(b - a) / \max(a, b)}, and 0 for an observation alone in its
#' cluster. The distances are those of the data space (Euclidean distances
#' for vector data, the dissimilarities, the distances of the feature space
#' of a kernel). The weights act as replication counts: an observation of
#' weight 2 is at distance 0 of its copy. The distances are computed by
#' blocks of observations: the time grows as the square of their number,
#' not the memory.
#'
#' @param object a fitted k-means, with its data.
#' @param weights `NULL` for the weights of the training observations, or
#'   other weights: zero weights leave observations out, as those of the
#'   folds of `som_tune()`.
#' @param block the number of observations of a block.
#' @returns The mean of the silhouettes, weighted by the weights: `NA` with
#'   a single cluster.
#' @noRd
average_silhouette <- function(object, weights = NULL, block = 512L) {
  if (is.null(object$data)) {
    abort_missing_data("The silhouette of a k-means",
      hint = "Fit it with {.code keep_data = TRUE}."
    )
  }
  map <- kmeans_map(object)
  n <- length(map$unit)
  w <- measure_weights(map, weights, NULL) %||% rep(1, n)
  kept <- which(w > 0)
  cluster <- match(map$unit[kept], sort(unique(map$unit[kept])))
  k <- max(cluster)
  if (k < 2L) {
    return(NA_real_)
  }
  w <- w[kept]
  totals <- weighted_counts(cluster, w, k)
  distances <- silhouette_distances(map, kept)
  widths <- numeric(length(kept))
  for (start in seq(1L, length(kept), by = block)) {
    rows <- start:min(start + block - 1L, length(kept))
    ## the sums of the distances to the observations of each cluster
    sums <- t(rowsum(w * t(distances(rows)), cluster))
    own <- cbind(seq_along(rows), cluster[rows])
    inside <- sums[own] / (totals[cluster[rows]] - 1)
    means <- sweep(sums, 2, totals, "/")
    means[own] <- Inf
    outside <- apply(means, 1, min)
    width <- (outside - inside) / pmax(inside, outside)
    ## alone in its cluster, or at the same place as everything else
    alone <- totals[cluster[rows]] - 1 <= 0
    width[alone | !is.finite(width)] <- 0
    widths[rows] <- width
  }
  sum(w * widths) / sum(w)
}

#' Distances between observations for the silhouette
#'
#' @param map the map of a k-means, with its data.
#' @param kept the indices of the observations considered.
#' @returns A function of indices among `kept`, giving the matrix of the
#'   distances between these observations (rows) and all those of `kept`
#'   (columns).
#' @noRd
silhouette_distances <- function(map, kept) {
  if (inherits(map, "som_numeric")) {
    data <- completed_data(map)[kept, , drop = FALSE]
    return(function(rows) {
      unname(cross_distances(data[rows, , drop = FALSE], data))
    })
  }
  ## dissimilarities and kernels already hold a square matrix
  distances <- data_space_distances(map)[kept, kept, drop = FALSE]
  if (inherits(map, "som_kernel")) {
    distances <- sqrt(pmax(distances, 0))
  }
  function(rows) unname(distances[rows, , drop = FALSE])
}

#' Minus the average silhouette width of a k-means
#'
#' The default criterion of `som_tune()` for a k-means, which it minimises.
#'
#' @inheritParams average_silhouette
#' @returns Minus the average silhouette width.
#' @noRd
negative_silhouette <- function(object, weights = NULL) {
  -average_silhouette(object, weights)
}
