#' Super-clusters of the prototypes of a map
#'
#' `super_cluster()` groups the units of a fitted self-organising map into
#' super-clusters, with a hierarchical clustering of their prototypes: a
#' map with many units is easier to interpret through a few groups of
#' similar units, which are often contiguous on the grid.
#'
#' The prototypes are clustered with [stats::hclust()], from the distances
#' between them in the data space ([prototype_distances()]), so that the
#' super-clusters are available for every type of map (vector data,
#' dissimilarities, kernels). The tree is cut into `k` super-clusters, or at
#' height `h`. Without `k` and `h`, the tree is kept without a cut: its
#' displays (`type = "dendrogram"` and `type = "variance"` of
#' [autoplot()][autoplot.som_super_cluster()]) help to choose the number of
#' super-clusters.
#'
#' With `contiguous = TRUE`, the clustering is constrained by the grid, to
#' segment the map into regions (Murtagh, 1995): at every merge, only
#' super-clusters that contain neighbouring units can be merged (Murtagh,
#' 1985), so that every cut of the tree gives connected regions of the map.
#' The merges use the Lance and Williams update of the chosen method; the
#' heights of a constrained tree may then decrease from one merge to the
#' next (an inversion), which prevents a cut at a given height. The
#' constrained tree is a different hierarchy, not a correction of the
#' unconstrained one: its super-clusters can differ even when those of the
#' unconstrained tree are connected, as soon as one of the merges that led
#' to them joined super-clusters that were not neighbours.
#'
#' A clustering of the units computed otherwise is given by `clusters`.
#'
#' The super-clusters partition the observations through their units:
#' [summary()][summary.som_super_cluster()] measures how well they separate
#' the observations.
#'
#' @param object a fitted self-organising map, or a k-means clustering (see
#'   [fit()][fit.kmeans_model()]), whose clusters are then grouped as the
#'   units of a map.
#' @param k the number of super-clusters.
#' @param h the height at which the tree is cut (with `contiguous = TRUE`,
#'   only for a tree without inversion).
#' @param method the agglomeration method of the hierarchical clustering:
#'   `"ward.D2"` (default, Ward's criterion), `"complete"`, `"average"` or
#'   `"single"` linkage (see [stats::hclust()]).
#' @param contiguous whether only super-clusters of neighbouring units can
#'   be merged.
#' @param clusters `NULL` (default) or a given clustering of the units: a
#'   vector with one value per unit (numbers, strings or a factor).
#' @param x an object of class `"som_super_cluster"`.
#' @param ... not used.
#' @returns `super_cluster()` returns an object of class
#'   `"som_super_cluster"`, a list with components
#'
#'   - `map`: the fitted map;
#'   - `tree`: the hierarchical clustering of the prototypes, an object of
#'     class `"hclust"` (`NULL` when `clusters` is given);
#'   - `cluster`: the super-cluster of each unit, an integer vector (`NULL`
#'     without a cut), numbered by the first unit of each super-cluster;
#'   - `k`: the number of super-clusters (`NA` without a cut);
#'   - `method` and `contiguous`: the arguments.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @references Murtagh, F. (1985) A survey of algorithms for
#'   contiguity-constrained clustering and related problems, *The Computer
#'   Journal*, 28(1), 82–88.
#'
#'   Murtagh, F. (1995) Interpreting the Kohonen self-organizing feature map
#'   using contiguity-constrained clustering, *Pattern Recognition Letters*,
#'   16(4), 399–408.
#' @seealso [summary()][summary.som_super_cluster()] and
#'   [autoplot()][autoplot.som_super_cluster()].
#' @family clustering
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' clusters <- super_cluster(map, k = 3)
#' clusters
#' table(clusters$cluster[map$unit], iris$Species)
#'
#' # super-clusters made of neighbouring units
#' super_cluster(map, k = 3, contiguous = TRUE)
#' @export
super_cluster <- function(object, k = NULL, h = NULL,
                          method = c(
                            "ward.D2", "complete", "average", "single"
                          ),
                          contiguous = FALSE, clusters = NULL) {
  object <- as_fitted_map(object)
  method <- match.arg(method)
  check_flag(contiguous)
  if (contiguous && isTRUE(object$model$kmeans)) {
    cli::cli_abort(
      c("The clusters of a k-means have no neighbours",
        "i" = "Use {.code contiguous = FALSE}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  size <- object$model$grid$size
  if (size < 2L) {
    cli::cli_abort(
      c("Super-clusters need a map with at least two units",
        "x" = "The map has a single unit."
      ),
      class = "yasomi_error_dimension"
    )
  }
  if (!is.null(clusters)) {
    if (!is.null(k) || !is.null(h)) {
      cli::cli_abort(
        "{.arg clusters} cannot be combined with {.arg k} or {.arg h}."
      )
    }
    clusters <- check_unit_values(clusters, size)
    cluster <- match(clusters, unique(clusters))
    return(new_som_super_cluster(object, NULL, cluster, method, contiguous))
  }
  if (!is.null(k) && !is.null(h)) {
    cli::cli_abort("Give {.arg k} or {.arg h}, not both.")
  }
  if (!is.null(k)) {
    check_count(k)
    if (k > size) {
      cli::cli_abort(
        c("{.arg k} must not exceed the number of units",
          "x" = "{.arg k} is {.val {k}}, but the map has {.val {size}}
                 unit{?s}."
        ),
        class = "yasomi_error_dimension"
      )
    }
  }
  if (!is.null(h)) {
    check_number(h)
  }
  check_model_metric(object, "Super-clusters need")
  distances <- prototype_distances(object)
  tree <- if (contiguous) {
    contiguous_hclust(distances, object$model$grid, method)
  } else {
    stats::hclust(stats::as.dist(distances), method = method)
  }
  cluster <- NULL
  if (!is.null(k)) {
    cluster <- stats::cutree(tree, k = k)
  } else if (!is.null(h)) {
    if (is.unsorted(tree$height)) {
      cli::cli_abort(
        c("The tree cannot be cut at a height",
          "x" = "Its heights decrease from one merge to the next.",
          "i" = "Give the number of super-clusters with {.arg k}."
        )
      )
    }
    cluster <- stats::cutree(tree, h = h)
  }
  new_som_super_cluster(object, tree, unname(cluster), method, contiguous)
}

#' Build a `"som_super_cluster"` object
#'
#' @param map the fitted map.
#' @param tree the hierarchical clustering of the prototypes, or `NULL`.
#' @param cluster the super-cluster of each unit, or `NULL`.
#' @param method,contiguous the arguments of `super_cluster()`.
#' @returns An object of class `"som_super_cluster"`.
#' @noRd
new_som_super_cluster <- function(map, tree, cluster, method, contiguous) {
  k <- if (is.null(cluster)) NA_integer_ else length(unique(cluster))
  structure(
    list(
      map = map, tree = tree, cluster = cluster, k = k, method = method,
      contiguous = contiguous
    ),
    class = "som_super_cluster"
  )
}

#' Hierarchical clustering under a contiguity constraint
#'
#' Agglomerative clustering in which two clusters can be merged only when
#' they contain neighbouring units of the grid, with the Lance and Williams
#' update of the distances between clusters. Without the constraint, it gives
#' the same tree as [stats::hclust()] (up to ties).
#'
#' @param distances the distances between the prototypes, a `"dist"` object.
#' @param grid the prior structure of the map.
#' @param method the agglomeration method: `"ward.D2"`, `"complete"`,
#'   `"average"` or `"single"`.
#' @param adjacency the logical matrix of the units that can be merged
#'   (by default the neighbouring units of `grid`).
#' @returns An object of class `"hclust"`.
#' @noRd
contiguous_hclust <- function(distances, grid, method,
                              adjacency = neighbour_matrix(grid)) {
  n <- attr(distances, "Size")
  d <- as.matrix(distances)
  if (method == "ward.D2") {
    d <- d^2
  }
  ## the clusters that can be merged with each cluster, in increasing order
  neighbours <- lapply(seq_len(n), function(i) which(adjacency[, i]))
  ## the closest of them, the first in case of ties
  nearest <- function(i) {
    candidates <- neighbours[[i]]
    if (length(candidates) == 0L) {
      return(list(distance = Inf, cluster = NA_integer_))
    }
    values <- d[candidates, i]
    best <- which.min(values)
    list(distance = values[best], cluster = candidates[best])
  }
  closest <- lapply(seq_len(n), nearest)
  closest_distance <- vapply(closest, `[[`, double(1), "distance")
  closest_cluster <- vapply(closest, `[[`, integer(1), "cluster")
  size <- rep(1, n)
  ## the identifier of each cluster in the merge matrix of hclust: -i for
  ## the singleton i, the step of its creation for a merged cluster
  id <- -seq_len(n)
  active <- rep(TRUE, n)
  merge <- matrix(0L, n - 1L, 2L)
  height <- double(n - 1L)
  for (step in seq_len(n - 1L)) {
    ## the closest pair, the first one in the order of the units in case
    ## of ties: the first cluster closest to another, with the first of
    ## the clusters closest to it, which comes after it
    i <- which.min(closest_distance)
    j <- closest_cluster[i]
    pair <- id[c(i, j)]
    ## the convention of hclust: singletons first, then by identifier
    merge[step, ] <- pair[order(pair > 0, abs(pair))]
    height[step] <- d[i, j]
    others <- which(active)
    others <- others[others != i & others != j]
    d[i, others] <- lance_williams(
      d[i, others], d[j, others], d[i, j],
      size[i], size[j], size[others], method
    )
    d[others, i] <- d[i, others]
    for (k in neighbours[[j]]) {
      if (k != i) {
        neighbours[[k]] <- sort(union(neighbours[[k]][neighbours[[k]] != j], i))
      }
    }
    merged <- union(neighbours[[i]], neighbours[[j]])
    neighbours[[i]] <- sort(merged[merged != i & merged != j])
    neighbours[[j]] <- integer()
    size[i] <- size[i] + size[j]
    active[j] <- FALSE
    id[i] <- step
    closest_distance[j] <- Inf
    closest <- nearest(i)
    closest_distance[i] <- closest$distance
    closest_cluster[i] <- closest$cluster
    ## the clusters next to the merged one: those that were closest to i or
    ## j look again, the others compare their new distance to i
    around <- neighbours[[i]]
    lost <- closest_cluster[around] %in% c(i, j)
    for (k in around[lost]) {
      closest <- nearest(k)
      closest_distance[k] <- closest$distance
      closest_cluster[k] <- closest$cluster
    }
    around <- around[!lost]
    value <- d[around, i]
    better <- value < closest_distance[around] |
      (value == closest_distance[around] & i < closest_cluster[around])
    closest_distance[around[better]] <- value[better]
    closest_cluster[around[better]] <- i
  }
  if (method == "ward.D2") {
    height <- sqrt(height)
  }
  structure(
    list(
      merge = merge, height = height, order = merge_order(merge),
      labels = NULL, method = method, call = NULL,
      dist.method = "prototype distances"
    ),
    class = "hclust"
  )
}

#' Lance and Williams update of the distances between clusters
#'
#' @param dki,dkj the distances between the clusters `k` and the merged
#'   clusters `i` and `j` (squared distances for Ward's criterion).
#' @param dij the distance between `i` and `j`.
#' @param ni,nj,nk the sizes of the clusters.
#' @param method the agglomeration method.
#' @returns The distances between the clusters `k` and the union of `i` and
#'   `j`.
#' @noRd
lance_williams <- function(dki, dkj, dij, ni, nj, nk, method) {
  switch(method,
    ward.D2 = ((ni + nk) * dki + (nj + nk) * dkj - nk * dij) /
      (ni + nj + nk),
    complete = pmax(dki, dkj),
    average = (ni * dki + nj * dkj) / (ni + nj),
    single = pmin(dki, dkj)
  )
}

#' Neighbouring units of a grid
#'
#' @param grid a prior structure.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours (see `neighbour_pairs()`).
#' @returns The logical matrix of the pairs of neighbouring units, adjacent
#'   in the lattice of the grid (across the edges of a cylinder or a torus
#'   too).
#' @noRd
neighbour_matrix <- function(grid, diagonals = FALSE) {
  adjacency <- matrix(FALSE, grid$size, grid$size)
  pairs <- neighbour_pairs(grid, diagonals)
  adjacency[pairs] <- TRUE
  adjacency[pairs[, 2:1, drop = FALSE]] <- TRUE
  adjacency
}

#' Order of the leaves of a tree
#'
#' @param merge the merge matrix of an `"hclust"` object (with at least one
#'   merge).
#' @returns The order of the leaves in the dendrogram, the left branch of
#'   each merge first.
#' @noRd
merge_order <- function(merge) {
  n <- nrow(merge)
  leaves <- vector("list", n)
  for (step in seq_len(n)) {
    leaves[[step]] <- unlist(lapply(merge[step, ], function(node) {
      if (node < 0) -node else leaves[[node]]
    }))
  }
  leaves[[n]]
}

#' @rdname super_cluster
#' @export
format.som_super_cluster <- function(x, ...) {
  # nolint next: object_usage_linter. Used in a cli message.
  map <- x$map
  cli::cli_format_method({
    cli::cli_h2("Super-clusters of a self-organising map")
    if (is.null(x$tree)) {
      cli::cli_bullets(c("*" = "Clustering of the units given by the user."))
    } else {
      # nolint next: object_usage_linter. Used in a cli message.
      constraint <- if (x$contiguous) ", contiguous" else ""
      cli::cli_bullets(c(
        "*" = "Hierarchical clustering of the prototypes: {.val {x$method}}
               method{constraint}."
      ))
    }
    if (is.na(x$k)) {
      cli::cli_bullets(c(
        "*" = "Tree not cut: give {.arg k} or {.arg h} to
               {.fn super_cluster}."
      ))
    } else {
      # nolint next: object_usage_linter. Used in a cli message.
      units <- tabulate(x$cluster, x$k)
      cli::cli_bullets(c(
        "*" = "{x$k} super-cluster{?s}, with {.val {units}} units."
      ))
    }
    cli::cli_bullets(c("*" = "Map: {grid_description(map$model$grid)}."))
  })
}

#' @rdname super_cluster
#' @export
print.som_super_cluster <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Summarise the super-clusters of a map
#'
#' `summary()` measures how well the super-clusters of a map separate the
#' observations used to fit it: each observation belongs to the
#' super-cluster of its unit.
#'
#' The separation is measured by the proportion of the variance (the
#' weighted sum of the squared distances to the mean) explained by the
#' super-clusters, \eqn{R^2 = B / T}, where \eqn{T} is the total sum of
#' squares and \eqn{B = T - W} the sum of squares between the super-clusters,
#' \eqn{W} being the sum of the sums of squares within the super-clusters.
#' These sums are computed from the distances between the observations, as
#' in the multivariate analysis of variance based on distances of Anderson
#' (2001): for a super-cluster \eqn{c} of total weight \eqn{w_c},
#' \deqn{W_c = \frac{1}{2 w_c}\sum_{i, j \in c} w_i w_j d^2(x_i, x_j),}{W_c =
#' sum_{i, j in c} w_i w_j d^2(x_i, x_j) / (2 w_c),}
#' so that they apply to every type of map: squared Euclidean distances for
#' vector data, squared dissimilarities for a relational map, squared
#' distances in the feature space for a kernel map. The pseudo-\eqn{F}
#' statistic compares the separation of partitions with different numbers
#' of super-clusters: the larger, the better. For \eqn{g} super-clusters and
#' \eqn{n} observations, it is the index of Caliński and Harabasz (1974):
#' \deqn{F = \frac{B / (g - 1)}{W / (n - g)}.}{F = (B / (g - 1)) / (W / (n -
#' g)).}
#' For vector data, `summary()` also gives the analysis of variance of each
#' variable, with its \eqn{F} statistic and the p-value of the Fisher test,
#' which shows the variables that separate the super-clusters best.
#'
#' These statistics are descriptive: as the super-clusters are built from
#' the data, they separate them better than groups given a priori would,
#' and the p-values are not valid tests of the existence of the
#' super-clusters (nor would be the permutation test of Anderson, 2001).
#'
#' The weights of the observations are those used to fit the map; the
#' degrees of freedom count the observations of positive weight.
#'
#' @param object an object of class `"som_super_cluster"`, with a cut (see
#'   [super_cluster()]).
#' @param x an object of class `"summary_som_super_cluster"`.
#' @param ... not used.
#' @returns `summary()` returns an object of class
#'   `"summary_som_super_cluster"`, a list with components
#'
#'   - `clusters`: a data frame with one row per super-cluster, its number
#'     (`super_cluster`), its numbers of `units` and `observations` and its
#'     `weight` (the total weight of its observations);
#'   - `r_squared`: the proportion of variance explained by the
#'     super-clusters, and `r_squared_units`, the proportion explained by the
#'     units of the map;
#'   - `pseudo_f`: the pseudo-\eqn{F} statistic (`NA` for a single
#'     super-cluster);
#'   - `anova`: for vector data, a data frame with one row per variable, its
#'     `f` statistic, `p_value` and `r_squared`; `NULL` otherwise.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @references Anderson, M. J. (2001) A new method for non-parametric
#'   multivariate analysis of variance, *Austral Ecology*, 26(1), 32–46.
#'
#'   Caliński, T. and Harabasz, J. (1974) A dendrite method for cluster
#'   analysis, *Communications in Statistics*, 3(1), 1–27.
#' @family clustering
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' summary(super_cluster(map, k = 3))
#' @export
summary.som_super_cluster <- function(object, ...) {
  rlang::check_dots_empty()
  check_cut(object)
  map <- object$map
  check_model_metric(
    map, "The sums of squares of super-clusters need", "observations"
  )
  stats <- observation_sums(map)
  labels <- super_cluster_labels(object)
  positive <- stats$weights > 0
  n <- sum(positive)
  g <- length(unique(labels[positive]))
  total <- within_sum_squares(stats, rep(1L, length(labels)))
  within <- within_sum_squares(stats, labels)
  k <- object$k
  clusters <- data.frame(
    super_cluster = seq_len(k),
    units = tabulate(object$cluster, k),
    observations = tabulate(labels[positive], k),
    weight = weighted_counts(labels, stats$weights, k)
  )
  structure(
    list(
      clusters = clusters,
      r_squared = 1 - within / total,
      r_squared_units = 1 - within_sum_squares(stats, map$unit) / total,
      pseudo_f = pseudo_f_statistic(total, within, n, g),
      anova = variable_anova(map, labels, stats$weights)
    ),
    class = "summary_som_super_cluster"
  )
}

#' @rdname summary.som_super_cluster
#' @export
format.summary_som_super_cluster <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2("Super-clusters of a self-organising map")
    cli::cli_bullets(c(
      "*" = "{nrow(x$clusters)} super-cluster{?s}, with
             {.val {x$clusters$observations}} observations.",
      "*" = "Explained variance: {format_percent(x$r_squared)}
             ({format_percent(x$r_squared_units)} for the units of the
             map).",
      "*" = "Pseudo-F: {format(x$pseudo_f, digits = 4)}."
    ))
    if (!is.null(x$anova)) {
      cli::cli_text("")
      cli::cli_text("Analysis of variance of the variables:")
      cli::cli_verbatim(utils::capture.output(print(
        data.frame(
          F = signif(x$anova$f, 4),
          p.value = format.pval(x$anova$p_value, digits = 3),
          R2 = round(x$anova$r_squared, 3),
          row.names = x$anova$variable
        )
      )))
    }
  })
}

#' @rdname summary.som_super_cluster
#' @export
print.summary_som_super_cluster <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Abort when super-clusters have no cut
#'
#' @param object an object of class `"som_super_cluster"`.
#' @param call the environment of the call, for the error message.
#' @returns `object`, invisibly.
#' @noRd
check_cut <- function(object, call = rlang::caller_env()) {
  if (is.na(object$k)) {
    cli::cli_abort(
      c("The tree of the super-clusters is not cut",
        "i" = "Give {.arg k} or {.arg h} to {.fn super_cluster}."
      ),
      call = call
    )
  }
  invisible(object)
}

#' Quantities of the observations for their sums of squares
#'
#' @param map a fitted map with its training data.
#' @param call the environment of the call, for the error message.
#' @returns A list with `weights`, the weights of the observations, and,
#'   for vector data, `vectors`, the weighted observations, and `norm`, the
#'   weighted sum of their squared norms; for the other maps, `pairs`, the
#'   squared distances between the observations multiplied by the products
#'   of their weights.
#' @noRd
observation_sums <- function(map, call = rlang::caller_env()) {
  weights <- map$weights
  if (is.null(weights)) {
    weights <- rep(1, length(map$unit))
  }
  if (is.null(map$data)) {
    abort_missing_data("The sums of squares of the super-clusters",
      hint = "Fit the map with {.code keep_data = TRUE}.", call = call
    )
  }
  if (inherits(map, "som_numeric")) {
    data <- completed_data(map)
    list(
      weights = weights, vectors = weights * data,
      norm = sum(weights * rowSums(data^2))
    )
  } else {
    squared <- data_space_distances(map)
    if (inherits(map, "som_relational")) {
      squared <- squared^2
    }
    list(weights = weights, pairs = squared * outer(weights, weights))
  }
}

#' Sum of the sums of squares within groups of observations
#'
#' @param stats the quantities computed by `observation_sums()`.
#' @param labels the group of each observation.
#' @returns The sum over the groups of the weighted sums of the squared
#'   distances of their observations to their means.
#' @noRd
within_sum_squares <- function(stats, labels) {
  weights <- rowsum(stats$weights, labels)[, 1]
  keep <- weights > 0
  if (!is.null(stats$vectors)) {
    sums <- rowsum(stats$vectors, labels)
    stats$norm - sum(rowSums(sums^2)[keep] / weights[keep])
  } else {
    sums <- rowsum(t(rowsum(stats$pairs, labels)), labels)
    sum(diag(sums)[keep] / (2 * weights[keep]))
  }
}

#' Pseudo-F statistic of a partition
#'
#' @param total,within the total and within groups sums of squares.
#' @param n,g the numbers of observations and of groups.
#' @returns The statistic, `NA` when it is not defined.
#' @noRd
pseudo_f_statistic <- function(total, within, n, g) {
  if (g < 2L || n <= g) {
    return(NA_real_)
  }
  ((total - within) / (g - 1)) / (within / (n - g))
}

#' Analysis of variance of each variable
#'
#' @param map a fitted map.
#' @param labels the super-cluster of each observation.
#' @param weights the weights of the observations.
#' @returns For vector data, a data frame with one row per variable and
#'   columns `variable`, `f`, `p_value` and `r_squared`; `NULL` otherwise.
#' @noRd
variable_anova <- function(map, labels, weights) {
  if (!inherits(map, "som_numeric")) {
    return(NULL)
  }
  positive <- weights > 0
  data <- completed_data(map)[positive, , drop = FALSE]
  labels <- labels[positive]
  n <- sum(positive)
  weights <- weights[positive] * n / sum(weights[positive])
  g <- length(unique(labels))
  means <- colSums(weights * data) / sum(weights)
  total <- colSums(weights * sweep(data, 2, means)^2)
  group_weights <- rowsum(weights, labels)[, 1]
  group_means <- rowsum(weights * data, labels) / group_weights
  between <- colSums(group_weights * sweep(group_means, 2, means)^2)
  within <- total - between
  defined <- g >= 2L && n > g
  f <- if (defined) (between / (g - 1)) / (within / (n - g)) else NA_real_
  variables <- colnames(data)
  if (is.null(variables)) {
    variables <- paste0("V", seq_len(ncol(data)))
  }
  data.frame(
    variable = variables,
    f = unname(f),
    p_value = if (defined) {
      unname(stats::pf(f, g - 1, n - g, lower.tail = FALSE))
    } else {
      NA_real_
    },
    r_squared = unname(between / total)
  )
}

#' Format a proportion as a percentage
#'
#' @param x a number between 0 and 1.
#' @returns A string.
#' @noRd
format_percent <- function(x) {
  paste0(format(100 * x, digits = 3), "%")
}

#' Super-clusters of new observations
#'
#' `predict()` assigns new observations to the units of the map of the
#' super-clusters, then to their super-clusters.
#'
#' An observation of a generative topographic mapping belongs to each
#' super-cluster with a probability, the sum of the responsibilities of its
#' units (see [responsibilities()]): its super-cluster is the most probable
#' one, which is not always that of its most probable unit, and
#' `.probability` gives its probability. The same rule gives the
#' super-clusters of the training observations in `summary()`, in the
#' displays and in [describe_units()].
#'
#' @param object an object of class `"som_super_cluster"`, with a cut (see
#'   [super_cluster()]).
#' @param new_data the new observations, as for the `predict()` method of the
#'   map (e.g. [predict.som_numeric()]).
#' @param ... further arguments of the `predict()` method of the map.
#' @returns The data frame returned by the `predict()` method of the map,
#'   with a `.super_cluster` column (an integer) and, for a GTM,
#'   `.probability`, the probability of this super-cluster.
#' @family clustering
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' predict(super_cluster(map, k = 3), X[c(1, 51, 101), ])
#' @export
predict.som_super_cluster <- function(object, new_data, ...) {
  check_cut(object)
  units <- stats::predict(object$map, new_data, ...)
  if (inherits(object$map, "gtm_fit")) {
    ## the method of the map already warned about the unknown levels
    dots <- list(...)
    norms <- dots[names(dots) %in% "new_data_norms"]
    probabilities <- withCallingHandlers(
      rlang::inject(super_cluster_probabilities(object, new_data, !!!norms)),
      yasomi_warning_novel_level = function(cnd) rlang::cnd_muffle(cnd)
    )
    units$.super_cluster <- max.col(probabilities, ties.method = "first")
    units$.probability <- probabilities[
      cbind(seq_len(nrow(probabilities)), units$.super_cluster)
    ]
    return(units)
  }
  units$.super_cluster <- object$cluster[units$.unit]
  units
}

#' Proportion of variance explained by the cuts of a tree
#'
#' @param object an object of class `"som_super_cluster"` with a tree.
#' @param max_k the largest number of super-clusters.
#' @param call the environment of the call, for the error messages.
#' @returns A data frame with columns `k` (from 1 to `max_k`) and
#'   `r_squared`, with the attribute `units`, the proportion of variance
#'   explained by the units of the map.
#' @noRd
explained_variance <- function(object, max_k, call) {
  map <- object$map
  stats <- observation_sums(map, call = call)
  total <- within_sum_squares(stats, rep(1L, length(map$unit)))
  cuts <- stats::cutree(object$tree, k = seq_len(max_k))
  r_squared <- vapply(seq_len(max_k), function(k) {
    1 - within_sum_squares(stats, cuts[map$unit, k]) / total
  }, double(1))
  structure(
    data.frame(k = seq_len(max_k), r_squared = r_squared),
    units = 1 - within_sum_squares(stats, map$unit) / total
  )
}

#' Plot the super-clusters of a map
#'
#' `autoplot()` draws the super-clusters of a map: on the map, as a tree, or
#' through the variance they explain. `fortify()` gives the data drawn by
#' `autoplot()`.
#'
#' The display is chosen by `type`:
#'
#' - `"hits"` (default): the hit map (see [autoplot.som_fit()]), the cells
#'   coloured by super-cluster (unless `fill` is given in `...`), with
#'   thick borders between the super-clusters;
#' - `"u_matrix"`, `"smoothed_hits"`, `"p_matrix"`, `"u_star_matrix"`,
#'   `"gradient"`, `"components"`, `"prototypes"` and `"data"`: the display
#'   of the map (see [autoplot.som_fit()]), with the borders between the
#'   super-clusters;
#' - `"dendrogram"`: the tree of the hierarchical clustering of the
#'   prototypes, its leaves (the units) and the branches of each
#'   super-cluster coloured by super-cluster, with the height of the cut as
#'   a dashed line;
#' - `"variance"`: the proportion of the variance of the training data
#'   explained by the super-clusters (see [summary.som_super_cluster()]),
#'   against their number, from 1 to 20 (or to the number of units, or to
#'   `k` when it is larger); the dashed line is the proportion explained by
#'   the units of the map, the circle the chosen number;
#' - `"bars"`: one panel per super-cluster, with one bar per variable: the
#'   difference between the mean of the super-cluster and the overall mean,
#'   in standard deviations (the `"bars"` display of [describe_units()],
#'   see [autoplot()][autoplot.som_description()]). The training variables
#'   of a map of vector data are described, or the variables given in
#'   `data`; `threshold` is the test value below which a bar is pale;
#' - `"profiles"`: one panel per super-cluster, with one line per
#'   observation, through its values of the numerical variables in standard
#'   deviations from their overall means, and a thick line through the
#'   means of the super-cluster (as for a k-means, see
#'   [autoplot()][autoplot.kmeans_fit()]).
#'
#' The super-clusters of a generative topographic mapping (GTM) are drawn by
#' its own displays (see [autoplot.gtm_fit()]), with the borders between the
#' super-clusters: `"means"` (default), the posterior means of the
#' observations, coloured by super-cluster (unless `colour` is given), over
#' the magnification factors; `"responsibilities"`, `"magnification"`,
#' `"mass"`, `"components"` and `"prototypes"`. A border that follows a
#' stretched region of the map (dark) separates distant groups, a border in
#' a light region cuts a dense group. `"dendrogram"` and `"variance"` are
#' those of a map.
#'
#' The displays of the map, `"bars"` and `"profiles"` need a cut of the
#' tree; `"dendrogram"` and
#' `"variance"` need a tree (not a clustering given by the user), and
#' `"variance"` the training data of the map.
#'
#' @param object,model an object of class `"som_super_cluster"` (see
#'   [super_cluster()]).
#' @param data for `"components"` with `planes` (in `...`): `NULL`
#'   (default) or the data in which the planes are evaluated (see
#'   [fortify.som_fit()]); for `"bars"` and `"profiles"`: `NULL` or the
#'   variables that describe the super-clusters, with one row per training
#'   observation (for `autoplot()`, given in `...`).
#' @param type the display (see Details; that of the usage for the
#'   super-clusters of a self-organising map).
#' @param ... for the displays of the map, arguments of
#'   [autoplot.som_fit()], or of [autoplot.gtm_fit()] for a GTM; for
#'   `"bars"`, `data` and `threshold`; for `"profiles"`, `data`; nothing
#'   otherwise.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame: for the displays of the map, that of [fortify.som_fit()]; for
#'   `"dendrogram"`, one row per segment of the tree, with columns `x`, `y`,
#'   `xend`, `yend` and `super_cluster` (`NA` for the branches above the
#'   cut); for `"variance"`, columns `k` and `r_squared`; for `"bars"`,
#'   that of [fortify()][fortify.som_description()]; for `"profiles"`, that
#'   of [fortify()][fortify.kmeans_fit()].
#' @family clustering
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' clusters <- super_cluster(map, k = 3)
#' autoplot(clusters)
#' autoplot(clusters, type = "dendrogram")
#' autoplot(clusters, type = "variance")
#' autoplot(clusters, type = "bars")
#' autoplot(clusters, type = "profiles")
#' autoplot(clusters, type = "components")
#' autoplot(clusters, type = "data", values = iris$Species)
#'
#' # the super-clusters of a GTM
#' gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
#' autoplot(super_cluster(gtm, k = 3))
#' @exportS3Method ggplot2::autoplot
autoplot.som_super_cluster <- function(object,
                                       type = c(
                                         "hits", "dendrogram", "variance",
                                         "bars", "profiles",
                                         "u_matrix", "components",
                                         "prototypes", "data",
                                         "smoothed_hits", "p_matrix",
                                         "u_star_matrix", "gradient"
                                       ),
                                       ...) {
  type <- if (inherits(object$map, "gtm_fit")) {
    gtm_super_cluster_type(if (!missing(type)) type, trees = TRUE)
  } else {
    match.arg(type)
  }
  labels <- vapply(rlang::enquos(...), argument_label, character(1))
  super_cluster_display(object, type, list(...), labels)$draw()
}

#' @rdname autoplot.som_super_cluster
#' @exportS3Method ggplot2::fortify
fortify.som_super_cluster <- function(model, data,
                                      type = c(
                                        "hits", "dendrogram", "variance",
                                        "bars", "profiles",
                                        "u_matrix", "components",
                                        "prototypes", "data",
                                        "smoothed_hits", "p_matrix",
                                        "u_star_matrix", "gradient"
                                      ),
                                      ...) {
  type <- if (inherits(model$map, "gtm_fit")) {
    gtm_super_cluster_type(if (!missing(type)) type, trees = TRUE)
  } else {
    match.arg(type)
  }
  labels <- vapply(rlang::enquos(...), argument_label, character(1))
  dots <- list(...)
  ## the data of the planes, the second argument of the generic
  if (!missing(data)) {
    dots$data <- data
  }
  super_cluster_display(model, type, dots, labels)$data
}

#' Charts of the observations of the super-clusters
#'
#' The `"bars"` display of the description of the super-clusters, and the
#' profiles of their observations: charts of groups of observations, shared
#' with the clusters of a k-means, which do not use the map.
#'
#' @param object an object of class `"som_super_cluster"`.
#' @param type `"bars"` or `"profiles"`.
#' @param dots the arguments of the display, a list.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
super_cluster_charts <- function(object, type, dots, call) {
  check_cut(object, call = call)
  allowed <- if (type == "bars") c("data", "threshold") else "data"
  unknown <- setdiff(rlang::names2(dots), allowed)
  if (length(unknown) > 0L) {
    cli::cli_abort(
      c("The {.val {type}} display takes {.arg {allowed}} only",
        "x" = "{cli::qty(length(unknown))}Unused argument{?s}:
               {.arg {unknown}}."
      ),
      call = call
    )
  }
  if (type == "profiles") {
    return(profiles_display(
      object$map, object, dots$data, "super-cluster", call
    ))
  }
  description_display(
    describe_units(object$map, data = dots$data, clusters = object), "bars",
    2, dots$threshold %||% 2,
    call = call
  )
}

#' Display of the super-clusters of a GTM chosen by the user
#'
#' @param type `NULL` for the default display, or the `type` argument.
#' @param trees whether the displays of the tree are available.
#' @returns The display, a string.
#' @noRd
gtm_super_cluster_type <- function(type, trees) {
  match.arg(type, c(
    "means", "responsibilities", "magnification", "mass", "components",
    "prototypes", "bars", "profiles",
    if (trees) c("dendrogram", "variance")
  ))
}

#' Options of a display of the super-clusters of a GTM
#'
#' @param object an object of class `"som_super_cluster"`, whose map is a
#'   GTM.
#' @param type the display.
#' @param dots the arguments of the display of the map, a list.
#' @param labels the expressions of these arguments, as strings.
#' @param generic the name of the function that draws the display, whose
#'   method for a GTM gives the arguments and their default values.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `options`, the arguments of the display, the
#'   borders being those of the super-clusters and the observations of the
#'   `"means"` display being coloured by super-cluster unless `colour` is
#'   given, and `given`, the names of those that are given.
#' @noRd
gtm_super_cluster_options <- function(object, type, dots, labels, generic,
                                      call) {
  fn <- paste0(generic, ".gtm_fit")
  defaults <- as.list(formals(get(fn, mode = "function")))
  defaults[c("object", "type", "borders", "ggplot", "...")] <- NULL
  given <- rlang::names2(dots)
  check_display_dots(given, names(defaults), fn, call)
  check_cut(object, call = call)
  options <- utils::modifyList(lapply(defaults, eval), dots, keep.null = TRUE)
  options$borders <- object$cluster
  options$values_label <- "values"
  options$colour_label <- "super-cluster"
  if ("colour" %in% given) {
    options$colour_label <- labels[["colour"]]
  } else if (type == "means") {
    ## the most probable super-cluster of each observation
    options$colour <- factor(
      super_cluster_labels(object, options$new_data, call = call),
      sort(unique(object$cluster))
    )
    given <- c(given, "colour")
    if (!("tooltip" %in% given)) {
      ## the tooltips give the super-cluster as the value of the colour
      options$tooltip <- setdiff(options$tooltip, "group")
    }
  }
  list(options = options, given = c(given, "borders"))
}

#' Display of super-clusters
#'
#' @param object an object of class `"som_super_cluster"`.
#' @param type the display.
#' @param dots the arguments of the display of the map, a list.
#' @param labels the expressions of these arguments, as strings.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
super_cluster_display <- function(object, type, dots, labels,
                                  call = rlang::caller_env()) {
  if (type %in% c("bars", "profiles")) {
    return(super_cluster_charts(object, type, dots, call))
  }
  if (type %in% c("dendrogram", "variance")) {
    if (length(dots) > 0L) {
      cli::cli_abort(
        c("The {.val {type}} display has no option",
          "x" = "{cli::qty(length(dots))}Unused argument{?s}:
                 {.arg {rlang::names2(dots)}}."
        ),
        call = call
      )
    }
    if (is.null(object$tree)) {
      cli::cli_abort(
        c("The {.val {type}} display needs the tree of the super-clusters",
          "x" = "The super-clusters were given by the user."
        ),
        call = call
      )
    }
    if (type == "dendrogram") {
      return(dendrogram_display(object))
    }
    return(variance_display(object, call))
  }
  if (inherits(object$map, "gtm_fit")) {
    display <- gtm_super_cluster_options(
      object, type, dots, labels, "autoplot", call
    )
    return(gtm_display(
      object$map, type, display$options, display$given,
      call = call
    ))
  }
  check_cut(object, call = call)
  given <- rlang::names2(dots)
  check_display_dots(
    given, setdiff(display_arguments(), "borders"), "autoplot.som_fit", call
  )
  defaults <- list(
    fill = NULL, form = NULL, variables = NULL, planes = NULL, data = NULL,
    common_scale = FALSE, order = "data", values = NULL, glyph = "lines",
    global_scale = FALSE, clock = FALSE, smoothing = 3, radius = NULL,
    sigma = NULL, neighbourhood = "gaussian"
  )
  options <- utils::modifyList(defaults, dots, keep.null = TRUE)
  options$borders <- object$cluster
  options$fill_label <- if ("fill" %in% given) labels[["fill"]] else ""
  options$values_label <- if ("values" %in% given) {
    labels[["values"]]
  } else {
    "values"
  }
  if (type == "hits" && !("fill" %in% given)) {
    options$fill <- factor(object$cluster)
    options$fill_label <- "super-cluster"
  }
  som_fit_display(object$map, type, options, c(given, "borders"),
    call = call
  )
}

#' Check the arguments of the displays of super-clusters
#'
#' @param given the names of the arguments, `""` for an unnamed one.
#' @param allowed the names of the arguments allowed.
#' @param fn the function whose arguments they are.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL`, invisibly; an error when an argument is unnamed or not
#'   allowed.
#' @noRd
check_display_dots <- function(given, allowed, fn, call) {
  unknown <- setdiff(given[given != ""], allowed)
  # nolint next: object_usage_linter. Used in a cli message.
  unnamed <- sum(given == "")
  if (length(unknown) > 0L || unnamed > 0L) {
    cli::cli_abort(
      c("The arguments of the displays of the map must be named arguments
         of {.fn {fn}}, except {.arg borders}",
        "x" = if (length(unknown) > 0L) {
          "{cli::qty(length(unknown))}Unknown argument{?s}: {.arg {unknown}}."
        },
        "x" = if (unnamed > 0L) "{unnamed} unnamed argument{?s}.",
        "i" = if ("borders" %in% unknown) {
          "The borders are those of the super-clusters."
        }
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Dendrogram of super-clusters
#'
#' @param object an object of class `"som_super_cluster"` with a tree.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
dendrogram_display <- function(object) {
  tree <- object$tree
  segments <- dendrogram_segments(tree, object$cluster)
  cut <- NA_real_
  if (!is.na(object$k) && object$k > 1L) {
    merges <- length(tree$height)
    cut <- mean(tree$height[merges - object$k + 1:2])
  }
  draw <- function() {
    plot <- ggplot2::ggplot(segments, ggplot2::aes(
      .data$x, .data$y,
      xend = .data$xend, yend = .data$yend
    ))
    if (is.na(object$k)) {
      plot <- plot + ggplot2::geom_segment()
    } else {
      plot <- plot +
        ggplot2::geom_segment(ggplot2::aes(
          colour = factor(.data$super_cluster, seq_len(object$k))
        )) +
        ggplot2::scale_colour_discrete(
          na.value = "grey30", breaks = as.character(seq_len(object$k))
        ) +
        ggplot2::labs(colour = "super-cluster")
      if (!is.na(cut)) {
        plot <- plot +
          ggplot2::geom_hline(yintercept = cut, linetype = "dashed")
      }
    }
    plot +
      ggplot2::labs(x = NULL, y = "height") +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank()
      )
  }
  list(data = segments, draw = draw)
}

#' Segments of a dendrogram
#'
#' @param tree an object of class `"hclust"`.
#' @param cluster `NULL` or the cluster of each leaf.
#' @returns A data frame with one row per segment, columns `x`, `y`, `xend`,
#'   `yend` and `super_cluster` (the cluster of the leaves below the
#'   segment, `NA` when they belong to several clusters or without
#'   `cluster`).
#' @noRd
dendrogram_segments <- function(tree, cluster) {
  merge <- tree$merge
  n <- nrow(merge) + 1L
  position <- integer(n)
  position[tree$order] <- seq_len(n)
  if (is.null(cluster)) {
    cluster <- rep(NA_integer_, n)
  }
  node_x <- double(n - 1L)
  node_cluster <- integer(n - 1L)
  child <- function(node) {
    if (node < 0) {
      c(position[-node], 0, cluster[-node])
    } else {
      c(node_x[node], tree$height[node], node_cluster[node])
    }
  }
  rows <- vector("list", n - 1L)
  for (step in seq_len(n - 1L)) {
    left <- child(merge[step, 1])
    right <- child(merge[step, 2])
    height <- tree$height[step]
    node_x[step] <- (left[1] + right[1]) / 2
    node_cluster[step] <- if (isTRUE(left[3] == right[3])) left[3] else NA
    rows[[step]] <- data.frame(
      x = c(left[1], right[1], left[1]),
      y = c(left[2], right[2], height),
      xend = c(left[1], right[1], right[1]),
      yend = c(height, height, height),
      super_cluster = c(left[3], right[3], node_cluster[step])
    )
  }
  segments <- do.call(rbind, rows)
  segments$super_cluster <- as.integer(segments$super_cluster)
  segments
}

#' Explained variance of super-clusters
#'
#' @param object an object of class `"som_super_cluster"` with a tree.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
variance_display <- function(object, call) {
  size <- object$map$model$grid$size
  max_k <- min(size, max(20L, object$k, na.rm = TRUE))
  variance <- explained_variance(object, max_k, call)
  units <- attr(variance, "units")
  chosen <- variance[variance$k %in% object$k, , drop = FALSE]
  draw <- function() {
    ggplot2::ggplot(variance, ggplot2::aes(.data$k, .data$r_squared)) +
      ggplot2::geom_hline(yintercept = units, linetype = "dashed") +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::geom_point(
        data = chosen, shape = 1, size = 4, stroke = 1, colour = "#D55E00"
      ) +
      ggplot2::scale_x_continuous(breaks = integer_breaks) +
      ggplot2::labs(
        x = "number of super-clusters", y = "explained variance"
      )
  }
  list(data = as.data.frame(variance), draw = draw)
}
