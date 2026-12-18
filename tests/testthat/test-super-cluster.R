# Super-clusters of the prototypes (#20).

#' A map of random data with prototypes without ties
#' @noRd
random_map <- function(topology = "hexagonal", seed = 3, ...) {
  withr::local_seed(seed)
  X <- matrix(rnorm(300 * 4), 300)
  fit(som_model(som_grid(7, 5, topology = topology)), X, ...)
}

#' Naive agglomerative clustering under a contiguity constraint
#'
#' The distance between two clusters is computed from their members at each
#' step: Ward's criterion from their centroids, the linkages from the
#' distances between their members.
#' @noRd
naive_contiguous <- function(prototypes, adjacency, method) {
  d <- as.matrix(dist(prototypes))
  clusters <- as.list(seq_len(nrow(prototypes)))
  merges <- list()
  heights <- double()
  linkage <- function(a, b) {
    switch(method,
      ward.D2 = {
        na <- length(a)
        nb <- length(b)
        ca <- colMeans(prototypes[a, , drop = FALSE])
        cb <- colMeans(prototypes[b, , drop = FALSE])
        sqrt(2 * na * nb / (na + nb) * sum((ca - cb)^2))
      },
      single = min(d[a, b]),
      complete = max(d[a, b]),
      average = mean(d[a, b])
    )
  }
  while (length(clusters) > 1) {
    best <- Inf
    for (i in seq_along(clusters)) {
      for (j in seq_along(clusters)) {
        if (i < j && any(adjacency[clusters[[i]], clusters[[j]]])) {
          value <- linkage(clusters[[i]], clusters[[j]])
          if (value < best) {
            best <- value
            pair <- c(i, j)
          }
        }
      }
    }
    merged <- c(clusters[[pair[1]]], clusters[[pair[2]]])
    merges <- c(merges, list(sort(merged)))
    heights <- c(heights, best)
    clusters <- c(clusters[-pair], list(merged))
  }
  list(merges = merges, heights = heights)
}

#' Agglomerative clustering under a contiguity constraint, scanning all the
#' pairs of clusters at each step
#'
#' The former version of `contiguous_hclust()`: the closest pair of
#' neighbouring clusters is the first one found by `which.min()` in the
#' matrix of their distances.
#' @noRd
scanned_contiguous <- function(distances, adjacency, method) {
  n <- attr(distances, "Size")
  d <- as.matrix(distances)
  if (method == "ward.D2") {
    d <- d^2
  }
  diag(d) <- Inf
  size <- rep(1, n)
  id <- -seq_len(n)
  active <- rep(TRUE, n)
  merge <- matrix(0L, n - 1L, 2L)
  height <- double(n - 1L)
  for (step in seq_len(n - 1L)) {
    candidates <- d
    candidates[!adjacency] <- Inf
    best <- which.min(candidates)
    pair <- sort(c((best - 1L) %% n + 1L, (best - 1L) %/% n + 1L))
    i <- pair[1]
    j <- pair[2]
    nodes <- id[c(i, j)]
    merge[step, ] <- nodes[order(nodes > 0, abs(nodes))]
    height[step] <- d[i, j]
    others <- setdiff(which(active), c(i, j))
    d[i, others] <- lance_williams(
      d[i, others], d[j, others], d[i, j],
      size[i], size[j], size[others], method
    )
    d[others, i] <- d[i, others]
    d[j, ] <- Inf
    d[, j] <- Inf
    adjacency[i, ] <- adjacency[i, ] | adjacency[j, ]
    adjacency[, i] <- adjacency[i, ]
    adjacency[i, i] <- FALSE
    adjacency[j, ] <- FALSE
    adjacency[, j] <- FALSE
    size[i] <- size[i] + size[j]
    active[j] <- FALSE
    id[i] <- step
  }
  if (method == "ward.D2") {
    height <- sqrt(height)
  }
  list(merge = merge, height = height)
}

#' Members of the clusters created by the merges of an hclust tree
#' @noRd
merge_members <- function(tree) {
  members <- list()
  for (step in seq_len(nrow(tree$merge))) {
    members[[step]] <- sort(unlist(lapply(tree$merge[step, ], function(node) {
      if (node < 0) -node else members[[node]]
    })))
  }
  members
}

#' Whether each cluster is a connected set of units of the grid
#' @noRd
connected_clusters <- function(cluster, grid) {
  adjacency <- abs(grid$dist - 1) < 1e-8
  all(vapply(unique(cluster), function(c) {
    units <- which(cluster == c)
    reached <- units[1]
    repeat {
      new <- setdiff(
        units[colSums(adjacency[reached, units, drop = FALSE]) > 0],
        reached
      )
      if (length(new) == 0) break
      reached <- c(reached, new)
    }
    length(reached) == length(units)
  }, logical(1)))
}

test_that("without constraint, the clustering is that of hclust()", {
  map <- random_map()
  distances <- prototype_distances(map)
  everything <- matrix(TRUE, 35, 35)
  diag(everything) <- FALSE
  for (method in c("ward.D2", "complete", "average", "single")) {
    reference <- hclust(as.dist(distances), method = method)
    tree <- contiguous_hclust(distances, map$model$grid, method,
      adjacency = everything
    )
    expect_identical(tree$merge, reference$merge)
    expect_equal(tree$height, reference$height)
    expect_identical(tree$order, reference$order)
    clusters <- super_cluster(map, k = 4, method = method)
    expect_identical(clusters$tree$merge, reference$merge)
    expect_identical(clusters$cluster, unname(cutree(reference, k = 4)))
    expect_identical(
      super_cluster(map, h = 1.5, method = method)$cluster,
      unname(cutree(reference, h = 1.5))
    )
  }
})

test_that("the constrained clustering matches a naive implementation", {
  for (topology in c("rectangular", "hexagonal")) {
    map <- random_map(topology)
    adjacency <- abs(map$model$grid$dist - 1) < 1e-8
    for (method in c("ward.D2", "complete", "average", "single")) {
      tree <- super_cluster(map, method = method, contiguous = TRUE)$tree
      naive <- naive_contiguous(map$prototypes, adjacency, method)
      expect_identical(merge_members(tree), naive$merges)
      expect_equal(tree$height, naive$heights)
    }
  }
})

test_that("the closest clusters are found as by a scan of all the pairs (#162)", {
  ## rounded prototypes, with many ties, on sheets, cylinders and tori
  withr::local_seed(4)
  X <- matrix(rnorm(200 * 3), 200)
  for (topology in c("rectangular", "hexagonal")) {
    for (wrap in c("none", "horizontal", "both")) {
      map <- fit(som_model(som_grid(9, 6, topology, wrap = wrap)), X)
      for (digits in c(1, 8)) {
        map$prototypes <- round(map$prototypes, digits)
        distances <- prototype_distances(map)
        adjacency <- neighbour_matrix(map$model$grid)
        for (method in c("ward.D2", "complete", "average", "single")) {
          tree <- contiguous_hclust(distances, map$model$grid, method)
          scanned <- scanned_contiguous(distances, adjacency, method)
          expect_identical(tree$merge, scanned$merge)
          expect_identical(tree$height, scanned$height)
        }
      }
    }
  }
  ## equal prototypes: the first unit merges with its first neighbour, then
  ## the cluster with the next units in turn
  map <- fit(som_model(som_grid(3, 2)), matrix(0, 4, 2))
  tree <- super_cluster(map, method = "single", contiguous = TRUE)$tree
  expect_identical(
    tree$merge,
    rbind(c(-1L, -2L), c(-3L, 1L), c(-4L, 2L), c(-5L, 3L), c(-6L, 4L))
  )
  expect_identical(tree$height, double(5))
})

test_that("contiguous super-clusters are connected regions of the grid", {
  for (topology in c("rectangular", "hexagonal")) {
    map <- random_map(topology)
    for (method in c("ward.D2", "complete", "average", "single")) {
      for (k in c(2, 4, 7)) {
        clusters <- super_cluster(map, k = k, method = method, contiguous = TRUE)
        expect_true(connected_clusters(clusters$cluster, map$model$grid))
        expect_identical(clusters$k, as.integer(k))
        ## numbered by their first unit
        expect_identical(unique(clusters$cluster), seq_len(k))
      }
    }
  }
})

test_that("a constrained tree with an inversion cannot be cut at a height", {
  map <- fit(
    som_model(som_grid(3, 1), init = som_init_given(rbind(0, 10, 0.5))),
    matrix(c(0, 10, 0.5), ncol = 1)
  )
  map$prototypes <- cbind(c(0, 10, 0.5), 0)
  clusters <- super_cluster(map, contiguous = TRUE)
  expect_true(is.unsorted(clusters$tree$height))
  expect_equal(clusters$tree$height, c(9.5, sqrt(36.75)))
  expect_snapshot(super_cluster(map, h = 5, contiguous = TRUE), error = TRUE)
  expect_identical(
    super_cluster(map, k = 2, contiguous = TRUE)$cluster,
    c(1L, 2L, 2L)
  )
})

test_that("a clustering of the units can be given", {
  map <- random_map()
  clusters <- super_cluster(map, clusters = rep(c("b", "a", "c"), length.out = 35))
  expect_null(clusters$tree)
  expect_identical(clusters$cluster, rep(1:3, length.out = 35))
  expect_identical(clusters$k, 3L)
})

test_that("super_cluster() checks its arguments", {
  map <- random_map()
  expect_snapshot(error = TRUE, {
    super_cluster(map, k = 2, h = 1)
    super_cluster(map, k = 36)
    super_cluster(map, k = 0)
    super_cluster(map, h = "a")
    super_cluster(map, k = 2, clusters = rep(1, 35))
    super_cluster(map, clusters = 1:3)
    super_cluster(map, method = "median")
    super_cluster(map, contiguous = NA)
    super_cluster(1:3)
  })
  single <- fit(som_model(som_grid(1, 1)), matrix(rnorm(10), 5))
  expect_error(super_cluster(single), class = "yasomi_error_dimension")
})

test_that("the summary measures the separation of the observations", {
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  labels <- factor(clusters$cluster[map$unit])
  summary <- summary(clusters)
  ## sums of squares computed directly
  total <- sum(scale(X, scale = FALSE)^2)
  within <- sum(vapply(levels(labels), function(l) {
    sum(scale(X[labels == l, ], scale = FALSE)^2)
  }, double(1)))
  expect_equal(summary$r_squared, 1 - within / total)
  expect_equal(summary$pseudo_f, ((total - within) / 2) / (within / 147))
  unit_within <- sum(vapply(unique(map$unit), function(u) {
    sum(scale(X[map$unit == u, , drop = FALSE], scale = FALSE)^2)
  }, double(1)))
  expect_equal(summary$r_squared_units, 1 - unit_within / total)
  ## the analysis of variance of each variable is that of aov()
  for (v in 1:4) {
    reference <- summary(aov(X[, v] ~ labels))[[1]]
    expect_equal(summary$anova$f[v], reference[1, "F value"])
    expect_equal(summary$anova$p_value[v], reference[1, "Pr(>F)"])
    expect_equal(
      summary$anova$r_squared[v],
      reference[1, "Sum Sq"] / sum(reference[, "Sum Sq"])
    )
  }
  expect_identical(summary$anova$variable, colnames(X))
  expect_identical(summary$clusters$units, tabulate(clusters$cluster, 3))
  expect_identical(summary$clusters$observations, tabulate(as.integer(labels), 3))
  expect_identical(summary$clusters$weight, as.double(tabulate(labels, 3)))
})

test_that("the sums of squares are the same for every type of map", {
  withr::local_seed(4)
  X <- matrix(rnorm(40 * 3), 40)
  weights <- runif(40)
  labels <- sample(1:4, 40, replace = TRUE)
  numeric <- list(
    data = X, unit = rep(1, 40), weights = weights
  )
  class(numeric) <- c("som_numeric", "som_fit")
  relational <- numeric
  relational$data <- dist(X)
  class(relational) <- c("som_relational", "som_fit")
  kernel <- numeric
  kernel$data <- as_kernel_matrix(tcrossprod(X))
  class(kernel) <- c("som_kernel", "som_fit")
  reference <- sum(vapply(1:4, function(l) {
    w <- weights[labels == l]
    x <- X[labels == l, , drop = FALSE]
    centre <- colSums(w * x) / sum(w)
    sum(w * rowSums(sweep(x, 2, centre)^2))
  }, double(1)))
  for (map in list(numeric, relational, kernel)) {
    expect_equal(within_sum_squares(observation_sums(map), labels), reference)
  }
})

test_that("the summary uses the weights of the observations", {
  X <- scale(iris[1:4])
  weights <- rep(1:3, 50)
  model <- som_model(som_grid(6, 5, topology = "hexagonal"))
  weighted <- fit(model, X, weights = weights)
  replicated <- fit(model, replicate_rows(X, weights))
  expect_equal(weighted$prototypes, replicated$prototypes)
  first <- summary(super_cluster(weighted, k = 4))
  second <- summary(super_cluster(replicated, k = 4))
  expect_equal(first$r_squared, second$r_squared)
  expect_equal(first$r_squared_units, second$r_squared_units)
  expect_equal(first$anova$r_squared, second$anova$r_squared)
  expect_equal(first$clusters$weight, second$clusters$weight)
  ## the F statistics are those of the weighted least squares
  labels <- factor(super_cluster(weighted, k = 4)$cluster[weighted$unit])
  for (v in 1:4) {
    reference <- anova(lm(X[, v] ~ labels, weights = weights))
    expect_equal(first$anova$f[v], reference[1, "F value"])
  }
  ## observations of null weight are left out
  weights[1:10] <- 0
  map <- fit(model, X, weights = weights)
  summary <- summary(super_cluster(map, k = 4))
  expect_identical(sum(summary$clusters$observations), 140L)
})

test_that("the summary describes super-clusters without observations", {
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(8, 6)), X)
  empty <- setdiff(seq_len(48), map$unit)
  expect_true(length(empty) > 0)
  ## the empty units form a super-cluster of their own (the super-clusters
  ## are numbered in the order of the grid)
  clusters <- ifelse(map$prototypes[, 1] < 0, 1L, 2L)
  clusters[empty] <- 3L
  grouped <- super_cluster(map, clusters = clusters)
  void <- unique(grouped$cluster[empty])
  summary <- summary(grouped)
  expect_identical(summary$clusters$observations[void], 0L)
  expect_identical(summary$clusters$weight[void], 0)
  expect_equal(
    summary$r_squared,
    summary(super_cluster(map, clusters = pmin(clusters, 2L)))$r_squared
  )
})

test_that("the summary needs a cut and the training data", {
  map <- random_map()
  expect_snapshot(error = TRUE, {
    summary(super_cluster(map))
    summary(super_cluster(map, k = 2), extra = 1)
  })
  no_data <- random_map(keep_data = FALSE)
  expect_error(
    summary(super_cluster(no_data, k = 2)),
    class = "yasomi_error_missing_data"
  )
  ## a single super-cluster has no statistic
  summary <- summary(super_cluster(map, k = 1))
  expect_identical(summary$r_squared, 0)
  expect_true(is.na(summary$pseudo_f))
  expect_true(all(is.na(summary$anova$f)))
})

test_that("relational and kernel maps have super-clusters", {
  X <- scale(iris[1:4])
  model <- som_model(som_grid(6, 5, topology = "hexagonal"))
  relational <- fit(model, dist(X))
  summary <- summary(super_cluster(relational, k = 3))
  labels <- super_cluster(relational, k = 3)$cluster[relational$unit]
  numeric <- list(data = X, unit = relational$unit, weights = NULL)
  class(numeric) <- c("som_numeric", "som_fit")
  stats <- observation_sums(numeric)
  expect_equal(
    summary$r_squared,
    1 - within_sum_squares(stats, labels) / within_sum_squares(stats, rep(1, 150))
  )
  expect_null(summary$anova)
  kernel <- fit(model, as_kernel_matrix(tcrossprod(X)))
  expect_s3_class(summary(super_cluster(kernel, k = 3)), "summary_som_super_cluster")
})

test_that("predict() gives the super-clusters of new observations", {
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  predicted <- predict(clusters, X)
  expect_identical(predicted$.unit, map$unit)
  expect_identical(predicted$.super_cluster, clusters$cluster[map$unit])
  expect_named(
    predict(clusters, X[1:3, ], second_unit = TRUE),
    c(".unit", ".distance", ".second_unit", ".super_cluster")
  )
  expect_snapshot(predict(super_cluster(map), X), error = TRUE)
})

test_that("the explained variance grows with the number of super-clusters", {
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  variance <- explained_variance(clusters, 30, rlang::current_env())
  expect_identical(variance$k, 1:30)
  expect_equal(variance$r_squared[1], 0)
  expect_equal(
    variance$r_squared[3],
    summary(clusters)$r_squared
  )
  expect_equal(variance$r_squared[30], attr(variance, "units"))
  expect_false(is.unsorted(variance$r_squared))
})

test_that("super-clusters are printed", {
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  expect_snapshot({
    super_cluster(map, k = 3)
    super_cluster(map, k = 3, method = "average", contiguous = TRUE)
    super_cluster(map)
    super_cluster(map, clusters = rep(1:2, 15))
    summary(super_cluster(map, k = 3))
  })
  relational <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), dist(X))
  expect_snapshot(summary(super_cluster(relational, k = 3)))
})

test_that("the displays of super-clusters have their data", {
  skip_if_not_installed("ggplot2")
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  ## the hit map coloured by super-cluster
  hits <- ggplot2::fortify(clusters)
  expect_identical(hits$fill, factor(clusters$cluster)[hits$unit])
  expect_identical(
    ggplot2::fortify(clusters, type = "components"),
    ggplot2::fortify(map, type = "components")
  )
  given <- ggplot2::fortify(clusters, fill = seq_len(30))
  expect_identical(given$fill, given$unit)
  ## the dendrogram: three segments per merge, coloured below the cut
  segments <- ggplot2::fortify(clusters, type = "dendrogram")
  expect_identical(nrow(segments), 3L * 29L)
  expect_identical(sort(unique(segments$super_cluster)), 1:3)
  expect_identical(sum(is.na(segments$super_cluster)), 2L * 3L - 3L)
  leaves <- segments[segments$y == 0, ]
  expect_setequal(leaves$x, 1:30)
  expect_identical(
    leaves$super_cluster[order(leaves$x)],
    clusters$cluster[clusters$tree$order]
  )
  expect_true(all(is.na(
    ggplot2::fortify(super_cluster(map), type = "dendrogram")$super_cluster
  )))
  ## the explained variance, up to 20 super-clusters
  variance <- ggplot2::fortify(clusters, type = "variance")
  expect_identical(variance$k, 1:20)
  expect_equal(variance$r_squared[3], summary(clusters)$r_squared)
  expect_identical(
    nrow(ggplot2::fortify(super_cluster(map, k = 25), type = "variance")),
    25L
  )
})

test_that("the displays of super-clusters check their arguments", {
  skip_if_not_installed("ggplot2")
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  given <- super_cluster(map, clusters = rep(1:3, 10))
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(clusters, type = "dendrogram", fill = 1)
    ggplot2::autoplot(given, type = "dendrogram")
    ggplot2::autoplot(super_cluster(map), type = "components")
    ggplot2::autoplot(clusters, colour = 1)
    ggplot2::autoplot(clusters, borders = 1)
    ggplot2::autoplot(clusters, "data", 1)
  })
  expect_warning(
    ggplot2::autoplot(clusters, type = "components", fill = 1),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("super-clusters are displayed", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  X <- scale(iris[1:4])
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  vdiffr::expect_doppelganger("super-clusters", ggplot2::autoplot(clusters))
  vdiffr::expect_doppelganger(
    "super-cluster dendrogram",
    ggplot2::autoplot(clusters, type = "dendrogram")
  )
  vdiffr::expect_doppelganger(
    "super-cluster tree",
    ggplot2::autoplot(super_cluster(map), type = "dendrogram")
  )
  vdiffr::expect_doppelganger(
    "super-cluster variance",
    ggplot2::autoplot(clusters, type = "variance")
  )
  vdiffr::expect_doppelganger(
    "super-cluster data",
    ggplot2::autoplot(clusters, type = "data", values = iris$Species)
  )
})
