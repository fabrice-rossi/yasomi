graph_map <- function() {
  X <- scale(as.matrix(iris[1:4]))
  fit(som_model(som_grid(4, 3)), X)
}

# The edges of the 2 nearest neighbours of each observation
graph_edges_knn <- function(X, k = 2) {
  D <- as.matrix(dist(X))
  diag(D) <- Inf
  neighbours <- t(apply(D, 1, order))[, seq_len(k), drop = FALSE]
  cbind(rep(seq_len(nrow(X)), k), c(neighbours))
}

# The naive projection: sums of the weights of the edges over the pairs of
# groups, both directions together
naive_projection <- function(group, edges, weights) {
  levels <- sort(unique(group))
  m <- matrix(0, length(levels), length(levels))
  for (e in seq_len(nrow(edges))) {
    a <- match(group[edges[e, 1]], levels)
    b <- match(group[edges[e, 2]], levels)
    m[min(a, b), max(a, b)] <- m[min(a, b), max(a, b)] + weights[e]
  }
  m
}

test_that("a graph is projected onto the units of a map (#22)", {
  map <- graph_map()
  X <- scale(as.matrix(iris[1:4]))
  edges <- graph_edges_knn(X)
  weights <- withr::with_seed(2, stats::runif(nrow(edges)))
  projection <- project_graph(map, cbind(edges, weights))
  expect_s3_class(projection, "som_graph")
  expect_named(projection, c("vertices", "edges", "grid", "unit_groups"))
  naive <- naive_projection(map$unit, edges, weights)
  units <- sort(unique(map$unit))
  expect_identical(projection$vertices$group, units)
  expect_identical(projection$vertices$size, tabulate(map$unit)[units])
  expect_equal(projection$vertices$internal, diag(naive))
  expect_equal(projection$vertices$x, unname(map$model$grid$pts[units, 1]))
  upper <- which(upper.tri(naive) & naive > 0, arr.ind = TRUE)
  upper <- upper[order(upper[, 1], upper[, 2]), ]
  expect_identical(projection$edges$from, units[upper[, 1]])
  expect_identical(projection$edges$to, units[upper[, 2]])
  expect_equal(projection$edges$weight, naive[upper])
  expect_equal(
    projection$edges$xend, unname(map$model$grid$pts[units[upper[, 2]], 1])
  )
  # an edge list, an adjacency matrix and an igraph object agree
  unweighted <- project_graph(map, edges)
  expect_equal(sum(unweighted$edges$weight) +
    sum(unweighted$vertices$internal), nrow(edges))
  adjacency <- matrix(0, 150, 150)
  adjacency[edges] <- 1
  directed <- project_graph(map, adjacency)
  expect_identical(directed$edges, unweighted$edges)
  expect_identical(
    project_graph(map, as.data.frame(edges)), unweighted
  )
  # a symmetric adjacency matrix is an undirected graph
  symmetric <- pmax(adjacency, t(adjacency))
  undirected <- project_graph(map, symmetric)
  pairs <- unique(t(apply(edges, 1, sort)))
  expect_equal(
    sum(undirected$edges$weight) + sum(undirected$vertices$internal),
    nrow(pairs)
  )
  # names of observations
  named <- X
  rownames(named) <- paste0("iris", 1:150)
  named_map <- fit(som_model(som_grid(4, 3)), named)
  by_name <- project_graph(
    named_map,
    data.frame(from = rownames(named)[edges[, 1]], to = rownames(named)[edges[, 2]])
  )
  expect_identical(by_name, unweighted)
})

test_that("a graph is projected onto the super-clusters (#22)", {
  map <- graph_map()
  edges <- graph_edges_knn(scale(as.matrix(iris[1:4])))
  clusters <- super_cluster(map, k = 3)
  projection <- project_graph(map, edges, clusters)
  group <- clusters$cluster[map$unit]
  naive <- naive_projection(group, edges, rep(1, nrow(edges)))
  expect_equal(projection$vertices$internal, diag(naive))
  expect_identical(projection$vertices$size, tabulate(group))
  # drawn at the unit closest to the centre of the units of each cluster
  for (k in 1:3) {
    units <- which(clusters$cluster == k)
    pts <- map$model$grid$pts[units, , drop = FALSE]
    distances <- rowSums(sweep(pts, 2, colMeans(pts))^2)
    expect_identical(projection$vertices$unit[k], units[which.min(distances)])
  }
  expect_identical(
    projection$vertices$y, unname(map$model$grid$pts[projection$vertices$unit, 2])
  )
  expect_equal(
    projection$edges$weight, naive[upper.tri(naive) & naive > 0]
  )
  expect_identical(project_graph(map, edges, clusters$cluster), projection)
  # a single cluster has no edges
  single <- project_graph(map, edges, rep(1, 12))
  expect_identical(nrow(single$edges), 0L)
  expect_identical(single$vertices$internal, nrow(edges) * 1)
  expect_snapshot(print(projection))
  expect_snapshot(print(project_graph(map, edges)))
})

test_that("igraph objects are projected (#22)", {
  skip_if_not_installed("igraph")
  map <- graph_map()
  edges <- graph_edges_knn(scale(as.matrix(iris[1:4])))
  graph <- igraph::graph_from_edgelist(edges)
  expect_identical(project_graph(map, graph), project_graph(map, edges))
  igraph::E(graph)$weight <- seq_len(nrow(edges))
  expect_identical(
    project_graph(map, graph),
    project_graph(map, cbind(edges, seq_len(nrow(edges))))
  )
  # by names, when the vertices and the observations have names
  named <- scale(as.matrix(iris[1:4]))
  rownames(named) <- paste0("iris", 1:150)
  named_map <- fit(som_model(som_grid(4, 3)), named)
  shuffled <- igraph::permute(graph, withr::with_seed(1, sample(150)))
  igraph::V(graph)$name <- rownames(named)
  expect_equal(
    project_graph(named_map, graph)$edges,
    project_graph(map, cbind(edges, seq_len(nrow(edges))))$edges
  )
  # without names, by the order of the vertices
  expect_error(
    project_graph(map, igraph::make_ring(10)),
    class = "yasomi_error_dimension"
  )
  expect_no_error(project_graph(map, shuffled))
})

test_that("invalid graphs are reported (#22)", {
  map <- graph_map()
  expect_snapshot(project_graph(map, matrix(0, 10, 10)), error = TRUE)
  expect_snapshot(project_graph(map, cbind(1:3, c(2, 3, 200))), error = TRUE)
  expect_snapshot(project_graph(map, list(1, 2)), error = TRUE)
  expect_error(
    project_graph(map, data.frame(c("a", "b"), c("c", "d"))),
    class = "yasomi_error_dimension"
  )
  expect_snapshot(
    project_graph(map, data.frame(1:2, 2:3, c("a", "b"))),
    error = TRUE
  )
})

test_that("projected graphs are drawn (#22)", {
  skip_if_not_installed("ggplot2")
  map <- graph_map()
  edges <- graph_edges_knn(scale(as.matrix(iris[1:4])))
  projection <- project_graph(map, edges)
  expect_identical(ggplot2::fortify(projection), projection$edges)
  expect_identical(
    ggplot2::fortify(projection, type = "vertices"), projection$vertices
  )
  expect_identical(integer_breaks(c(16, 18)), c(16, 17, 18))
  # the breaks of fractional weights
  weighted <- project_graph(map, cbind(edges, 0.1))
  expect_s3_class(
    ggplot2::autoplot(weighted)$scales$get_scales("linewidth")$breaks,
    "waiver"
  )
  clusters <- project_graph(map, edges, super_cluster(map, k = 3))
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger("graph units", ggplot2::autoplot(projection))
  vdiffr::expect_doppelganger("graph clusters", ggplot2::autoplot(clusters))
})
