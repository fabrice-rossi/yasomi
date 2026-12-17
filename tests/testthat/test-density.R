## The smoothed data histograms, P-matrices and U*-matrices (#23), compared
## with naive versions computed observation by observation.

density_data <- function() {
  X <- scale(iris[1:4])
  rownames(X) <- NULL
  X
}

density_map <- function(data = density_data(), ...) {
  fit(som_model(som_grid(6, 5, topology = "hexagonal")), data, ...)
}

## the squared distances between the observations and the prototypes, one
## observation at a time
naive_distances <- function(X, prototypes) {
  t(apply(X, 1, function(x) {
    apply(prototypes, 1, function(p) sum((x - p)^2, na.rm = TRUE))
  }))
}

## the votes of each observation for its closest units (order() keeps the
## first of tied units)
naive_smoothed_hits <- function(distances, smoothing, weights) {
  hits <- numeric(ncol(distances))
  for (i in seq_len(nrow(distances))) {
    closest <- order(distances[i, ])[seq_len(smoothing)]
    votes <- (smoothing:1) / sum(seq_len(smoothing))
    hits[closest] <- hits[closest] + weights[i] * votes
  }
  hits
}

## the smallest distance r whose pairs at distance at most r weigh 18% of
## the pairs
naive_pareto <- function(X, weights) {
  d <- as.matrix(dist(X))
  pairs <- upper.tri(d)
  distances <- d[pairs]
  pair_weights <- outer(weights, weights)[pairs]
  for (r in sort(unique(distances))) {
    if (sum(pair_weights[distances <= r]) >= 0.18 * sum(pair_weights)) {
      break
    }
  }
  if (r == 0) min(distances[distances > 0]) else r
}

test_that("smoothed_hits() spreads the votes of the observations", {
  X <- density_data()
  weights <- rep(c(0, 1, 2.5), length.out = nrow(X))
  map <- density_map(X, weights = weights)
  distances <- naive_distances(X, map$prototypes)
  grid <- map$model$grid
  for (smoothing in c(1, 3, 8, 30)) {
    hits <- smoothed_hits(map, smoothing = smoothing)
    expect_identical(names(hits), c("unit", "x", "y", "hits"))
    expect_equal(hits$unit, seq_len(30))
    expect_equal(cbind(hits$x, hits$y), grid$pts, ignore_attr = TRUE)
    expect_equal(
      hits$hits, naive_smoothed_hits(distances, smoothing, weights)
    )
    expect_equal(sum(hits$hits), sum(weights))
  }
  ## one vote: the hit map
  expect_equal(
    smoothed_hits(map, smoothing = 1)$hits,
    weighted_counts(map$unit, weights, 30)
  )
  ## the ties are broken in favour of the first unit
  tied <- fit(som_model(som_grid(3, 1)), X)
  tied$prototypes[] <- 0
  expect_equal(smoothed_hits(tied, smoothing = 2)$hits, c(100, 50, 0))
})

test_that("the densities are those of every type of map", {
  X <- density_data()
  radius <- attr(p_matrix(density_map(X)), "radius")
  ## the prototypes of a relational map are combinations of the
  ## observations, whose distances to the observations are Euclidean
  relational <- density_map(dist(X))
  distances <- naive_distances(X, relational$prototypes %*% X)
  expect_equal(
    smoothed_hits(relational)$hits,
    naive_smoothed_hits(distances, 3, rep(1, nrow(X)))
  )
  density <- p_matrix(relational)
  expect_identical(attr(density, "radius"), radius)
  expect_equal(density$density, colSums(sqrt(distances) <= radius),
    ignore_attr = TRUE
  )
  ## a linear kernel
  kernel <- density_map(as_kernel_matrix(tcrossprod(X)))
  distances <- naive_distances(X, kernel$prototypes %*% X)
  expect_equal(
    smoothed_hits(kernel, smoothing = 5)$hits,
    naive_smoothed_hits(distances, 5, rep(1, nrow(X)))
  )
  density <- p_matrix(kernel)
  expect_equal(attr(density, "radius"), radius, tolerance = 1e-7)
  expect_equal(
    density$density, colSums(sqrt(distances) <= attr(density, "radius")),
    ignore_attr = TRUE
  )
  ## the votes of the rows and the columns of a contingency table
  table <- margin.table(HairEyeColor, c(1, 2))
  korresp <- fit(som_model(som_grid(3, 2)), table)
  hits <- smoothed_hits(korresp, smoothing = 2)$hits
  expect_equal(
    hits,
    naive_smoothed_hits(
      korresp_distances(korresp), 2, korresp$weights
    )
  )
  expect_snapshot(
    {
      p_matrix(korresp)
      u_star_matrix(korresp)
    },
    error = TRUE
  )
})

test_that("p_matrix() counts the observations around the prototypes", {
  X <- density_data()
  weights <- rep(c(0, 1, 2.5), length.out = nrow(X))
  map <- density_map(X, weights = weights)
  distances <- sqrt(naive_distances(X, map$prototypes))
  density <- p_matrix(map)
  radius <- naive_pareto(X, weights)
  expect_identical(attr(density, "radius"), radius)
  expect_identical(names(density), c("unit", "x", "y", "density"))
  expect_equal(density$density, colSums(weights * (distances <= radius)))
  ## the 18th percentile of the distances without weights
  plain <- density_map(X)
  expect_identical(
    attr(p_matrix(plain), "radius"),
    unname(stats::quantile(dist(X), 0.18, type = 1))
  )
  ## a given radius
  density <- p_matrix(map, radius = 1.5)
  expect_identical(attr(density, "radius"), 1.5)
  expect_equal(density$density, colSums(weights * (distances <= 1.5)))
  expect_equal(p_matrix(map, radius = 100)$density, rep(sum(weights), 30))
  ## the smallest positive distance when the percentile is 0
  repeated <- X[rep(1:3, c(40, 1, 1)), ]
  expect_identical(
    attr(p_matrix(density_map(repeated)), "radius"),
    min(dist(X[1:3, ]))
  )
  expect_identical(pareto_radius(c(0, 0), c(1, 1)), 0)
  expect_identical(pareto_radius(numeric(), numeric()), 0)
})

test_that("the default radius is computed on a sample of large data", {
  X <- density_data()
  weights <- rep(c(0, 1, 2.5), length.out = nrow(X))
  map <- density_map(X, weights = weights)
  kept <- which(weights > 0)
  sample <- kept[round(seq(1, length(kept), length.out = 20))]
  expect_identical(
    default_radius(map, rlang::current_env(), max_observations = 20),
    naive_pareto(X[sample, ], weights[sample])
  )
  ## relational and kernel data
  relational <- density_map(dist(X), weights = weights)
  expect_identical(
    default_radius(relational, rlang::current_env(), max_observations = 20),
    naive_pareto(X[sample, ], weights[sample])
  )
  kernel <- density_map(as_kernel_matrix(tcrossprod(X)), weights = weights)
  expect_equal(
    default_radius(kernel, rlang::current_env(), max_observations = 20),
    naive_pareto(X[sample, ], weights[sample])
  )
})

test_that("the missing values are skipped", {
  X <- density_data()
  X[c(3, 50, 120), c(1, 4, 2)] <- NA
  map <- density_map(X)
  d <- cross_distances(X, X)
  expected <- unname(stats::quantile(d[upper.tri(d)], 0.18, type = 1))
  density <- p_matrix(map)
  expect_identical(attr(density, "radius"), expected)
  distances <- sqrt(naive_distances(X, map$prototypes))
  expect_equal(density$density, colSums(distances <= expected))
  expect_equal(
    smoothed_hits(map)$hits,
    naive_smoothed_hits(distances^2, 3, rep(1, nrow(X)))
  )
})

test_that("u_star_matrix() corrects the u-matrix by the density", {
  X <- density_data()
  map <- density_map(X)
  u <- u_matrix(map)$distance
  density <- p_matrix(map, radius = 1)$density
  star <- u_star_matrix(map, radius = 1)
  expect_identical(names(star), c("unit", "x", "y", "distance"))
  expect_identical(attr(star, "radius"), 1)
  expected <- u * ((density - mean(density)) /
    (mean(density) - max(density)) + 1)
  expect_equal(star$distance, expected)
  ## 0 at the largest density, larger than the u-matrix below the mean
  expect_equal(star$distance[density == max(density)], 0)
  low <- density < mean(density)
  expect_true(all(star$distance[low] > u[low]))
  expect_equal(
    attr(u_star_matrix(map), "radius"), attr(p_matrix(map), "radius")
  )
  ## a constant density leaves the u-matrix
  expect_equal(u_star_matrix(map, radius = 100)$distance, u)
})

test_that("the densities check their arguments", {
  X <- density_data()
  map <- density_map(X)
  hidden <- density_map(X, keep_data = FALSE)
  relational <- density_map(dist(X), keep_data = FALSE)
  ## a relational map needs its data for the default radius only
  expect_equal(
    p_matrix(relational, radius = 1)$density,
    colSums(sqrt(pmax(observation_distances(relational, what = ""), 0)) <= 1),
    ignore_attr = TRUE
  )
  expect_snapshot(
    {
      smoothed_hits(X)
      smoothed_hits(map, smoothing = 0)
      smoothed_hits(map, smoothing = 31)
      smoothed_hits(hidden)
      p_matrix(map, radius = -1)
      p_matrix(map, radius = "1")
      p_matrix(hidden, radius = 1)
      p_matrix(relational)
      u_star_matrix(hidden)
    },
    error = TRUE
  )
})

test_that("autoplot() displays the densities on the grid", {
  skip_if_not_installed("ggplot2")
  map <- density_map()
  grid <- map$model$grid
  cells <- grid_cells(grid)
  expected <- list(
    smoothed_hits = smoothed_hits(map, smoothing = 4)$hits,
    p_matrix = p_matrix(map, radius = 1.2)$density,
    u_star_matrix = u_star_matrix(map, radius = 1.2)$distance
  )
  columns <- c(
    smoothed_hits = "hits", p_matrix = "density", u_star_matrix = "distance"
  )
  for (type in names(expected)) {
    data <- ggplot2::fortify(map,
      type = type, smoothing = 4, radius = 1.2
    ) |>
      suppressWarnings()
    expect_identical(names(data), c(names(cells), columns[[type]]))
    expect_equal(data[names(cells)], cells)
    expect_equal(data[[columns[[type]]]], expected[[type]][cells$unit])
    expect_s3_class(ggplot2::autoplot(map, type = type), "ggplot")
  }
  ## the displays of the super-clusters
  clusters <- super_cluster(map, k = 3)
  expect_equal(
    ggplot2::fortify(clusters, type = "smoothed_hits", smoothing = 4),
    ggplot2::fortify(map, type = "smoothed_hits", smoothing = 4)
  )
  expect_snapshot(
    {
      plot <- ggplot2::autoplot(map, type = "p_matrix", smoothing = 2)
      ggplot2::autoplot(
        fit(som_model(som_grid(3, 2)), margin.table(HairEyeColor, c(1, 2))),
        type = "u_star_matrix"
      )
    },
    error = TRUE
  )
})

test_that("the displays of the densities are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  map <- density_map()
  clusters <- super_cluster(map, k = 3)
  vdiffr::expect_doppelganger(
    "smoothed hits",
    ggplot2::autoplot(map, type = "smoothed_hits")
  )
  vdiffr::expect_doppelganger(
    "p-matrix",
    ggplot2::autoplot(map, type = "p_matrix")
  )
  vdiffr::expect_doppelganger(
    "u-star-matrix borders",
    ggplot2::autoplot(clusters, type = "u_star_matrix")
  )
})

test_that("som_plotly() and som_girafe() display the densities", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  grid <- map$model$grid
  size <- grid$size
  values <- smoothed_hits(map)$hits
  figure <- plotly_built(som_plotly(map, type = "smoothed_hits"))
  expect_length(figure$layout$shapes, size)
  expect_identical(
    vapply(figure$layout$shapes, `[[`, "", "fillcolor"),
    viridis_ref(values)
  )
  hover <- figure$data[[1]]
  expect_equal(cbind(unlist(hover$x), unlist(hover$y)), grid$pts,
    ignore_attr = TRUE
  )
  expect_equal(unlist(hover$marker$color), values)
  expect_identical(hover$marker$colorbar$title$text, "smoothed hits")
  expect_match(
    unlist(hover$hovertext)[4],
    paste0("<br>smoothed hits: ", signif(values[4], 3), "$")
  )
  density <- p_matrix(map)$density
  figure <- plotly_built(som_plotly(map, type = "p_matrix"))
  expect_equal(unlist(figure$data[[1]]$marker$color), density)
  expect_identical(figure$data[[1]]$marker$colorbar$title$text, "density")
  ## with the borders of the super-clusters
  clusters <- super_cluster(map, k = 3)
  figure <- plotly_built(som_plotly(clusters, type = "u_star_matrix", k = 3))
  expect_equal(
    unlist(figure$data[[1]]$marker$color), u_star_matrix(map)$distance
  )
  ## the tooltips of ggiraph
  plot <- som_girafe(map, type = "p_matrix", tooltip = "value", ggplot = TRUE)
  tips <- unit_tips(map, tip_options("value"), "tooltip")
  layer <- ggplot2::layer_data(plot, length(plot$layers))
  first <- !duplicated(layer$data_id)
  tooltips <- character(size)
  tooltips[as.integer(layer$data_id[first])] <- layer$tooltip[first]
  expect_identical(
    tooltips,
    tip_text(tips, seq_len(size), fill_value(density, "density"))
  )
})
