# Topology preservation: connectivity, topographic function,
# trustworthiness and continuity, topographic product (#61).

#' Numbers of steps between the units by a breadth-first search
#' @noRd
steps_bfs <- function(adjacent) {
  n <- nrow(adjacent)
  steps <- matrix(Inf, n, n)
  for (i in seq_len(n)) {
    steps[i, i] <- 0
    frontier <- i
    depth <- 0
    while (length(frontier) > 0) {
      depth <- depth + 1
      reached <- which(colSums(adjacent[frontier, , drop = FALSE]) > 0 &
        is.infinite(steps[i, ]))
      steps[i, reached] <- depth
      frontier <- reached
    }
  }
  steps
}

#' Adjacency of the units at distance 1 (or sqrt(2), the diagonal units of
#' a rectangular grid) on a grid with the Euclidean distance
#' @noRd
grid_adjacency <- function(grid, diagonals = FALSE) {
  near <- abs(grid$dist - 1) < 1e-8
  if (diagonals && grid$topology == "rectangular") {
    near <- near | abs(grid$dist - sqrt(2)) < 1e-8
  }
  near
}

test_that("the steps between units are those of the graph of neighbours", {
  for (topology in c("rectangular", "hexagonal")) {
    for (dims in list(c(5, 4), c(7, 3), c(1, 6))) {
      grid <- som_grid(dims[1], dims[2], topology = topology)
      steps <- lattice_steps(grid)
      expect_equal(steps, steps_bfs(grid_adjacency(grid)))
      diagonal_steps <- lattice_steps(grid, diagonals = TRUE)
      expect_equal(diagonal_steps, steps_bfs(grid_adjacency(grid, TRUE)))
      if (topology == "rectangular") {
        dx <- abs(outer(grid$pts[, 1], grid$pts[, 1], "-"))
        dy <- abs(outer(grid$pts[, 2], grid$pts[, 2], "-"))
        expect_equal(steps, dx + dy, ignore_attr = TRUE)
        # with the diagonals, the maximum distance (#114)
        expect_equal(diagonal_steps, pmax(dx, dy), ignore_attr = TRUE)
      } else {
        expect_equal(diagonal_steps, steps)
      }
    }
  }
})

test_that("connectivity() counts the pairs of best matching units", {
  data <- reference_data()
  for (grid in reference_grids()) {
    map <- fit(som_model(grid, min_radius = 0.5), data$train,
      weights = data$weights
    )
    links <- connectivity(map)
    expect_s3_class(links, "som_connectivity")
    winners <- second_bmu(map$prototypes, data$train)
    cadj <- matrix(0, grid$size, grid$size)
    for (i in seq_len(nrow(winners))) {
      cadj[winners[i, 1], winners[i, 2]] <- cadj[winners[i, 1], winners[i, 2]] +
        data$weights[i]
    }
    expect_equal(links$cadj, cadj)
    expect_equal(links$conn, cadj + t(cadj))
    expect_equal(sum(links$edges$strength), sum(data$weights))
    steps <- lattice_steps(grid)
    expect_equal(links$edges$steps, steps[cbind(links$edges$unit, links$edges$other)])
    expect_identical(links$edges$violation, links$edges$steps > 1)
    expect_true(all(links$edges$unit < links$edges$other))
    expect_equal(links$units$strength, rowSums(links$conn))
    expect_equal(links$units$violation, rowSums(links$conn * (steps > 1)))
    expect_equal(
      links$violation,
      sum(links$edges$strength[links$edges$violation]) / sum(data$weights)
    )
    # on new data, with weights acting as replications
    expect_equal(
      connectivity(map, data$train, weights = data$weights)$conn,
      links$conn
    )
    expect_equal(
      connectivity(map, data$train[rep(seq_len(nrow(data$train)), data$weights), ])$conn,
      links$conn
    )
  }
  # a single unit has no connection
  single <- connectivity(fit(som_model(som_grid(1, 1)), data$train))
  expect_equal(single$conn, matrix(0, 1, 1))
  expect_identical(nrow(single$edges), 0L)
  expect_identical(single$violation, 0)
})

test_that("the topology measures agree on the three types of data", {
  withr::local_seed(61)
  d <- equivalence_data()
  map <- fit(som_model(d$grid, min_radius = 0.5), d$X)
  D <- as.matrix(d$D)
  for (data in list(d$D, d$K)) {
    other <- fit(som_model(d$grid, min_radius = 0.5), data)
    numeric <- map
    numeric$prototypes <- other$prototypes %*% d$X
    numeric$unit <- other$unit
    expect_equal(connectivity(other)$conn, connectivity(numeric, d$X)$conn)
    expect_equal(
      topographic_function(other),
      topographic_function(numeric, d$X)
    )
    expect_equal(trustworthiness(other), trustworthiness(numeric))
    expect_equal(topographic_product(other), topographic_product(numeric))
  }
})

#' Topographic function computed from its definition
#' @noRd
topographic_function_ref <- function(map, X, diagonals = FALSE) {
  conn <- connectivity(map, X)$conn
  grid <- map$model$grid
  steps <- steps_bfs(grid_adjacency(grid, diagonals))
  hops <- steps_bfs(conn > 0)
  n <- grid$size
  f_pos <- function(k) {
    mean(vapply(seq_len(n), function(i) {
      sum(hops[i, ] == 1 & steps[i, ] > k)
    }, double(1)))
  }
  f_neg <- function(k) {
    mean(vapply(seq_len(n), function(i) {
      sum(steps[i, ] == 1 & hops[i, ] > k)
    }, double(1)))
  }
  c(f_neg = f_neg, f_pos = f_pos)
}

test_that("topographic_function() follows its definition", {
  data <- reference_data()
  for (grid in reference_grids()) {
    map <- fit(som_model(grid), data$train)
    tf <- topographic_function(map)
    expect_s3_class(tf, c("som_topographic_function", "data.frame"))
    ref <- topographic_function_ref(map, data$train)
    for (k in tf$k[tf$k > 0]) {
      expect_equal(tf$value[tf$k == k], ref$f_pos(k))
    }
    for (k in tf$k[tf$k < 0]) {
      expect_equal(tf$value[tf$k == k], ref$f_neg(-k))
    }
    expect_equal(
      tf$value[tf$k == 0],
      tf$value[tf$k == 1] + tf$value[tf$k == -1]
    )
  }
})

test_that("the topology measures can count the diagonal units (#114)", {
  data <- reference_data()
  grids <- list(
    rect = som_grid(5, 4), maximum = som_grid(5, 4, distance = "maximum"),
    hex = som_grid(5, 4, topology = "hexagonal")
  )
  for (name in names(grids)) {
    grid <- grids[[name]]
    map <- fit(som_model(grid, min_radius = 0.5), data$train,
      weights = data$weights
    )
    # the neighbours of a grid with the Euclidean distance, whatever the
    # distance of the grid
    euclidean <- som_grid(5, 4, topology = grid$topology)
    violations <- double(2)
    for (diagonals in c(FALSE, TRUE)) {
      links <- connectivity(map, diagonals = diagonals)
      expect_identical(links$diagonals, diagonals)
      steps <- steps_bfs(grid_adjacency(euclidean, diagonals))
      expect_equal(
        links$edges$steps,
        steps[cbind(links$edges$unit, links$edges$other)]
      )
      # the violations of the connectivity are the topographic error
      expect_equal(
        links$violation,
        topographic_error(map, diagonals = diagonals)
      )
      violations[diagonals + 1] <- links$violation
      tf <- topographic_function(map, diagonals = diagonals)
      euclidean_map <- map
      euclidean_map$model$grid <- euclidean
      ref <- topographic_function_ref(euclidean_map, data$train, diagonals)
      for (k in tf$k[tf$k > 0]) {
        expect_equal(tf$value[tf$k == k], ref$f_pos(k))
      }
      for (k in tf$k[tf$k < 0]) {
        expect_equal(tf$value[tf$k == k], ref$f_neg(-k))
      }
    }
    if (name == "hex") {
      expect_equal(violations[2], violations[1])
    } else {
      expect_lt(violations[2], violations[1])
    }
    # the diagonal units are mentioned on a rectangular grid only
    expect_identical(
      any(grepl("diagonal", format(connectivity(map, diagonals = TRUE)))),
      name != "hex"
    )
  }
  # with the maximum distance, the diagonal units are those at distance 1
  pred <- predict(map <- fit(som_model(grids$maximum), data$train), data$train,
    second_unit = TRUE
  )
  expect_equal(
    topographic_error(map, diagonals = TRUE),
    mean(grids$maximum$dist[cbind(pred$.unit, pred$.second_unit)] > 1)
  )
  expect_error(connectivity(map, diagonals = NA), "TRUE.*FALSE")
  expect_error(topographic_function(map, diagonals = 1), "TRUE.*FALSE")
})

test_that("a map laid on its data has no topology violation", {
  grid <- som_grid(5, 4)
  prototypes <- unname(grid$pts)
  # observations at the units and between neighbouring units, which connect
  # every pair of neighbours, and near the centres of the squares, which
  # connect a corner to a neighbour, not to the opposite corner
  pairs <- which(grid_adjacency(grid) & upper.tri(grid$dist), arr.ind = TRUE)
  between <- (prototypes[pairs[, 1], ] + prototypes[pairs[, 2], ]) / 2
  shift <- 0.01 * (prototypes[pairs[, 1], ] - prototypes[pairs[, 2], ])
  diagonal <- which(abs(grid$dist - sqrt(2)) < 1e-8 & upper.tri(grid$dist),
    arr.ind = TRUE
  )
  centres <- (prototypes[diagonal[, 1], ] + prototypes[diagonal[, 2], ]) / 2
  towards <- 0.01 * (prototypes[diagonal[, 1], ] - centres)
  X <- rbind(prototypes, between + shift, centres + towards)
  map <- fit(som_model(grid, init = som_init_given(prototypes)), X)
  map$prototypes <- prototypes
  links <- connectivity(map, X)
  expect_identical(sum(links$edges$violation), 0L)
  expect_identical(nrow(links$edges), nrow(pairs))
  tf <- topographic_function(map, X)
  expect_true(all(tf$value == 0))
  # exchanging two distant prototypes folds the map
  folded <- map
  folded$prototypes[c(1, 20), ] <- prototypes[c(20, 1), ]
  tf <- topographic_function(folded, X)
  expect_gt(tf$value[tf$k == 3], 0)
})

#' Trustworthiness and continuity with ties broken at random
#' @noRd
trustworthiness_mc <- function(map, input, k, draws) {
  n <- nrow(input)
  output <- round(map$model$grid$dist, 8)[map$unit, map$unit]
  total <- matrix(0, length(k), 2)
  for (draw in seq_len(draws)) {
    for (i in seq_len(n)) {
      others <- seq_len(n)[-i]
      r_in <- rank(input[i, others], ties.method = "first")
      r_out <- rank(output[i, others], ties.method = "random")
      for (a in seq_along(k)) {
        total[a, 1] <- total[a, 1] + sum((r_in - k[a])[r_out <= k[a] & r_in > k[a]])
        total[a, 2] <- total[a, 2] + sum((r_out - k[a])[r_in <= k[a] & r_out > k[a]])
      }
    }
  }
  scale <- 2 / (n * k * (2 * n - 3 * k - 1))
  1 - scale * total / draws
}

test_that("trustworthiness() is the expectation over random ties", {
  data <- reference_data()
  map <- fit(som_model(som_grid(3, 2)), data$train)
  k <- c(1, 4, 10)
  tc <- trustworthiness(map, k)
  expect_s3_class(tc, c("som_trustworthiness", "data.frame"))
  expect_identical(tc$k, as.integer(k))
  withr::local_seed(7)
  mc <- trustworthiness_mc(map, as.matrix(dist(data$train)), k, 400)
  expect_equal(tc$trustworthiness, mc[, 1], tolerance = 2e-3)
  expect_equal(tc$continuity, mc[, 2], tolerance = 2e-3)
  # without ties on the map, the penalties are the plain ones
  withr::local_seed(8)
  r_in <- sample(30)
  out <- runif(30)
  r_out <- rank(out)
  for (size in c(1, 7, 14)) {
    expect_equal(
      neighbourhood_penalties(r_in, out, size),
      cbind(
        sum((r_in - size)[r_out <= size & r_in > size]),
        sum((r_out - size)[r_in <= size & r_out > size])
      )
    )
  }
  default <- trustworthiness(map)
  expect_identical(default$k, seq_len(20L))
  expect_true(all(default$trustworthiness <= 1 & default$continuity <= 1))
})

test_that("trustworthiness() measures the prototypes on request (#109)", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  units <- trustworthiness(map, 1:5, level = "prototypes")
  expect_identical(attr(units, "level"), "prototypes")
  expect_identical(attr(trustworthiness(map, 1:5), "level"), "observations")
  # the prototypes are the observations of a map with one per unit
  points <- map
  points$data <- map$prototypes
  points$unit <- seq_len(map$model$grid$size)
  expected <- trustworthiness(points, 1:5)
  attr(expected, "level") <- "prototypes"
  expect_equal(units, expected)
  # without the data
  lean <- fit(som_model(reference_grids()$hex), data$train, keep_data = FALSE)
  expect_equal(trustworthiness(lean, 1:5, level = "prototypes"), units)
  expect_identical(trustworthiness(map, level = "prototypes")$k, 1:5)
})

#' Topographic product computed from its definition
#' @noRd
topographic_product_ref <- function(map) {
  dv <- as.matrix(prototype_distances(map))
  da <- round(map$model$grid$dist, 8)
  n <- nrow(da)
  total <- 0
  for (j in seq_len(n)) {
    others <- setdiff(seq_len(n), j)
    na <- others[order(da[j, others], dv[j, others])]
    nv <- others[order(dv[j, others], da[j, others])]
    for (k in seq_along(others)) {
      p3 <- prod(
        dv[j, na[1:k]] / dv[j, nv[1:k]] * da[j, na[1:k]] / da[j, nv[1:k]]
      )^(1 / (2 * k))
      total <- total + log(p3)
    }
  }
  total / (n * (n - 1))
}

test_that("topographic_product() follows its definition", {
  data <- reference_data()
  for (grid in reference_grids()) {
    map <- fit(som_model(grid), data$train)
    expect_equal(topographic_product(map), topographic_product_ref(map))
  }
  # a chain of equally spaced prototypes on a line preserves the order
  chain <- fit(som_model(som_grid(6, 1)), data$train)
  chain$prototypes <- outer(1:6, rep(1, ncol(data$train)))
  expect_equal(topographic_product(chain), 0)
  # a single unit
  expect_identical(
    topographic_product(fit(som_model(som_grid(1, 1)), data$train)),
    0
  )
  # equal prototypes
  chain$prototypes[2, ] <- chain$prototypes[1, ]
  expect_warning(
    expect_identical(topographic_product(chain), NA_real_),
    class = "yasomi_warning_equal_prototypes"
  )
})

test_that("the topology measures check their arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  lean <- fit(model, data$train, keep_data = FALSE)
  map <- fit(model, data$train)
  expect_snapshot(connectivity(lean), error = TRUE)
  expect_snapshot(connectivity(map, weights = 1:2), error = TRUE)
  expect_snapshot(topographic_function(map, data$test, weights = 1), error = TRUE)
  expect_snapshot(trustworthiness(lean), error = TRUE)
  expect_snapshot(trustworthiness(map, k = 0), error = TRUE)
  expect_snapshot(trustworthiness(map, k = 100), error = TRUE)
  expect_snapshot(trustworthiness(map, k = 1.5), error = TRUE)
  tiny <- fit(som_model(som_grid(2, 1)), data$train[1:2, ])
  expect_snapshot(trustworthiness(tiny), error = TRUE)
  expect_snapshot(topographic_product(list()), error = TRUE)
})

test_that("connectivity objects are printed", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  expect_snapshot(connectivity(map))
})

test_that("fortify() gives the data of the topology displays", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  links <- connectivity(map)
  edges <- ggplot2::fortify(links)
  pts <- map$model$grid$pts
  expect_equal(edges[names(links$edges)], links$edges)
  expect_equal(edges$x, unname(pts[edges$unit, 1]))
  expect_equal(edges$yend, unname(pts[edges$other, 2]))
  tf <- topographic_function(map)
  expect_equal(ggplot2::fortify(tf), as.data.frame(unclass(tf)))
  tc <- trustworthiness(map, 1:5)
  shown <- ggplot2::fortify(tc)
  expect_identical(levels(shown$measure), c("trustworthiness", "continuity"))
  expect_equal(shown$value, c(tc$trustworthiness, tc$continuity))
  expect_snapshot(ggplot2::autoplot(links, colour = "red"), error = TRUE)
})

test_that("the topology displays are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  vdiffr::expect_doppelganger("connectivity", ggplot2::autoplot(connectivity(map)))
  vdiffr::expect_doppelganger(
    "topographic function",
    ggplot2::autoplot(topographic_function(map))
  )
  vdiffr::expect_doppelganger(
    "trustworthiness",
    ggplot2::autoplot(trustworthiness(map, 1:10))
  )
})
