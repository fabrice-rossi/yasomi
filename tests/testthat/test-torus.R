## naive wrapped differences of the coordinates of a rectangular grid
torus_differences <- function(grid) {
  n <- grid$size
  dx <- dy <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      d <- abs(grid$pts[i, ] - grid$pts[j, ])
      dx[i, j] <- min(d[1], grid$xdim - d[1])
      dy[i, j] <- min(d[2], grid$ydim - d[2])
    }
  }
  list(x = dx, y = dy)
}

## naive shortest paths (Floyd-Warshall)
naive_paths <- function(lengths) {
  n <- nrow(lengths)
  for (k in 1:n) {
    for (i in 1:n) {
      for (j in 1:n) {
        through <- lengths[i, k] + lengths[k, j]
        shorter <- is.na(lengths[i, j]) || through < lengths[i, j]
        if (!is.na(through) && shorter) {
          lengths[i, j] <- through
        }
      }
    }
  }
  lengths
}

torus_data <- function() {
  withr::with_seed(1, matrix(rnorm(400), 80, 5) %*% diag(c(4, 3, 2, 1.5, 1)))
}

test_that("som_grid() wraps the distances of a rectangular torus (#85)", {
  for (distance in c("euclidean", "manhattan", "maximum", "letremy")) {
    grid <- som_grid(5, 4, distance = distance, toroidal = TRUE)
    d <- torus_differences(grid)
    naive <- switch(distance,
      euclidean = sqrt(d$x^2 + d$y^2),
      manhattan = d$x + d$y,
      maximum = pmax(d$x, d$y),
      letremy = ifelse(d$x + d$y == 1, 0.5, pmax(d$x, d$y))
    )
    expect_equal(grid$dist, naive, ignore_attr = TRUE)
    expect_identical(dimnames(grid$dist), dimnames(som_grid(5, 4)$dist))
    expect_true(grid$toroidal)
  }
  # the diameters of the continuous torus
  diameters <- vapply(
    c("euclidean", "manhattan", "maximum", "letremy"),
    function(distance) {
      som_grid(5, 4, distance = distance, toroidal = TRUE)$diam
    },
    numeric(1)
  )
  expect_equal(unname(diameters), c(sqrt(41) / 2, 4.5, 2.5, 2.5))
  expect_false(som_grid(5, 4)$toroidal)
  # every unit has four neighbours, eight with the maximum distance
  expect_true(all(rowSums(som_grid(5, 4, toroidal = TRUE)$dist == 1) == 4))
  maximum <- som_grid(5, 4, distance = "maximum", toroidal = TRUE)
  expect_true(all(rowSums(maximum$dist == 1) == 8))
})

test_that("every unit of a torus sees the same grid (#85)", {
  grids <- list(
    som_grid(5, 4, toroidal = TRUE),
    som_grid(5, 4, topology = "hexagonal", toroidal = TRUE),
    som_grid(6, 4,
      topology = "hexagonal", distance = "manhattan", toroidal = TRUE
    ),
    som_grid(3, 6, topology = "hexagonal", toroidal = TRUE)
  )
  for (grid in grids) {
    profiles <- t(apply(round(grid$dist, 8), 1, sort))
    expect_true(all(profiles == profiles[rep(1, grid$size), ]))
    expect_equal(grid$dist, t(grid$dist))
  }
  hexagonal <- grids[[2]]
  expect_true(all(rowSums(abs(hexagonal$dist - 1) < 1e-8) == 6))
  expect_equal(hexagonal$diam, max(hexagonal$dist))
  # the Manhattan distances count the steps between neighbours
  steps <- grids[[3]]
  euclidean <- som_grid(6, 4, topology = "hexagonal", toroidal = TRUE)
  adjacency <- ifelse(abs(euclidean$dist - 1) < 1e-8, 1, NA)
  diag(adjacency) <- 0
  expect_equal(steps$dist, naive_paths(adjacency), ignore_attr = TRUE)
  expect_equal(steps$diam, max(steps$dist))
})

test_that("a torus with a single row or column is a ring (#85)", {
  for (topology in c("rectangular", "hexagonal")) {
    for (dims in list(c(7, 1), c(1, 6))) {
      grid <- som_grid(dims[1], dims[2], topology = topology, toroidal = TRUE)
      n <- grid$size
      along <- abs(outer(1:n, 1:n, "-"))
      expect_equal(
        round(grid$dist, 8), pmin(along, n - along),
        ignore_attr = TRUE
      )
      expect_identical(nrow(neighbour_pairs(grid)), as.integer(n))
    }
  }
  expect_equal(
    som_grid(1, 1, toroidal = TRUE)$dist, matrix(0),
    ignore_attr = TRUE
  )
})

test_that("som_grid() checks the dimensions of a torus (#85)", {
  expect_snapshot(error = TRUE, {
    som_grid(2, 5, toroidal = TRUE)
    som_grid(5, 2, toroidal = TRUE)
    som_grid(5, 5, topology = "hexagonal", toroidal = TRUE)
    som_grid(5, 2, topology = "hexagonal", toroidal = TRUE)
    som_grid(1, 2, toroidal = TRUE)
    som_grid(5, 4, toroidal = NA)
  })
  expect_s3_class(som_grid(3, 3, toroidal = TRUE), "som_grid")
  expect_s3_class(
    som_grid(3, 4, topology = "hexagonal", toroidal = TRUE), "som_grid"
  )
  # a single column is laid out as a single row
  expect_identical(
    som_grid(1, 5, topology = "hexagonal", toroidal = TRUE)$dist,
    som_grid(5, 1, topology = "hexagonal", toroidal = TRUE)$dist
  )
})

test_that("the torus is described (#85)", {
  expect_snapshot({
    som_grid(5, 4, toroidal = TRUE)
    som_grid(6, 4,
      topology = "hexagonal", distance = "manhattan", toroidal = TRUE
    )
  })
  expect_identical(
    tune_label(som_grid(5, 4, toroidal = TRUE)), "5 x 4 rectangular torus"
  )
  # grids made before the torus have no toroidal component
  old <- som_grid(5, 4)
  old$toroidal <- NULL
  expect_identical(nrow(neighbour_pairs(old)), 31L)
  expect_match(format(old), "rectangular grid of 5 x 4", all = FALSE)
})

test_that("the neighbours of a torus wrap around (#85)", {
  rect <- som_grid(5, 4, toroidal = TRUE)
  pairs <- neighbour_pairs(rect)
  expect_identical(nrow(pairs), 40L)
  expect_true(all(pairs[, 1] < pairs[, 2]))
  expect_equal(rect$dist[pairs], rep(1, 40))
  # the copies across the wrap are those whose units are far on the sheet
  sheet <- som_grid(5, 4)$dist[pairs]
  shift <- attr(pairs, "shift")
  expect_identical(rowSums(abs(shift)) > 0, sheet > 1)
  expect_equal(
    sqrt(rowSums((rect$pts[pairs[, 2], ] + shift - rect$pts[pairs[, 1], ])^2)),
    rep(1, 40)
  )
  expect_identical(nrow(neighbour_pairs(rect, diagonals = TRUE)), 80L)
  hex <- som_grid(5, 4, topology = "hexagonal", toroidal = TRUE)
  expect_identical(nrow(neighbour_pairs(hex)), 60L)
  # a sheet has no translations
  expect_true(all(attr(neighbour_pairs(som_grid(5, 4)), "shift") == 0))
  # the lattice steps on a torus are the wrapped Manhattan distances
  d <- torus_differences(rect)
  expect_equal(lattice_steps(rect), d$x + d$y, ignore_attr = TRUE)
})

test_that("the shortest paths between prototypes wrap around (#85)", {
  X <- torus_data()
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(5, 4, topology = topology, toroidal = TRUE)
    map <- fit(som_model(grid), X)
    pd <- prototype_distances(map)
    full <- as.matrix(pd)
    near <- abs(grid$dist - 1) < 1e-8
    if (topology == "rectangular") {
      near <- near | abs(grid$dist - sqrt(2)) < 1e-8
    }
    lengths <- ifelse(near, full, NA)
    diag(lengths) <- 0
    expect_equal(
      as.matrix(pd, path = TRUE), naive_paths(lengths),
      ignore_attr = TRUE
    )
  }
})

test_that("the training uses the distances of the torus (#85)", {
  X <- torus_data()
  grid <- som_grid(5, 4, toroidal = TRUE)
  model <- som_model(grid, algorithm = som_batch("stepwise"))
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the neighbours across the wrap are adjacent for the topographic error
  pred <- predict(map, X, second_unit = TRUE)
  separated <- grid$dist[cbind(pred$.unit, pred$.second_unit)] > 1 + 1e-8
  expect_equal(topographic_error(map), mean(separated))
  # the three types of data give the same map
  hex <- som_model(som_grid(6, 4, topology = "hexagonal", toroidal = TRUE))
  numeric <- fit(hex, X)
  relational <- fit(hex, dist(X))
  kernel <- fit(hex, as_kernel_matrix(tcrossprod(X)))
  expect_identical(relational$unit, numeric$unit)
  expect_identical(kernel$unit, numeric$unit)
  # contiguous super-clusters may cross the wrap
  clusters <- super_cluster(numeric, k = 3, contiguous = TRUE)
  adjacency <- neighbour_matrix(hex$grid)
  for (group in unique(clusters$cluster)) {
    units <- which(clusters$cluster == group)
    reached <- units[1]
    repeat {
      linked <- colSums(adjacency[reached, units, drop = FALSE]) > 0
      more <- union(reached, units[linked])
      if (length(more) == length(reached)) break
      reached <- more
    }
    expect_setequal(reached, units)
  }
})

test_that("the PCA initialisation lays a torus on a flat torus (#85)", {
  X <- torus_data()
  pca <- prcomp(X)
  rotation <- orient_axes(pca$rotation, pca$x)
  ## the standard deviations of the initialisation divide by n
  sdev <- pca$sdev * sqrt((nrow(X) - 1) / nrow(X))
  scores <- function(prototypes) {
    sweep(prototypes, 2, pca$center) %*% rotation
  }
  ## the points of the unit circle at the angles of the units
  angles <- function(s, axes) {
    unname(cbind(
      s[, axes[1]] / sdev[axes[1]], s[, axes[2]] / sdev[axes[2]]
    ) / 2)
  }
  circle <- function(angle) cbind(cos(angle), sin(angle))
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(6, 4, topology = topology, toroidal = TRUE)
    s <- scores(initial_prototypes(som_init_pca(), X, grid))
    expect_equal(s[, 5], rep(0, 24))
    # the positions along the rows on the first ellipse, along the columns
    # (from the top) on the second one
    height <- if (topology == "rectangular") 1 else sqrt(3) / 2
    along_rows <- 2 * pi * (grid$pts[, 1] - 1) / 6
    along_columns <- 2 * pi * (max(grid$pts[, 2]) - grid$pts[, 2]) /
      (4 * height)
    expect_equal(angles(s, 1:2), circle(along_rows))
    expect_equal(angles(s, 3:4), circle(along_columns))
  }
  # the longest side on the first ellipse
  tall <- scores(initial_prototypes(
    som_init_pca(), X, som_grid(4, 6, toroidal = TRUE)
  ))
  expect_equal(angles(tall, 1:2), circle(rep(2 * pi * (0:5) / 6, each = 4)))
  expect_equal(angles(tall, 3:4), circle(rep(2 * pi * (0:3) / 4, 6)))
  # a ring on the first ellipse
  ring <- scores(initial_prototypes(
    som_init_pca(), X, som_grid(1, 8, toroidal = TRUE)
  ))
  expect_equal(angles(ring, 1:2), circle(2 * pi * (0:7) / 8))
  expect_equal(ring[, 3:5], matrix(0, 8, 3), ignore_attr = TRUE)
  # without enough principal axes, the layout of the sheet
  flat <- X[, 1:3]
  expect_identical(
    initial_prototypes(som_init_pca(), flat, som_grid(5, 4, toroidal = TRUE)),
    initial_prototypes(som_init_pca(), flat, som_grid(5, 4))
  )
  expect_identical(
    initial_prototypes(som_init_pca(), X, som_grid(1, 1, toroidal = TRUE)),
    initial_prototypes(som_init_pca(), X, som_grid(1, 1))
  )
})

test_that("the displays draw the wrap at the edges of the map (#85)", {
  X <- torus_data()
  grid <- som_grid(5, 4, toroidal = TRUE)
  map <- fit(som_model(grid), X)
  edges <- grid_edges(grid)
  expect_identical(nrow(edges), 40L)
  sheet <- som_grid(5, 4)$dist[cbind(edges$from, edges$to)]
  expect_identical(edges$wrap, sheet > 1)
  expect_false(any(grid_edges(som_grid(5, 4))$wrap))
  # a border across the wrap is drawn on both edges of the map
  groups <- rep(1:2, c(10, 10))
  borders <- grid_borders(grid, groups)
  expect_identical(nrow(borders), 15L)
  expect_equal(sort(unique(borders$y)), c(0.5, 2.5, 4.5))
  expect_identical(sum(borders$y == 2.5), 5L)
  hex <- som_grid(6, 4, topology = "hexagonal", toroidal = TRUE)
  groups <- withr::with_seed(2, sample(1:3, 24, replace = TRUE))
  borders <- grid_borders(hex, groups)
  pairs <- neighbour_pairs(hex)
  different <- groups[pairs[, 1]] != groups[pairs[, 2]]
  wrap <- rowSums(abs(attr(pairs, "shift"))) > 0
  expect_identical(nrow(borders), sum(different) + sum(different & wrap))
  cells <- grid_cells(hex)
  vertex <- function(unit, x, y) {
    cell <- cells[cells$unit == unit, ]
    any(abs(cell$x - x) < 1e-8 & abs(cell$y - y) < 1e-8)
  }
  for (i in seq_len(nrow(borders))) {
    sides <- vapply(c(borders$from[i], borders$to[i]), function(unit) {
      vertex(unit, borders$x[i], borders$y[i]) &&
        vertex(unit, borders$xend[i], borders$yend[i])
    }, logical(1))
    expect_true(any(sides))
  }
  # the full u-matrix has the middles across the wrap on both edges
  full <- u_matrix(map, form = "full")
  expect_identical(nrow(full), as.integer(9 * 11))
  expect_false(anyNA(full$distance))
  surface <- distance_surface(map, form = "full")
  expect_false(anyNA(surface$distance))
  # the same middles at both ends of each row and on the top and bottom
  # edges of a hexagonal torus
  hexagonal <- fit(
    som_model(som_grid(6, 4, topology = "hexagonal", toroidal = TRUE)), X
  )
  full <- u_matrix(hexagonal, form = "full")
  for (row in split(full, round(full$y, 6))) {
    expect_equal(
      row$distance[which.min(row$x)], row$distance[which.max(row$x)]
    )
  }
  edge <- function(y) {
    values <- full[abs(full$y - y) < 1e-8, c("x", "distance")]
    values[order(values$x), ]
  }
  expect_equal(edge(max(full$y)), edge(min(full$y)), ignore_attr = TRUE)
  # the interpolated surface continues across the edges of the map, up to
  # the local interpolation
  periodic <- distance_surface(map, outer = TRUE)
  column <- function(x) periodic$distance[abs(periodic$x - x) < 1e-8]
  row <- function(y) periodic$distance[abs(periodic$y - y) < 1e-8]
  expect_lt(max(abs(column(0.5) - column(5.5))), 0.05)
  expect_lt(max(abs(row(0.5) - row(4.5))), 0.05)
  expect_false(anyNA(distance_surface(hexagonal, form = "full")$distance))
  # the polygons have a vertex towards every neighbour
  pd <- prototype_distances(map)
  polygons <- distance_polygons(pd)
  distances <- as.matrix(pd)[neighbour_pairs(grid)]
  relative <- (as.matrix(pd)[1, 5] - min(distances)) / diff(range(distances))
  # the left neighbour of the first unit is the last unit of its row
  left <- polygons[polygons$cell == 1, ][3, ]
  expect_equal(1 - left$x, 0.5 * (1 - 0.9 * relative))
})

test_that("the segments across the wrap stop at the edge of the map (#85)", {
  grid <- som_grid(5, 4, toroidal = TRUE)
  # the first row at the top: units 1, 2 and 5 at the height 4, unit 19 at 1
  segments <- wrapped_segments(grid, c(1, 1, 2), c(2, 5, 19))
  expect_identical(segments$pair, c(1L, 2L, 2L, 3L, 3L))
  expect_equal(segments$xend, c(2, 0.5, 5.5, 3, 3))
  expect_equal(segments$yend, c(4, 4, 4, 4.5, 0.5))
  # a crossing of a single edge keeps the length of the segment
  lengths <- sqrt(
    (segments$xend - segments$x)^2 + (segments$yend - segments$y)^2
  )
  expect_equal(sum(lengths[segments$pair == 3]), grid$dist[2, 19])
  box <- torus_box(som_grid(6, 4, topology = "hexagonal", toroidal = TRUE))
  expect_equal(box$x, c(0.75, 6.75))
  expect_equal(diff(box$y), 2 * sqrt(3))
  expect_equal(torus_box(som_grid(6, 1, toroidal = TRUE))$y, c(0.5, 1.5))
  # a sheet draws the segments as they are
  sheet <- wrapped_segments(som_grid(5, 4), c(1, 1), c(5, 20))
  expect_equal(sheet$xend, c(5, 5))
})

test_that("the displays of a torus are stable (#85)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  X <- torus_data()
  hexagonal <- som_grid(6, 4, topology = "hexagonal", toroidal = TRUE)
  map <- fit(som_model(hexagonal), X)
  rectangular <- fit(som_model(som_grid(6, 4, toroidal = TRUE)), X)
  vdiffr::expect_doppelganger(
    "torus-connectivity", ggplot2::autoplot(connectivity(rectangular))
  )
  vdiffr::expect_doppelganger(
    "torus-super-clusters", ggplot2::autoplot(super_cluster(map, k = 3))
  )
  vdiffr::expect_doppelganger(
    "torus-u-matrix-full",
    ggplot2::autoplot(rectangular, type = "u_matrix", form = "full")
  )
  vdiffr::expect_doppelganger(
    "torus-u-matrix-polygon",
    ggplot2::autoplot(map, type = "u_matrix", form = "polygon")
  )
})

test_that("the graphs projected on a torus cross its edges (#85)", {
  X <- torus_data()
  map <- fit(som_model(som_grid(5, 4, toroidal = TRUE)), X)
  edges <- cbind(1:79, 2:80)
  projection <- project_graph(map, edges)
  segments <- graph_segments(projection)
  # the edges shorter on the torus than on the sheet cross its edges
  vertices <- projection$vertices
  from <- vertices$unit[match(projection$edges$from, vertices$group)]
  to <- vertices$unit[match(projection$edges$to, vertices$group)]
  crossing <- map$model$grid$dist[cbind(from, to)] <
    som_grid(5, 4)$dist[cbind(from, to)] - 1e-8
  expect_true(any(crossing))
  expect_identical(nrow(segments), nrow(projection$edges) + sum(crossing))
  expect_identical(
    unique(segments[c("from", "to", "weight")]),
    projection$edges[c("from", "to", "weight")],
    ignore_attr = TRUE
  )
  box <- torus_box(map$model$grid)
  inside <- function(values, range) {
    all(values >= range[1] - 1e-8 & values <= range[2] + 1e-8)
  }
  expect_true(inside(segments$xend, box$x))
  expect_true(inside(segments$yend, box$y))
  # a sheet keeps its edges
  sheet <- project_graph(fit(som_model(som_grid(5, 4)), X), edges)
  expect_identical(graph_segments(sheet), sheet$edges)
  none <- wrapped_segments(map$model$grid, integer(), integer())
  expect_identical(nrow(none), 0L)
  skip_if_not_installed("ggplot2")
  expect_identical(ggplot2::fortify(projection), segments)
})
