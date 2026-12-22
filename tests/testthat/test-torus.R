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
    grid <- som_grid(5, 4, distance = distance, wrap = "both")
    d <- torus_differences(grid)
    naive <- switch(distance,
      euclidean = sqrt(d$x^2 + d$y^2),
      manhattan = d$x + d$y,
      maximum = pmax(d$x, d$y),
      letremy = ifelse(d$x + d$y == 1, 0.5, pmax(d$x, d$y))
    )
    expect_equal(grid$dist, naive, ignore_attr = TRUE)
    expect_identical(dimnames(grid$dist), dimnames(som_grid(5, 4)$dist))
    expect_identical(grid$wrap, "both")
  }
  # the diameters of the continuous torus
  diameters <- vapply(
    c("euclidean", "manhattan", "maximum", "letremy"),
    function(distance) {
      som_grid(5, 4, distance = distance, wrap = "both")$diam
    },
    numeric(1)
  )
  expect_equal(unname(diameters), c(sqrt(41) / 2, 4.5, 2.5, 2.5))
  expect_identical(som_grid(5, 4)$wrap, "none")
  # every unit has four neighbours, eight with the maximum distance
  expect_true(all(rowSums(som_grid(5, 4, wrap = "both")$dist == 1) == 4))
  maximum <- som_grid(5, 4, distance = "maximum", wrap = "both")
  expect_true(all(rowSums(maximum$dist == 1) == 8))
})

test_that("every unit of a torus sees the same grid (#85)", {
  grids <- list(
    som_grid(5, 4, wrap = "both"),
    som_grid(5, 4, topology = "hexagonal", wrap = "both"),
    som_grid(6, 4,
      topology = "hexagonal", distance = "manhattan", wrap = "both"
    ),
    som_grid(3, 6, topology = "hexagonal", wrap = "both")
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
  euclidean <- som_grid(6, 4, topology = "hexagonal", wrap = "both")
  adjacency <- ifelse(abs(euclidean$dist - 1) < 1e-8, 1, NA)
  diag(adjacency) <- 0
  expect_equal(steps$dist, naive_paths(adjacency), ignore_attr = TRUE)
  expect_equal(steps$diam, max(steps$dist))
})

test_that("a torus with a single row or column is a ring (#85)", {
  for (topology in c("rectangular", "hexagonal")) {
    for (dims in list(c(7, 1), c(1, 6))) {
      grid <- som_grid(dims[1], dims[2], topology = topology, wrap = "both")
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
    som_grid(1, 1, wrap = "both")$dist, matrix(0),
    ignore_attr = TRUE
  )
})

test_that("som_grid() checks the dimensions of a torus (#85)", {
  expect_snapshot(error = TRUE, {
    som_grid(2, 5, wrap = "both")
    som_grid(5, 2, wrap = "both")
    som_grid(5, 5, topology = "hexagonal", wrap = "both")
    som_grid(5, 2, topology = "hexagonal", wrap = "both")
    som_grid(1, 2, wrap = "both")
    som_grid(5, 4, wrap = "round")
  })
  expect_s3_class(som_grid(3, 3, wrap = "both"), "som_grid")
  expect_s3_class(
    som_grid(3, 4, topology = "hexagonal", wrap = "both"), "som_grid"
  )
  # a single column is laid out as a single row
  expect_identical(
    som_grid(1, 5, topology = "hexagonal", wrap = "both")$dist,
    som_grid(5, 1, topology = "hexagonal", wrap = "both")$dist
  )
})

test_that("the torus is described (#85)", {
  expect_snapshot({
    som_grid(5, 4, wrap = "both")
    som_grid(6, 4,
      topology = "hexagonal", distance = "manhattan", wrap = "both"
    )
  })
  expect_identical(
    tune_label(som_grid(5, 4, wrap = "both")), "5 x 4 rectangular torus"
  )
  # grids made before the tori have no wrap component
  old <- som_grid(5, 4)
  old$wrap <- NULL
  expect_identical(nrow(neighbour_pairs(old)), 31L)
  expect_match(format(old), "rectangular grid of 5 x 4", all = FALSE)
})

test_that("the neighbours of a torus wrap around (#85)", {
  rect <- som_grid(5, 4, wrap = "both")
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
  hex <- som_grid(5, 4, topology = "hexagonal", wrap = "both")
  expect_identical(nrow(neighbour_pairs(hex)), 60L)
  # a sheet has no translations
  expect_true(all(attr(neighbour_pairs(som_grid(5, 4)), "shift") == 0))
  # the lattice steps on a torus are the wrapped Manhattan distances, the
  # wrapped maximum distances with the diagonals (#114)
  d <- torus_differences(rect)
  expect_equal(lattice_steps(rect), d$x + d$y, ignore_attr = TRUE)
  expect_equal(lattice_steps(rect, diagonals = TRUE), pmax(d$x, d$y),
    ignore_attr = TRUE
  )
})

test_that("the neighbours are those at distance 1 of the copies (#162)", {
  # all the pairs of units at distance 1 (or sqrt(2)) of the copies of the
  # other unit, from dense matrices (the former neighbour_pairs())
  dense_pairs <- function(grid, diagonals) {
    shifts <- grid_shifts(grid)
    lengths <- 1
    if (diagonals && grid$topology == "rectangular") {
      lengths <- c(1, sqrt(2))
    }
    found <- lapply(seq_len(nrow(shifts)), function(k) {
      dx <- outer(grid$pts[, 1], grid$pts[, 1] + shifts[k, 1], "-")
      dy <- outer(grid$pts[, 2], grid$pts[, 2] + shifts[k, 2], "-")
      distances <- sqrt(dx^2 + dy^2)
      near <- Reduce(`|`, lapply(lengths, function(l) {
        abs(distances - l) < 1e-8
      }))
      pairs <- which(near & upper.tri(distances), arr.ind = TRUE)
      cbind(pairs, shifts[rep(k, nrow(pairs)), , drop = FALSE])
    })
    found <- do.call(rbind, found)
    found <- found[order(found[, 1], found[, 2]), , drop = FALSE]
    pairs <- matrix(as.integer(found[, 1:2]), ncol = 2)
    attr(pairs, "shift") <- unname(found[, 3:4, drop = FALSE])
    pairs
  }
  dims <- list(
    c(1, 1), c(1, 5), c(5, 1), c(2, 2), c(3, 2), c(2, 4), c(3, 4), c(6, 4),
    c(7, 6)
  )
  for (topology in c("rectangular", "hexagonal")) {
    for (wrap in c("none", "horizontal", "vertical", "both")) {
      for (d in dims) {
        grid <- tryCatch(
          som_grid(d[1], d[2], topology = topology, wrap = wrap),
          yasomi_error_unsupported = function(e) NULL
        )
        if (is.null(grid)) next
        for (diagonals in c(FALSE, TRUE)) {
          expect_identical(
            neighbour_pairs(grid, diagonals), dense_pairs(grid, diagonals)
          )
        }
      }
    }
  }
})

test_that("the shortest paths between prototypes wrap around (#85)", {
  X <- torus_data()
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(5, 4, topology = topology, wrap = "both")
    map <- fit(som_model(grid), X)
    pd <- prototype_distances(map)
    full <- as.matrix(pd)
    for (diagonals in c(FALSE, TRUE)) {
      near <- abs(grid$dist - 1) < 1e-8
      if (diagonals && topology == "rectangular") {
        near <- near | abs(grid$dist - sqrt(2)) < 1e-8
      }
      lengths <- ifelse(near, full, NA)
      diag(lengths) <- 0
      expect_equal(
        as.matrix(pd, path = TRUE, diagonals = diagonals),
        naive_paths(lengths),
        ignore_attr = TRUE
      )
    }
  }
})

test_that("the training uses the distances of the torus (#85)", {
  X <- torus_data()
  grid <- som_grid(5, 4, wrap = "both")
  model <- som_model(grid, algorithm = som_batch("stepwise"))
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the neighbours across the wrap are adjacent for the topographic error
  pred <- predict(map, X, second_unit = TRUE)
  separated <- grid$dist[cbind(pred$.unit, pred$.second_unit)] > 1 + 1e-8
  expect_equal(topographic_error(map), mean(separated))
  # the three types of data give the same map
  hex <- som_model(som_grid(6, 4, topology = "hexagonal", wrap = "both"))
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
    grid <- som_grid(6, 4, topology = topology, wrap = "both")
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
    som_init_pca(), X, som_grid(4, 6, wrap = "both")
  ))
  expect_equal(angles(tall, 1:2), circle(rep(2 * pi * (0:5) / 6, each = 4)))
  expect_equal(angles(tall, 3:4), circle(rep(2 * pi * (0:3) / 4, 6)))
  # a ring on the first ellipse
  ring <- scores(initial_prototypes(
    som_init_pca(), X, som_grid(1, 8, wrap = "both")
  ))
  expect_equal(angles(ring, 1:2), circle(2 * pi * (0:7) / 8))
  expect_equal(ring[, 3:5], matrix(0, 8, 3), ignore_attr = TRUE)
  # without enough principal axes, the layout of the sheet
  flat <- X[, 1:3]
  expect_identical(
    initial_prototypes(som_init_pca(), flat, som_grid(5, 4, wrap = "both")),
    initial_prototypes(som_init_pca(), flat, som_grid(5, 4))
  )
  expect_identical(
    initial_prototypes(som_init_pca(), X, som_grid(1, 1, wrap = "both")),
    initial_prototypes(som_init_pca(), X, som_grid(1, 1))
  )
})

test_that("the displays draw the wrap at the edges of the map (#85)", {
  X <- torus_data()
  grid <- som_grid(5, 4, wrap = "both")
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
  hex <- som_grid(6, 4, topology = "hexagonal", wrap = "both")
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
  surface <- distance_surface(map)
  expect_false(anyNA(surface$distance))
  # the same middles at both ends of each row and on the top and bottom
  # edges of a hexagonal torus
  hexagonal <- fit(
    som_model(som_grid(6, 4, topology = "hexagonal", wrap = "both")), X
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
  expect_false(anyNA(distance_surface(hexagonal)$distance))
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
  grid <- som_grid(5, 4, wrap = "both")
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
  box <- wrap_box(som_grid(6, 4, topology = "hexagonal", wrap = "both"))
  expect_equal(box$x, c(0.75, 6.75))
  expect_equal(diff(box$y), 2 * sqrt(3))
  expect_equal(wrap_box(som_grid(6, 1, wrap = "both"))$y, c(-Inf, Inf))
  # a sheet draws the segments as they are
  sheet <- wrapped_segments(som_grid(5, 4), c(1, 1), c(5, 20))
  expect_equal(sheet$xend, c(5, 5))
})

test_that("the displays of a torus are stable (#85)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  X <- torus_data()
  hexagonal <- som_grid(6, 4, topology = "hexagonal", wrap = "both")
  map <- fit(som_model(hexagonal), X)
  rectangular <- fit(som_model(som_grid(6, 4, wrap = "both")), X)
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
  vdiffr::expect_doppelganger(
    "torus-shifted-super-clusters",
    ggplot2::autoplot(super_cluster(with_shift(map, c(2, 1)), k = 3))
  )
})

test_that("with_shift() moves the units around a torus (#162)", {
  rect <- som_grid(6, 4, wrap = "both")
  shifted <- with_shift(rect, c(2, 1))
  # unit k is in column (k - 1) %% 6 and row (k - 1) %/% 6 from the top
  column <- (0:23) %% 6
  row <- (0:23) %/% 6
  expect_equal(
    unname(shifted$pts),
    cbind((column + 2) %% 6 + 1, 4 - (row - 1) %% 4)
  )
  expect_identical(shifted$shift, c(2, 1))
  # the map is unchanged: the distances, the neighbours
  expect_identical(shifted$dist, rect$dist)
  expect_identical(
    unclass(neighbour_pairs(shifted))[, 1:2],
    unclass(neighbour_pairs(rect))[, 1:2]
  )
  # the shift is given from the layout of som_grid(), around the grid
  expect_identical(with_shift(rect, c(0, 0)), rect)
  expect_identical(with_shift(shifted, c(0, 0)), rect)
  expect_identical(with_shift(shifted, c(-4, 5)), shifted)
  expect_identical(with_shift(with_shift(rect, c(1, 3)), c(2, 1)), shifted)
  # a hexagonal grid: a translation of the torus, half a column further to
  # the right for an odd number of rows
  hex <- som_grid(6, 4, topology = "hexagonal", wrap = "both")
  periods <- c(6, 4 * sqrt(3) / 2)
  for (by in list(c(1, 0), c(0, 1), c(5, 3), c(2, 2))) {
    moved <- with_shift(hex, by)$pts - hex$pts
    expected <- c(by[1] + (by[2] %% 2) / 2, by[2] * sqrt(3) / 2)
    gap <- sweep(moved, 2, expected)
    gap <- gap - sweep(round(sweep(gap, 2, periods, "/")), 2, periods, "*")
    expect_lt(max(abs(gap)), 1e-12)
  }
  # a fitted map: only the positions of its units change
  map <- fit(som_model(hex), torus_data())
  moved <- with_shift(map, c(3, 1))
  expect_identical(moved$model$grid, with_shift(hex, c(3, 1)))
  moved$model$grid <- hex
  expect_identical(moved, map)
  # the u-matrix of each unit is the same
  um <- u_matrix(map)
  shifted_um <- u_matrix(with_shift(map, c(3, 1)))
  expect_equal(
    shifted_um$distance[order(shifted_um$unit)], um$distance[order(um$unit)]
  )
  # cylinders and rings along the direction in which they wrap
  ring <- with_shift(som_grid(5, 1, wrap = "horizontal"), c(2, 0))
  expect_equal(unname(ring$pts[, 1]), c(3, 4, 5, 1, 2))
  down <- with_shift(som_grid(3, 5, wrap = "vertical"), c(0, 2))
  expect_equal(unname(down$pts[1, ]), c(1, 2))
  expect_match(format(shifted), "shifted by 2 columns and 1 row", all = FALSE)
  expect_match(format(ring), "shifted by 2 columns,", all = FALSE)
  expect_match(
    format(with_shift(rect, c(1, 3))), "shifted by 1 column and 3 rows",
    all = FALSE
  )
  expect_match(format(down), "shifted by 2 rows", all = FALSE)
})

test_that("with_shift() cuts the drawing along the ridges (#162)", {
  map <- fit(som_model(som_grid(8, 6, wrap = "both")), torus_data())
  # prototypes whose first coordinate follows the columns, the second one
  # the rows: the largest steps between columns 3 and 4, rows 2 and 3
  column <- (0:47) %% 8
  row <- (0:47) %/% 8
  map$prototypes <- cbind(
    c(0, 0, 0, 1, 1, 1, 1, 0.5)[column + 1],
    c(0, 0, 3, 3, 3, 1)[row + 1]
  )
  shifted <- with_shift(map)
  expect_identical(shifted$model$grid$shift, c(5, 2))
  # the column right of the ridge at the left edge, the row below the ridge
  # at the top
  expect_equal(unname(shifted$model$grid$pts[20, ]), c(1, 6))
  # the mean distances between the neighbouring units across the edges of
  # the drawing, for every shift: the rows of the largest mean, then the
  # columns of the largest mean with these rows
  check_ridges <- function(map) {
    grid <- map$model$grid
    pd <- as.matrix(prototype_distances(map))
    scores <- expand.grid(columns = seq_len(grid$xdim) - 1, rows = 0)
    if (wrap_directions(grid)[["vertical"]]) {
      # the even numbers of rows of a hexagonal cylinder only
      step <- if (even_row_shifts(grid)) 2 else 1
      columns <- if (wrap_directions(grid)[["horizontal"]]) {
        seq_len(grid$xdim) - 1
      } else {
        0
      }
      scores <- expand.grid(
        columns = columns, rows = seq(0, grid$ydim - 1, by = step)
      )
    }
    edges <- t(apply(scores, 1, function(by) {
      pairs <- neighbour_pairs(with_shift(grid, by))
      shift <- attr(pairs, "shift")
      distances <- pd[unclass(pairs)[, 1:2]]
      c(mean(distances[shift[, 1] != 0]), mean(distances[shift[, 2] != 0]))
    }))
    chosen <- with_shift(map)$model$grid$shift %||% c(0, 0)
    if (wrap_directions(grid)[["vertical"]]) {
      expect_equal(
        edges[scores$rows == chosen[2], 2][1], max(edges[, 2], na.rm = TRUE)
      )
    }
    with_rows <- scores$rows == chosen[2]
    expect_equal(
      edges[with_rows & scores$columns == chosen[1], 1],
      max(edges[with_rows, 1])
    )
  }
  check_ridges(map)
  X <- torus_data()
  check_ridges(fit(som_model(som_grid(8, 6, "hexagonal", wrap = "both")), X))
  check_ridges(
    fit(som_model(som_grid(7, 4, "hexagonal", wrap = "horizontal")), X)
  )
  check_ridges(fit(som_model(som_grid(6, 1, wrap = "horizontal")), X))
  # a hexagonal cylinder that wraps vertically, by an even number of rows
  vertical <- fit(som_model(som_grid(4, 8, "hexagonal", wrap = "vertical")), X)
  check_ridges(vertical)
  expect_identical(with_shift(vertical)$model$grid$shift[2] %% 2, 0)
  # its highest ridge, after row 2 (from 0), would shift it by 3 rows: the
  # next one, after row 5, shifts it by 6
  vertical$prototypes[] <- 0
  vertical$prototypes[, 1] <- rep(c(0, 0, 0, 4, 4, 4, 1, 1), each = 4)
  expect_identical(with_shift(vertical)$model$grid$shift, c(0, 6))
  # any type of map
  relational <- fit(som_model(som_grid(8, 6, wrap = "both")), dist(X))
  expect_length(with_shift(relational)$model$grid$shift, 2)
})

test_that("with_shift() checks its arguments (#162)", {
  torus <- som_grid(6, 4, wrap = "both")
  expect_snapshot(error = TRUE, {
    with_shift(som_grid(6, 4), c(1, 0))
    with_shift(som_sphere(2), c(1, 0))
    with_shift(torus)
    with_shift(torus, 1)
    with_shift(torus, c(1.5, 0))
    with_shift(torus, c(NA, 0))
    with_shift(som_grid(6, 4, wrap = "horizontal"), c(1, 1))
    with_shift(som_grid(6, 4, wrap = "vertical"), c(1, 0))
    with_shift(som_grid(6, 4, "hexagonal", wrap = "vertical"), c(0, 3))
    with_shift(iris)
  })
})

test_that("the graphs projected on a torus cross its edges (#85)", {
  X <- torus_data()
  map <- fit(som_model(som_grid(5, 4, wrap = "both")), X)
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
  box <- wrap_box(map$model$grid)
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

## naive differences of the coordinates of a rectangular grid, wrapped in
## the directions in which it wraps
wrapped_differences <- function(grid, horizontal, vertical) {
  dx <- abs(outer(grid$pts[, 1], grid$pts[, 1], "-"))
  dy <- abs(outer(grid$pts[, 2], grid$pts[, 2], "-"))
  if (horizontal) {
    dx <- pmin(dx, grid$xdim - dx)
  }
  if (vertical) {
    dy <- pmin(dy, grid$ydim - dy)
  }
  list(x = dx, y = dy)
}

test_that("som_grid() wraps the distances of a cylinder", {
  for (wrap in c("horizontal", "vertical")) {
    for (distance in c("euclidean", "manhattan", "maximum", "letremy")) {
      grid <- som_grid(5, 4, distance = distance, wrap = wrap)
      d <- wrapped_differences(
        grid, wrap == "horizontal", wrap == "vertical"
      )
      naive <- switch(distance,
        euclidean = sqrt(d$x^2 + d$y^2),
        manhattan = d$x + d$y,
        maximum = pmax(d$x, d$y),
        letremy = ifelse(d$x + d$y == 1, 0.5, pmax(d$x, d$y))
      )
      expect_equal(grid$dist, naive, ignore_attr = TRUE)
      expect_identical(grid$wrap, wrap)
    }
  }
  # the diameters of the continuous cylinders: the side that wraps halved
  diameter <- function(distance, wrap) {
    som_grid(5, 4, distance = distance, wrap = wrap)$diam
  }
  expect_equal(diameter("euclidean", "horizontal"), sqrt(2.5^2 + 4^2))
  expect_equal(diameter("euclidean", "vertical"), sqrt(5^2 + 2^2))
  expect_equal(diameter("manhattan", "horizontal"), 6.5)
  expect_equal(diameter("maximum", "vertical"), 5)
  expect_equal(diameter("letremy", "horizontal"), 4)
  # the units of a row of a horizontal cylinder see the same grid, the
  # units of the first and last rows have fewer neighbours
  grid <- som_grid(5, 4, wrap = "horizontal")
  profiles <- t(apply(round(grid$dist, 8), 1, sort))
  for (row in split(seq_len(20), rep(1:4, each = 5))) {
    expect_true(all(profiles[row, ] == profiles[rep(row[1], 5), ]))
  }
  expect_identical(
    unname(rowSums(abs(grid$dist - 1) < 1e-8)), rep(c(3, 4, 4, 3), each = 5)
  )
  expect_identical(nrow(neighbour_pairs(grid)), 35L)
  expect_identical(
    nrow(neighbour_pairs(som_grid(5, 4, wrap = "vertical"))), 36L
  )
})

test_that("hexagonal cylinders wrap their rows or their columns", {
  across <- som_grid(6, 3, topology = "hexagonal", wrap = "horizontal")
  neighbours <- rowSums(abs(across$dist - 1) < 1e-8)
  expect_identical(unname(neighbours), rep(c(4, 6, 4), each = 6))
  expect_identical(nrow(neighbour_pairs(across)), 42L)
  expect_equal(across$diam, max(across$dist))
  down <- som_grid(5, 4, topology = "hexagonal", wrap = "vertical")
  neighbours <- rowSums(abs(down$dist - 1) < 1e-8)
  # the first and last units of each row lose the neighbours beyond the
  # left and right edges
  expect_true(all(neighbours[c(1, 5, 6, 10)] < 6))
  expect_true(all(neighbours[c(2:4, 7:9)] == 6))
  expect_equal(down$dist, t(down$dist))
  # the Manhattan distances count the steps between neighbours
  steps <- som_grid(5, 4,
    topology = "hexagonal", distance = "manhattan", wrap = "vertical"
  )
  adjacency <- ifelse(abs(down$dist - 1) < 1e-8, 1, NA)
  diag(adjacency) <- 0
  expect_equal(steps$dist, naive_paths(adjacency), ignore_attr = TRUE)
})

test_that("a side of a single unit does not wrap", {
  expect_identical(som_grid(6, 1, wrap = "both")$wrap, "horizontal")
  expect_identical(som_grid(6, 1, wrap = "vertical")$wrap, "none")
  expect_identical(som_grid(6, 1, wrap = "vertical")$dist, som_grid(6, 1)$dist)
  # a single column is laid out as a row, with its wrap
  column <- som_grid(1, 6, wrap = "vertical")
  expect_identical(column$wrap, "horizontal")
  expect_identical(column$dist, som_grid(6, 1, wrap = "horizontal")$dist)
  expect_identical(som_grid(1, 6, wrap = "horizontal")$wrap, "none")
  expect_identical(som_grid(1, 1, wrap = "both")$wrap, "none")
  # a ring is a cylinder of a single row: the height is not halved
  expect_equal(som_grid(6, 1, wrap = "horizontal")$diam, sqrt(3^2 + 1))
})

test_that("som_grid() checks the dimensions of a cylinder", {
  expect_snapshot(error = TRUE, {
    som_grid(2, 5, wrap = "horizontal")
    som_grid(5, 2, wrap = "vertical")
    som_grid(5, 5, topology = "hexagonal", wrap = "vertical")
    som_grid(1, 2, wrap = "vertical")
  })
  expect_s3_class(som_grid(2, 5, wrap = "vertical"), "som_grid")
  expect_s3_class(som_grid(5, 2, wrap = "horizontal"), "som_grid")
  expect_s3_class(
    som_grid(3, 5, topology = "hexagonal", wrap = "horizontal"), "som_grid"
  )
})

test_that("the cylinders and the rings are described", {
  expect_snapshot({
    som_grid(5, 4, wrap = "horizontal")
    som_grid(5, 4, topology = "hexagonal", wrap = "vertical")
    som_grid(6, 1, wrap = "both")
  })
  expect_identical(
    tune_label(som_grid(5, 4, wrap = "vertical")),
    "5 x 4 rectangular cylinder (wrapped vertically)"
  )
  expect_identical(
    tune_label(som_grid(6, 1, wrap = "horizontal")), "6 x 1 rectangular ring"
  )
})

test_that("a horizontal cylinder is a transposed vertical one", {
  X <- torus_data()
  across <- som_grid(8, 4, wrap = "horizontal")
  down <- som_grid(4, 8, wrap = "vertical")
  ## the unit in column x and at height y of the horizontal cylinder is in
  ## column y and in row x (from the top) of the vertical one
  matching <- (across$pts[, 1] - 1) * 4 + across$pts[, 2]
  expect_equal(down$dist[matching, matching], across$dist, ignore_attr = TRUE)
  map_across <- fit(som_model(across), X)
  map_down <- fit(som_model(down), X)
  expect_equal(map_down$prototypes[matching, ], map_across$prototypes)
  expect_equal(matching[map_across$unit], map_down$unit)
})

test_that("the PCA initialisation lays a cylinder on an elliptic cylinder", {
  ## data with the given standard deviations along their axes
  axes_data <- function(sds) {
    withr::with_seed(5, matrix(rnorm(400), 80, 5) %*% diag(sds))
  }
  ## the scores of the initial prototypes on the principal axes, divided by
  ## twice the standard deviations of the axes
  scores <- function(X, grid) {
    pca <- prcomp(X)
    rotation <- orient_axes(pca$rotation, pca$x)
    sdev <- pca$sdev * sqrt((nrow(X) - 1) / nrow(X))
    prototypes <- initial_prototypes(som_init_pca(), X, grid)
    s <- sweep(prototypes, 2, pca$center) %*% rotation
    unname(sweep(s, 2, 2 * sdev, "/"))
  }
  circle <- function(angle) cbind(cos(angle), sin(angle))
  # the first two axes have the closest standard deviations: the ellipse
  # in their plane, the segment along the third axis
  X <- axes_data(c(4, 3.8, 2, 1, 0.5))
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(6, 4, topology = topology, wrap = "horizontal")
    s <- scores(X, grid)
    # the rows around the ellipse, from the bottom row (-1) to the top
    # one (1) along the segment
    expect_equal(s[, 1:2], circle(2 * pi * (grid$pts[, 1] - 1) / 6))
    expect_equal(s[, 3], rep(c(1, 1 / 3, -1 / 3, -1), each = 6))
    expect_equal(s[, 4:5], matrix(0, 24, 2))
  }
  # a vertical cylinder, from the top row, with its columns from the left
  # (-1) to the right (1); the proportions of the grid do not matter
  s <- scores(X, som_grid(4, 6, wrap = "vertical"))
  expect_equal(s[, 1:2], circle(rep(2 * pi * (0:5) / 6, each = 4)))
  expect_equal(s[, 3], rep(c(-1, -1 / 3, 1 / 3, 1), 6))
  s <- scores(X, som_grid(4, 6, wrap = "horizontal"))
  expect_equal(s[, 1:2], circle(rep(2 * pi * (0:3) / 4, 6)))
  expect_equal(s[, 3], rep(seq(1, -1, length.out = 6), each = 4))
  # the second and third axes have the closest standard deviations: the
  # segment along the first axis, the ellipse in the plane of the next two
  s <- scores(
    axes_data(c(4, 2, 1.8, 1, 0.5)), som_grid(6, 4, wrap = "horizontal")
  )
  expect_equal(s[, 1], rep(c(1, 1 / 3, -1 / 3, -1), each = 6))
  expect_equal(s[, 2:3], circle(rep(2 * pi * (0:5) / 6, 4)))
  # without three principal axes, the layout of the sheet
  flat <- X[, 1:2]
  expect_identical(
    initial_prototypes(
      som_init_pca(), flat, som_grid(5, 4, wrap = "horizontal")
    ),
    initial_prototypes(som_init_pca(), flat, som_grid(5, 4))
  )
})

test_that("the displays of a cylinder wrap along one direction only", {
  X <- torus_data()
  grid <- som_grid(5, 4, wrap = "horizontal")
  map <- fit(som_model(grid), X)
  edges <- grid_edges(grid)
  expect_identical(nrow(edges), 35L)
  expect_identical(sum(edges$wrap), 4L)
  box <- wrap_box(grid)
  expect_equal(box$x, c(0.5, 5.5))
  expect_equal(box$y, c(-Inf, Inf))
  # a segment across the left and right edges stops at them, at its height
  segments <- wrapped_segments(grid, c(1, 6), c(5, 10))
  expect_equal(segments$xend, c(0.5, 5.5, 0.5, 5.5))
  expect_equal(segments$yend, c(4, 4, 3, 3))
  # borders on the left and right edges only
  borders <- grid_borders(grid, rep(1:2, each = 10))
  expect_identical(nrow(borders), 5L)
  borders <- grid_borders(grid, rep(c(1, 1, 2, 2, 2), 4))
  expect_identical(nrow(borders), 12L)
  expect_equal(sort(unique(borders$x)), c(0.5, 2.5, 5.5))
  # the full u-matrix has the middles across the wrap on the left and
  # right edges only
  full <- u_matrix(map, form = "full")
  expect_identical(nrow(full), as.integer(11 * 7))
  expect_equal(range(full$y), c(1, 4))
  for (row in split(full, round(full$y, 6))) {
    expect_equal(
      row$distance[which.min(row$x)], row$distance[which.max(row$x)]
    )
  }
  # the interpolated surface continues across the left and right edges
  periodic <- distance_surface(map, outer = TRUE)
  column <- function(x) periodic$distance[abs(periodic$x - x) < 1e-8]
  expect_lt(max(abs(column(0.5) - column(5.5))), 0.05)
  # a vertical hexagonal cylinder
  hexagonal <- fit(
    som_model(som_grid(5, 4, topology = "hexagonal", wrap = "vertical")), X
  )
  full <- u_matrix(hexagonal, form = "full")
  edge <- function(y) {
    values <- full[abs(full$y - y) < 1e-8, c("x", "distance")]
    values[order(values$x), ]
  }
  expect_equal(edge(max(full$y)), edge(min(full$y)), ignore_attr = TRUE)
  expect_false(anyNA(distance_surface(hexagonal)$distance))
})

test_that("the training uses the distances of the cylinder", {
  X <- torus_data()
  model <- som_model(
    som_grid(5, 4, wrap = "vertical"),
    algorithm = som_batch("stepwise")
  )
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the three types of data give the same map
  hex <- som_model(som_grid(6, 3, topology = "hexagonal", wrap = "horizontal"))
  numeric <- fit(hex, X)
  expect_identical(fit(hex, dist(X))$unit, numeric$unit)
  expect_identical(
    fit(hex, as_kernel_matrix(tcrossprod(X)))$unit, numeric$unit
  )
  # the shortest paths between prototypes wrap around the cylinder
  pd <- prototype_distances(numeric)
  near <- abs(hex$grid$dist - 1) < 1e-8
  lengths <- ifelse(near, as.matrix(pd), NA)
  diag(lengths) <- 0
  expect_equal(
    as.matrix(pd, path = TRUE), naive_paths(lengths),
    ignore_attr = TRUE
  )
})

test_that("the displays of a cylinder are stable", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  X <- torus_data()
  across <- fit(
    som_model(som_grid(6, 4, topology = "hexagonal", wrap = "horizontal")), X
  )
  down <- fit(som_model(som_grid(6, 4, wrap = "vertical")), X)
  vdiffr::expect_doppelganger(
    "cylinder-super-clusters",
    ggplot2::autoplot(super_cluster(across, k = 3, contiguous = TRUE))
  )
  vdiffr::expect_doppelganger(
    "cylinder-u-matrix-full",
    ggplot2::autoplot(down, type = "u_matrix", form = "full")
  )
})

## a map of points around a circle and along a line, on a torus or a
## cylinder
tube_map <- function(grid) {
  t <- withr::with_seed(3, runif(120, 0, 2 * pi))
  X <- cbind(cos(t), sin(t), withr::with_seed(4, rnorm(120)))
  rownames(X) <- paste0("point ", seq_len(nrow(X)))
  withr::with_seed(5, fit(som_model(grid), X, keep_data = TRUE))
}

test_that("the landscape of a cylinder or a torus is a tube (#92)", {
  expect_true(is_tube(som_grid(6, 4, wrap = "both")))
  expect_true(is_tube(som_grid(6, 4, "hexagonal", wrap = "vertical")))
  expect_false(is_tube(som_grid(6, 4)))
  expect_false(is_tube(som_grid(6, 1, wrap = "horizontal")))
  expect_false(is_tube(som_sphere(2)))
  ## a torus: the longer period around the central circle, the tube at
  ## most half its radius
  grid <- som_grid(10, 4, wrap = "both")
  centre <- c(mean(range(grid$pts[, 1])), mean(range(grid$pts[, 2])))
  shape <- tube_shape(grid)
  expect_equal(shape$thickness, 4 / (2 * pi))
  placed <- shape$place(grid$pts)
  radius <- 10 / (2 * pi)
  axis <- sqrt(rowSums(placed$points[, 1:2]^2))
  expect_equal((axis - radius)^2 + placed$points[, 3]^2,
    rep(shape$thickness^2, grid$size),
    ignore_attr = TRUE
  )
  expect_equal(rowSums(placed$normals^2), rep(1, grid$size))
  ## the normal goes from the central circle to the point
  circle <- radius * placed$points[, 1:2] / axis
  expect_equal(
    (placed$points - cbind(circle, 0)) / shape$thickness, placed$normals
  )
  ## periodic, the centre of the layout towards the viewer (the negative
  ## second axis), on the outer equator
  expect_equal(shape$place(sweep(grid$pts, 2, c(10, -4), "+")), placed)
  expect_equal(
    shape$place(matrix(centre, 1))$points,
    cbind(0, -(radius + shape$thickness), 0)
  )
  ## a taller torus goes around along its columns; a square one keeps a hole
  expect_equal(
    tube_shape(som_grid(4, 10, wrap = "both"))$thickness,
    4 / (2 * pi)
  )
  expect_equal(
    tube_shape(som_grid(8, 5, wrap = "both"))$thickness,
    8 / (4 * pi)
  )
  ## cylinders: without distortion, around a vertical axis when the left
  ## and right edges are glued, a horizontal one otherwise
  grid <- som_grid(8, 5, wrap = "horizontal")
  shape <- tube_shape(grid)
  placed <- shape$place(grid$pts)
  expect_equal(sqrt(rowSums(placed$points[, 1:2]^2)),
    rep(8 / (2 * pi), grid$size),
    ignore_attr = TRUE
  )
  expect_equal(placed$points[, 3], grid$pts[, 2] - 3, ignore_attr = TRUE)
  grid <- som_grid(5, 8, "hexagonal", wrap = "vertical")
  shape <- tube_shape(grid)
  placed <- shape$place(grid$pts)
  expect_equal(shape$thickness, 8 * sqrt(3) / 2 / (2 * pi))
  expect_equal(sqrt(rowSums(placed$points[, 2:3]^2)),
    rep(shape$thickness, grid$size),
    ignore_attr = TRUE
  )
  expect_equal(placed$points[, 1], grid$pts[, 1] - mean(range(grid$pts[, 1])),
    ignore_attr = TRUE
  )
})

test_that("the tube carries the smooth u-matrix over a whole period (#92)", {
  map <- tube_map(som_grid(8, 5, wrap = "both"))
  tube <- tube_data(map, NULL, rlang::current_env())
  expect_true(tube$torus)
  ## ten nodes per unit spacing, the nodes of distance_surface() within the
  ## layout
  expect_identical(nrow(tube$vertices), 80L * 50L)
  surface <- distance_surface(map, nx = 71, ny = 41)
  inside <- matrix(tube$value, 50, byrow = TRUE)[1:41, 1:71]
  expect_equal(as.vector(t(inside)), surface$distance, tolerance = 1e-8)
  ## the surface continues across the edges: the steps across the seams
  ## are as small as the others
  value <- matrix(tube$value, 50, byrow = TRUE)
  steps <- abs(value[, -1] - value[, -80])
  expect_lt(max(abs(value[, 80] - value[, 1])), 2 * max(steps))
  steps <- abs(value[-1, ] - value[-50, ])
  expect_lt(max(abs(value[50, ] - value[1, ])), 2 * max(steps))
  ## a closed surface, its triangles turned outwards
  expect_identical(nrow(tube$triangles), 2L * 80L * 50L)
  edges <- rbind(
    tube$triangles[, 1:2], tube$triangles[, 2:3], tube$triangles[, c(3, 1)]
  )
  forward <- paste(edges[, 1], edges[, 2])
  expect_false(anyDuplicated(forward) > 0)
  expect_setequal(forward, paste(edges[, 2], edges[, 1]))
  a <- tube$vertices[tube$triangles[, 1], ]
  b <- tube$vertices[tube$triangles[, 2], ]
  c <- tube$vertices[tube$triangles[, 3], ]
  expect_true(all(
    rowSums(cross_products(b - a, c - a) * tube$normals[tube$triangles[, 1], ])
    > 0
  ))
  ## the observations around their units, at the heights of the surface
  expect_identical(tube$unit, unname(map$unit))
  placed <- tube_shape(map$model$grid)$place(
    spread_positions(map$unit, map$model$grid$pts, 0.35)
  )
  expect_equal(tube$positions, placed$points)
  expect_equal(tube$position_normals, placed$normals)
  expect_true(all(
    tube$height >= min(tube$value) - 0.1 & tube$height <= max(tube$value) + 0.1
  ))
  ## a cylinder is open along its axis
  map <- tube_map(som_grid(6, 4, "hexagonal", wrap = "horizontal"))
  tube <- tube_data(map, NULL, rlang::current_env())
  expect_false(tube$torus)
  expect_identical(nrow(tube$vertices), 60L * 27L)
  expect_identical(nrow(tube$triangles), 2L * 60L * 26L)
  ## the relief rises along the normals, up to `relief` times the radius
  mesh <- tube_mesh(tube, 0.5)
  rise <- rowSums((mesh$points - tube$vertices) * tube$normals)
  expect_equal(range(rise), c(0, 0.5 * tube$thickness))
})

test_that("som_plotly() draws the tube of a cylinder or a torus (#92)", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("viridisLite")
  map <- tube_map(som_grid(8, 5, wrap = "both"))
  tube <- tube_data(map, NULL, rlang::current_env())
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_length(figure$data, 3)
  surface <- figure$data[[1]]
  expect_identical(surface$type, "mesh3d")
  points <- cbind(unlist(surface$x), unlist(surface$y), unlist(surface$z))
  expect_equal(points, tube$vertices, ignore_attr = TRUE)
  expect_identical(
    cbind(unlist(surface$i), unlist(surface$j), unlist(surface$k)),
    unname(tube$triangles) - 1L
  )
  expect_equal(unlist(surface$intensity), tube$value)
  ## the width of the kernel of the smooth u-matrix (#206)
  wide <- plotly_built(som_plotly(map, type = "surface", sigma = 0.6))
  expect_equal(
    unlist(wide$data[[1]]$intensity),
    tube_data(map, NULL, rlang::current_env(), sigma = 0.6)$value
  )
  ## the contour lines and the observations just above the surface
  expect_identical(figure$data[[2]]$mode, "lines")
  dots <- figure$data[[3]]
  positions <- cbind(unlist(dots$x), unlist(dots$y), unlist(dots$z))
  expect_equal(positions,
    tube$positions + 0.02 * tube$thickness * tube$position_normals,
    ignore_attr = TRUE
  )
  expect_match(unlist(dots$hovertext)[2], "^<b>point 2</b><br>unit ")
  expect_identical(figure$layout$scene$aspectmode, "data")
  expect_gt(figure$layout$scene$camera$eye$z, 1)
  ## a cylinder is seen from lower; a ring keeps the flat landscape
  map <- tube_map(som_grid(6, 4, wrap = "vertical"))
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_identical(figure$data[[1]]$type, "mesh3d")
  expect_lt(figure$layout$scene$camera$eye$z, 1)
  map <- tube_map(som_grid(8, 1, wrap = "horizontal"))
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_identical(figure$data[[1]]$type, "surface")
})

test_that("som_rgl() draws the tube of a cylinder or a torus (#92)", {
  ## a display: skipped on CRAN as the tests of test-rgl.R
  skip_on_cran()
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- tube_map(som_grid(8, 5, wrap = "both"))
  tube <- tube_data(map, NULL, rlang::current_env())
  scene <- tube_scene(map, NULL, 0, 0, rlang::current_env(), 0.3)
  expect_true(is_closed(scene$mesh))
  expect_gt(mesh_volume(scene$mesh), 0)
  ids <- som_rgl(map, values = factor(map$data[, 3] > 0))
  expect_named(ids, c("surface", "contours", "observations", "legend"))
  ## no relief by default; the third axis of rgl towards the viewer (the
  ## negative second axis of the tube), the second one upwards
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  corners <- as.vector(t(tube$triangles))
  view <- function(points) cbind(points[, 1], points[, 3], -points[, 2])
  expect_equal(unname(vertices), view(tube$vertices)[corners, ],
    tolerance = rgl_eps
  )
  centres <- unname(rgl::rgl.attrib(ids$observations, "vertices"))
  expect_equal(centres,
    view(tube$positions + 0.06 * tube$position_normals),
    tolerance = rgl_eps
  )
  expect_gt(nrow(rgl::rgl.attrib(ids$contours, "vertices")), 0)
  ## with relief, along the normals
  ids <- som_rgl(map, observations = FALSE, relief = 0.4)
  vertices <- unname(rgl::rgl.attrib(ids$surface, "vertices"))
  expect_equal(vertices,
    view(tube_mesh(tube, 0.4)$points)[corners, ],
    tolerance = rgl_eps
  )
  ## no base; a cylinder is an open tube
  expect_warning(
    ids <- som_rgl(map, base = 0.1),
    class = "yasomi_warning_unused_argument"
  )
  map <- tube_map(som_grid(6, 4, wrap = "horizontal"))
  scene <- tube_scene(map, NULL, 0, 0, rlang::current_env(), 0.3)
  expect_false(is_closed(scene$mesh))
  expect_identical(scene$phi, 20)
})
