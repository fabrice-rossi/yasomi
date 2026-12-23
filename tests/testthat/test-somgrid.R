test_that("som_grid() creates grids of the requested sizes", {
  withr::local_seed(20)
  xd <- ceiling(stats::runif(50, min = 0.1, max = 30))
  yd <- ceiling(stats::runif(50, min = 0.1, max = 30))
  for (i in seq_along(xd)) {
    for (topology in c("rectangular", "hexagonal")) {
      sg <- som_grid(xd[i], yd[i], topology = topology)
      expect_s3_class(sg, "som_grid")
      # a grid with xdim = 1 is transposed
      if (xd[i] == 1) {
        expect_equal(c(sg$xdim, sg$ydim), c(yd[i], xd[i]))
      } else {
        expect_equal(c(sg$xdim, sg$ydim), c(xd[i], yd[i]))
      }
      expect_equal(sg$size, xd[i] * yd[i])
      expect_equal(dim(sg$pts), c(xd[i] * yd[i], 2))
      expect_equal(dim(sg$dist), c(sg$size, sg$size))
    }
  }
})

test_that("som_grid() places the units on a regular lattice", {
  rect <- som_grid(3, 2, topology = "rectangular")
  expect_equal(unname(rect$pts), cbind(rep(1:3, 2), rep(2:1, each = 3)))
  expect_equal(rect$diam, sqrt(3^2 + 2^2))
  expect_equal(unname(rect$dist), as.matrix(stats::dist(rect$pts)),
    ignore_attr = TRUE
  )
  hex <- som_grid(3, 3, topology = "hexagonal")
  # every other row is shifted by half a unit, rows are sqrt(3) / 2 apart
  expect_equal(unname(hex$pts[, 1]), c(1:3, 1:3 + 0.5, 1:3))
  expect_equal(unname(hex$pts[, 2]), rep(1 + c(2, 1, 0) * sqrt(3) / 2,
    each = 3
  ))
  # each inner unit has six neighbours at distance 1
  expect_equal(sum(abs(hex$dist[5, ] - 1) < 1e-12), 6)
  expect_equal(hex$diam, sqrt(sum((hex$pts[1, ] - hex$pts[9, ])^2)))
})

test_that("som_grid() measures the distances between the units (#19)", {
  manhattan <- som_grid(4, 3, distance = "manhattan")
  maximum <- som_grid(4, 3, distance = "maximum")
  coordinates <- manhattan$pts
  naive_manhattan <- naive_maximum <- matrix(0, 12, 12)
  for (i in 1:12) {
    for (j in 1:12) {
      differences <- abs(coordinates[i, ] - coordinates[j, ])
      naive_manhattan[i, j] <- sum(differences)
      naive_maximum[i, j] <- max(differences)
    }
  }
  expect_equal(manhattan$dist, naive_manhattan, ignore_attr = TRUE)
  expect_equal(maximum$dist, naive_maximum, ignore_attr = TRUE)
  expect_equal(c(manhattan$diam, maximum$diam), c(7, 4))
  # eight neighbours with the maximum distance
  expect_equal(sum(maximum$dist[6, ] == 1), 8)
  expect_equal(sum(manhattan$dist[6, ] == 1), 4)
  # the shortest paths on a hexagonal lattice
  hex <- som_grid(5, 4, topology = "hexagonal", distance = "manhattan")
  euclidean <- som_grid(5, 4, topology = "hexagonal")
  expect_equal(hex$dist == 1, unname(abs(euclidean$dist - 1) < 1e-8))
  expect_true(all(hex$dist == round(hex$dist)))
  # moving along a row or to an adjacent row
  expect_equal(hex$dist[1, c(5, 6, 7, 11, 16, 20)], c(4, 1, 2, 2, 3, 6))
  expect_equal(hex$diam, hex$dist[1, 20])
  # the steps are never shorter than the Euclidean distances
  expect_true(all(hex$dist >= euclidean$dist - 1e-8))
  expect_true(all(maximum$dist <= som_grid(4, 3)$dist))
  expect_identical(som_grid(4, 3)$distance, "euclidean")
})

test_that("Letrémy's distance puts the direct neighbours at 1/2 (#19)", {
  letremy <- som_grid(4, 3, distance = "letremy")
  coordinates <- letremy$pts
  naive <- matrix(0, 12, 12)
  for (i in 1:12) {
    for (j in 1:12) {
      differences <- abs(coordinates[i, ] - coordinates[j, ])
      naive[i, j] <- if (sum(differences) == 1) 0.5 else max(differences)
    }
  }
  expect_equal(letremy$dist, naive, ignore_attr = TRUE)
  expect_equal(letremy$diam, 4)
  # the neighbourhoods of the zero-one kernel: the unit alone, with its
  # four direct neighbours, with its eight neighbours, the whole grid
  expect_equal(
    vapply(c(0, 0.5, 1, 2), function(r) sum(letremy$dist[6, ] <= r), 1),
    c(1, 5, 9, 12)
  )
})

test_that("the grid distances drive the neighbourhoods of the training", {
  X <- scale(iris[1:4])
  grid <- som_grid(5, 4, distance = "maximum")
  model <- som_model(grid, algorithm = som_batch("stepwise"))
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the topographic error counts the direct neighbours as adjacent, and
  # with the diagonals the units at distance 1 (#114)
  pred <- predict(map, X, second_unit = TRUE)
  winners <- cbind(pred$.unit, pred$.second_unit)
  separated <- grid$dist[winners] > 1
  direct <- som_grid(5, 4)$dist[winners] > 1
  expect_equal(topographic_error(map), mean(direct))
  expect_equal(topographic_error(map, diagonals = TRUE), mean(separated))
  expect_gt(mean(direct), mean(separated))
  # Letrémy's distance (#19): the same neighbours for the topographic error
  letremy <- som_grid(5, 4, distance = "letremy")
  model <- som_model(letremy, algorithm = som_batch("stepwise"))
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  pred <- predict(map, X, second_unit = TRUE)
  winners <- cbind(pred$.unit, pred$.second_unit)
  separated <- letremy$dist[winners] > 1
  direct <- letremy$dist[winners] > 0.5
  expect_equal(topographic_error(map), mean(direct))
  expect_equal(topographic_error(map, diagonals = TRUE), mean(separated))
  expect_gt(mean(separated), 0)
  expect_gt(mean(direct), mean(separated))
})

test_that("som_grid() checks its arguments", {
  expect_snapshot(error = TRUE, {
    som_grid(0, 3)
    som_grid(2.5, 3)
    som_grid(3, 3, topology = "triangular")
    som_grid(3, 3, distance = "chebyshev")
    som_grid(3, 3, topology = "hexagonal", distance = "maximum")
    som_grid(3, 3, topology = "hexagonal", distance = "letremy")
  })
})

test_that("print() and summary() describe the grid", {
  sg <- som_grid(5, 4, topology = "hexagonal")
  expect_snapshot(print(sg))
  expect_snapshot(summary(sg))
  expect_output(expect_invisible(print(sg)))
  expect_snapshot({
    som_grid(5, 4, distance = "manhattan")
    som_grid(5, 4, distance = "maximum")
    som_grid(5, 4, distance = "letremy")
  })
})

test_that("the distances between units have names (#19)", {
  expect_identical(
    vapply(
      c("euclidean", "manhattan", "maximum", "letremy"), distance_name, ""
    ),
    c(
      euclidean = "Euclidean distance", manhattan = "Manhattan distance",
      maximum = "maximum distance", letremy = "Letr\u00e9my's distance"
    )
  )
})

test_that("the labels of som_tune() give the grid distances", {
  expect_identical(tune_label(som_grid(3, 2)), "3 x 2 rectangular")
  expect_identical(
    tune_label(som_grid(3, 2, distance = "maximum")),
    "3 x 2 rectangular (maximum)"
  )
})

test_that("suggest_grid() follows the principal standard deviations (#86)", {
  X <- scale(iris[1:4])
  sdev <- prcomp(X)$sdev
  ratio <- sdev[1] / sdev[2]
  units <- ceiling(5 * sqrt(150))
  grid <- suggest_grid(X)
  ydim <- round(sqrt(units / ratio))
  expect_equal(c(grid$xdim, grid$ydim), c(round(units / ydim), ydim))
  expect_identical(grid$topology, "rectangular")
  # the rows of a hexagonal grid are sqrt(3) / 2 apart: the width of the
  # grid is about ratio times its height
  hex <- suggest_grid(X, units = 200, topology = "hexagonal")
  ydim <- round(sqrt(200 / (ratio * sqrt(3) / 2)))
  expect_equal(c(hex$xdim, hex$ydim), c(round(200 / ydim), ydim))
  expect_lt(abs(hex$xdim / (hex$ydim * sqrt(3) / 2) / ratio - 1), 0.1)
  expect_identical(hex$topology, "hexagonal")
  expect_identical(suggest_grid(X, distance = "letremy")$distance, "letremy")
  # the dissimilarities and the kernel of the same data
  expect_equal(suggest_grid(dist(X), units = 40), suggest_grid(X, units = 40))
  expect_equal(
    suggest_grid(as_kernel_matrix(tcrossprod(X)), units = 40),
    suggest_grid(X, units = 40)
  )
  # integer weights act as replicated observations
  w <- rep(1:3, 50)
  replicated <- X[rep(seq_len(150), w), ]
  expect_equal(
    suggest_grid(X, units = 40, weights = w),
    suggest_grid(replicated, units = 40)
  )
  expect_equal(
    suggest_grid(dist(X), units = 40, weights = w),
    suggest_grid(replicated, units = 40)
  )
  # the scaling of som_model()
  expect_equal(suggest_grid(iris[1:4], scaling = "unit_variance"), grid)
  # missing values are replaced by the means of their variables
  missing <- filled <- X
  missing[1, 1] <- NA
  filled[1, 1] <- mean(X[-1, 1])
  expect_equal(suggest_grid(missing), suggest_grid(filled))
  # a single principal axis gives a chain, constant data a square
  chain <- suggest_grid(iris$Sepal.Length)
  expect_equal(c(chain$xdim, chain$ydim), c(62, 1))
  square <- suggest_grid(matrix(1, 25, 2))
  expect_equal(c(square$xdim, square$ydim), c(5, 5))
})

test_that("suggest_grid() follows the layouts of cylinders and tori", {
  # the perimeter of an ellipse: exact for circles, close to the integral
  # otherwise
  expect_equal(ellipse_perimeter(2, 2), 4 * pi)
  expect_lt(abs(ellipse_perimeter(2, 0) / 8 - 1), 5e-3)
  exact <- stats::integrate(function(t) sqrt(4 * sin(t)^2 + cos(t)^2),
    0, 2 * pi,
    rel.tol = 1e-10
  )$value
  expect_lt(abs(ellipse_perimeter(2, 1) / exact - 1), 1e-3)
  # the ratios of the layouts, spanning two standard deviations
  expect_equal(grid_ratio(c(2, 1, 0, 0), "none"), 2)
  expect_equal(grid_ratio(c(3, 3, 1, 1), "both"), 3)
  # a cylinder around the first two axes, along the third one
  expect_equal(grid_ratio(c(1, 1, 0.5, 0), "horizontal"), 2 * pi)
  expect_equal(grid_ratio(c(1, 1, 0.5, 0), "vertical"), 1 / (2 * pi))
  # around the second and third axes, along the first one
  expect_equal(grid_ratio(c(4, 1, 1, 0), "horizontal"), pi / 4)
  expect_identical(grid_ratio(c(1, 1, 0, 0), "horizontal"), Inf)
  expect_identical(grid_ratio(c(0, 0, 0, 0), "both"), 1)
  # a torus: a circle of radius 3 around one of radius 1, every pair of
  # angles, so that the principal axes are exactly those of the circles
  angles <- expand.grid(
    theta = 2 * pi * (0:23) / 24, phi = 2 * pi * (0:7) / 8
  )
  torus <- with(angles, cbind(
    3 * cos(theta), 3 * sin(theta), cos(phi), sin(phi)
  ))
  units <- ceiling(5 * sqrt(nrow(torus)))
  grid <- suggest_grid(torus, wrap = "both")
  ydim <- round(sqrt(units / 3))
  expect_equal(c(grid$xdim, grid$ydim), c(round(units / ydim), ydim))
  expect_identical(grid$wrap, "both")
  # the steps between neighbouring units of the PCA initialisation are
  # about the same around both circles, unlike those of a square torus
  steps <- function(grid) {
    prototypes <- initial_prototypes(som_init_pca(), torus, grid)
    pairs <- neighbour_pairs(grid)
    step <- sqrt(rowSums(
      (prototypes[pairs[, 1], ] - prototypes[pairs[, 2], ])^2
    ))
    # along a row, or between rows
    tapply(step, grid$pts[pairs[, 1], 2] == grid$pts[pairs[, 2], 2], mean)
  }
  regular <- steps(grid)
  expect_lt(abs(log(regular[[1]] / regular[[2]])), log(1.25))
  square <- steps(som_grid(8, 8, wrap = "both"))
  expect_gt(abs(log(square[[1]] / square[[2]])), log(2.5))
  # a hexagonal torus has an even number of rows
  hex <- suggest_grid(torus, topology = "hexagonal", wrap = "both")
  expect_identical(hex$ydim %% 2, 0)
  # a cylinder: a circle of radius 1 along a segment
  tube <- as.matrix(expand.grid(
    theta = 2 * pi * (0:15) / 16, z = seq(-6, 6, length.out = 13)
  ))
  tube <- cbind(cos(tube[, 1]), sin(tube[, 1]), tube[, 2])
  sdev <- prcomp(tube, scale. = FALSE)$sdev
  ratio <- 2 * pi * sdev[2] / (2 * sdev[1])
  units <- ceiling(5 * sqrt(nrow(tube)))
  grid <- suggest_grid(tube, wrap = "horizontal")
  ydim <- round(sqrt(units / ratio))
  expect_equal(c(grid$xdim, grid$ydim), c(round(units / ydim), ydim))
  vertical <- suggest_grid(tube, wrap = "vertical")
  ydim <- round(sqrt(units * ratio))
  expect_equal(c(vertical$xdim, vertical$ydim), c(round(units / ydim), ydim))
  expect_identical(vertical$wrap, "vertical")
  # data in a plane give a ring, whichever side wraps
  circle <- cbind(cos(angles$theta), sin(angles$theta))
  for (wrap in c("horizontal", "vertical", "both")) {
    ring <- suggest_grid(circle, wrap = wrap)
    expect_identical(c(ring$ydim, ring$wrap), c(1, "horizontal"))
  }
})

test_that("the suggested grids can wrap", {
  for (topology in c("rectangular", "hexagonal")) {
    for (wrap in c("horizontal", "vertical", "both")) {
      for (xdim in 1:8) {
        for (ydim in 1:8) {
          dims <- wrapped_dims(xdim, ydim, xdim * ydim, topology, wrap)
          expect_no_error(
            som_grid(dims[1], dims[2], topology = topology, wrap = wrap)
          )
          if (!inherits(try(
            som_grid(xdim, ydim, topology = topology, wrap = wrap),
            silent = TRUE
          ), "try-error")) {
            expect_equal(dims, c(xdim, ydim))
          }
        }
      }
    }
  }
})

test_that("suggest_grid() checks its arguments", {
  X <- scale(iris[1:4])
  expect_snapshot(error = TRUE, {
    suggest_grid(table(mtcars$cyl, mtcars$gear))
    suggest_grid(X, units = 0)
    suggest_grid(dist(X), scaling = "centre")
    suggest_grid(X, weights = 1:3)
  })
})
