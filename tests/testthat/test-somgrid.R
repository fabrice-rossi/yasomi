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

test_that("the grid distances drive the neighbourhoods of the training", {
  X <- scale(iris[1:4])
  grid <- som_grid(5, 4, distance = "maximum")
  model <- som_model(grid, algorithm = som_batch("stepwise"))
  map <- fit(model, X)
  slow <- fit_som_r(model, X)
  expect_equal(map$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the topographic error counts the diagonal neighbours as adjacent
  pred <- predict(map, X, second_unit = TRUE)
  separated <- grid$dist[cbind(pred$.unit, pred$.second_unit)] > 1
  expect_equal(topographic_error(map), mean(separated))
})

test_that("som_grid() checks its arguments", {
  expect_snapshot(error = TRUE, {
    som_grid(0, 3)
    som_grid(2.5, 3)
    som_grid(3, 3, topology = "triangular")
    som_grid(3, 3, distance = "chebyshev")
    som_grid(3, 3, topology = "hexagonal", distance = "maximum")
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
  })
})

test_that("the labels of som_tune() give the grid distances", {
  expect_identical(tune_label(som_grid(3, 2)), "3 x 2 rectangular")
  expect_identical(
    tune_label(som_grid(3, 2, distance = "maximum")),
    "3 x 2 rectangular (maximum)"
  )
})
