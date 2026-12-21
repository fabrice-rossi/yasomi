## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

test_that("the contour lines follow the levels on a mesh of triangles", {
  xs <- seq(-1, 1, length.out = 21)
  nodes <- expand.grid(x = xs, y = xs)
  points <- cbind(nodes$x, nodes$y, nodes$x - nodes$y)
  triangles <- grid_triangles(21L, 21L)
  ## a plane: the interpolation is exact
  value <- nodes$x + 2 * nodes$y
  levels <- c(-1.05, 0, 0.5)
  contours <- mesh_contours(points, triangles, value, levels)
  for (ends in list(contours$start, contours$end)) {
    expect_equal(ends[, 1] + 2 * ends[, 2], contours$level)
    ## on the mesh
    expect_equal(ends[, 3], ends[, 1] - ends[, 2])
  }
  ## one segment per triangle whose corners are on both sides of a level
  crossed <- vapply(levels, function(level) {
    above <- matrix(value[triangles] >= level, ncol = 3)
    sum(rowSums(above) %in% 1:2)
  }, numeric(1))
  expect_identical(as.vector(table(contours$level)), as.integer(crossed))
  ## the segments of a level make the line across the square: its length
  for (level in levels) {
    on <- contours$level == level
    length <- sum(sqrt(rowSums(
      (contours$end[on, 1:2] - contours$start[on, 1:2])^2
    )))
    ## x + 2 y = level from y = 1 or x = -1 to y = -1 or x = 1
    y <- pmin(pmax((level - c(-1, 1)) / 2, -1), 1)
    x <- level - 2 * y
    expect_equal(length, sqrt(diff(x)^2 + diff(y)^2))
  }
  ## a cone: circles
  value <- sqrt(nodes$x^2 + nodes$y^2)
  contours <- mesh_contours(points, triangles, value, 0.6)
  radius <- sqrt(rowSums(contours$start[, 1:2]^2))
  expect_true(all(abs(radius - 0.6) < 0.01))
  ## no level crossed
  none <- mesh_contours(points, triangles, value, c(5, -1))
  expect_identical(dim(none$start), c(0L, 3L))
  expect_identical(dim(none$end), c(0L, 3L))
  expect_identical(none$level, numeric())
})

test_that("the grid of a surface is cut into triangles", {
  triangles <- grid_triangles(4L, 3L)
  expect_identical(dim(triangles), c(12L, 3L))
  x <- rep(1:4, times = 3)
  y <- rep(1:3, each = 4)
  ## anticlockwise, half a cell each
  area <- ((x[triangles[, 2]] - x[triangles[, 1]]) *
    (y[triangles[, 3]] - y[triangles[, 1]]) -
    (x[triangles[, 3]] - x[triangles[, 1]]) *
      (y[triangles[, 2]] - y[triangles[, 1]])) / 2
  expect_equal(area, rep(0.5, 12))
  expect_identical(sort(unique(as.vector(triangles))), 1:12)
})

test_that("the levels and the colours of the landscapes follow the values", {
  expect_equal(landscape_levels(c(0.12, 0.93)), seq(0.2, 0.9, by = 0.1))
  expect_equal(landscape_levels(c(1, 2, 3)), seq(1.2, 2.8, by = 0.2))
  expect_identical(landscape_levels(c(2, 2)), numeric())
  expect_identical(
    vertex_colours(c(1, 3, 2), grey = TRUE),
    grey(0.95 - 0.65 * c(0, 1, 0.5))
  )
  expect_identical(vertex_colours(c(2, 2), grey = TRUE), grey(c(0.95, 0.95)))
  skip_if_not_installed("viridisLite")
  colours <- vertex_colours(c(1, 3, 2), grey = FALSE)
  expect_identical(colours[1:2], viridis_colours(256)[c(1, 256)])
  expect_identical(colours, scale_colours(c(1, 3, 2), c(1, 3)))
})

test_that("a surface that is not flat has two levels at least", {
  for (span in c(1e-9, 1e-3, 0.37, 1, 25)) {
    for (low in c(-3.3, 0, 0.123, 1000)) {
      expect_gte(length(landscape_levels(c(low, low + span))), 2L)
    }
  }
})
