# The prototypes of maps of images, drawn as images (#168).

#' A map whose prototypes are images of `width` x `height` pixels, with
#' known values: the pixel k of the unit u is 100 u + k
#' @noRd
image_map <- function(grid, width, height) {
  data <- matrix(stats::rnorm(20 * width * height), 20)
  map <- fit(som_model(grid, max_radius = 1, steps = 1), data)
  map$prototypes <- outer(
    100 * seq_len(grid$size), seq_len(width * height),
    "+"
  )
  map
}

test_that("prototype_images() gives the pixels of the prototypes", {
  withr::local_seed(168)
  map <- image_map(som_grid(3, 2), 3, 2)
  images <- prototype_images(map, 3, 2)
  expect_s3_class(images, "som_prototype_images")
  expect_identical(images$pixels, unname(map$prototypes))
  expect_identical(c(images$width, images$height), c(3, 2))
  expect_identical(images$grid, map$model$grid)
  # pixels stored column by column are put row by row
  by_columns <- prototype_images(map, 3, 2, byrow = FALSE)
  expect_identical(by_columns$pixels[, 1:3], images$pixels[, c(1, 3, 5)])
  expect_identical(by_columns$pixels[, 4:6], images$pixels[, c(2, 4, 6)])
  # rebuilt from the prototypes
  rebuilt <- prototype_images(map, 2, rebuild = function(p) p[, 1:4] / 100)
  expect_identical(rebuilt$pixels, unname(map$prototypes[, 1:4] / 100))
  expect_snapshot(print(images))
})

test_that("the images of a relational map are rebuilt from the observations", {
  withr::local_seed(168)
  d <- equivalence_data()
  numeric <- fit(som_model(d$grid, min_radius = 0.5), d$X)
  relational <- fit(som_model(d$grid, min_radius = 0.5), d$D)
  side <- sqrt(ncol(d$X))
  width <- if (side == round(side)) side else ncol(d$X)
  height <- ncol(d$X) / width
  images <- prototype_images(relational, width, height,
    rebuild = function(p) p %*% d$X
  )
  expect_equal(
    images$pixels, prototype_images(numeric, width, height)$pixels
  )
})

test_that("fortify() places the pixels in the boxes of their units", {
  withr::local_seed(168)
  map <- image_map(som_grid(3, 2), 3, 2)
  pixels <- ggplot2::fortify(prototype_images(map, 3, 2))
  expect_identical(names(pixels), c("unit", "x", "y", "value"))
  expect_identical(pixels$unit, rep(1:6, each = 6))
  expect_identical(pixels$value, as.vector(t(map$prototypes)))
  pts <- map$model$grid$pts
  # the pixels of a unit, row by row from the top left corner of its box
  first <- pixels[pixels$unit == 1, ]
  expect_equal(first$x, pts[1, 1] - 0.5 + rep(c(1, 3, 5) / 6, 2))
  expect_equal(first$y, pts[1, 2] + 0.5 - rep(c(1, 3) / 4, each = 3))
  # a window of the grid: the second column, the second row from the top
  window <- ggplot2::fortify(prototype_images(map, 3, 2),
    columns = 2, rows = 2
  )
  expect_identical(unique(window$unit), 5L)
})

test_that("the mosaic lays the images out as the units", {
  withr::local_seed(168)
  # a rectangular grid: the images side by side
  map <- image_map(som_grid(3, 2), 2, 2)
  images <- prototype_images(map, 2, 2)
  layout <- image_layout(map$model$grid)
  mosaic <- image_mosaic(images, layout, 1:6)
  image <- function(unit) {
    matrix(images$pixels[unit, ], 2, 2, byrow = TRUE)
  }
  expected <- rbind(
    cbind(image(1), image(2), image(3)),
    cbind(image(4), image(5), image(6))
  )
  # the units of som_grid() start at the top left corner
  expect_identical(layout$row, rep(c(0, 1), each = 3))
  expect_identical(mosaic$values, expected)
  pts <- map$model$grid$pts
  expect_equal(mosaic$xlim[1], min(pts[, 1]) - 0.5)
  expect_equal(mosaic$ylim, c(min(pts[, 2]) - 0.5, max(pts[, 2]) + 0.5))
  # a hexagonal grid of odd images: the pixels are doubled, and every
  # second row is shifted by half an image
  hex <- image_map(som_grid(2, 3, topology = "hexagonal"), 3, 1)
  images <- prototype_images(hex, 3, 1)
  layout <- image_layout(hex$model$grid)
  expect_equal(layout$spacing, sqrt(3) / 2)
  mosaic <- image_mosaic(images, layout, 1:6)
  doubled <- function(unit) rep(images$pixels[unit, ], each = 2)
  expect_identical(dim(mosaic$values), c(3L, 15L))
  expect_identical(mosaic$values[1, 1:12], c(doubled(1), doubled(2)))
  expect_identical(mosaic$values[2, 4:15], c(doubled(3), doubled(4)))
  expect_identical(mosaic$values[3, 1:12], c(doubled(5), doubled(6)))
  expect_true(all(is.na(c(mosaic$values[c(1, 3), 13:15], mosaic$values[2, 1:3]))))
  expect_equal(diff(mosaic$xlim), 15 / 6)
  expect_equal(diff(mosaic$ylim), 3 * sqrt(3) / 2)
  # a window starting on a shifted row
  window <- image_mosaic(images, layout, c(3, 4))
  expect_identical(window$values[1, ], c(doubled(3), doubled(4)))
  expect_equal(window$xlim[1], 1)
})

test_that("the images follow the shift of a torus", {
  withr::local_seed(168)
  grid <- som_grid(4, 3, wrap = "both")
  map <- with_shift(image_map(grid, 2, 2), c(1, 0))
  images <- prototype_images(map, 2, 2)
  mosaic <- image_mosaic(images, image_layout(map$model$grid), 1:12)
  # the last unit of the first row moved to its left edge
  expect_identical(
    mosaic$values[1:2, 1:2], matrix(images$pixels[4, ], 2, 2, byrow = TRUE)
  )
})

test_that("autoplot() draws the mosaic with the proportions of the images", {
  skip_if_not_installed("ggplot2")
  withr::local_seed(168)
  map <- image_map(som_grid(3, 2, topology = "hexagonal"), 4, 2)
  images <- prototype_images(map, 4, 2)
  plot <- ggplot2::autoplot(images)
  expect_s3_class(plot, "ggplot")
  expect_equal(plot$coordinates$ratio, 2 / (4 * sqrt(3) / 2))
  built <- ggplot2::ggplot_build(plot)
  expect_length(built$plot$layers, 1)
  window <- ggplot2::autoplot(images,
    columns = 2:3, rows = 1, range = c(0, 1000),
    colours = c("black", "white")
  )
  expect_s3_class(window, "ggplot")
})

test_that("prototype_images() and its display check their arguments", {
  withr::local_seed(168)
  map <- image_map(som_grid(3, 2), 3, 2)
  images <- prototype_images(map, 3, 2)
  sphere <- fit(som_model(som_sphere(1)), matrix(stats::rnorm(60), 20))
  relational <- fit(som_model(som_grid(3, 2)), dist(matrix(rnorm(40), 20)))
  expect_snapshot(error = TRUE, {
    prototype_images(list(), 3)
    prototype_images(map, 0)
    prototype_images(map, 3, 2, byrow = NA)
    prototype_images(map, 3)
    prototype_images(sphere, 1, 3)
    prototype_images(relational, 2)
    prototype_images(map, 3, 2, rebuild = "pixels")
    prototype_images(map, 3, 2, rebuild = function(p) "pixels")
    prototype_images(map, 3, 2, rebuild = function(p) p[-1, ])
    prototype_images(map, 3, 2, rebuild = function(p) p[, -1])
  })
  skip_if_not_installed("ggplot2")
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(images, range = 1)
    ggplot2::autoplot(images, colours = "black")
    ggplot2::autoplot(images, columns = "a")
    ggplot2::autoplot(images, columns = 5:6)
    ggplot2::fortify(images, rows = 3)
  })
})
