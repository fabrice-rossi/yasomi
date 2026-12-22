# The smooth component planes of the self-organising maps, shared with
# the GTM: the values of the units interpolated over the map as the smooth
# u-matrix, against direct interpolations, the data and snapshots of the
# displays, static and interactive.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## a map of the flowers, some of its units empty
smooth_map <- function(grid = som_grid(7, 5, topology = "hexagonal")) {
  fit(som_model(grid), scale(datasets::iris[1:4]))
}

## the nodes of the smooth planes of a grid, in a matrix
plane_nodes <- function(grid) {
  surface_grid(grid, magnification_nodes(grid))$positions
}

## the interpolation of values of units at points, centred on their mean,
## the boxes covering all the units
centred_interpolation <- function(grid, values, points) {
  known <- !is.na(values)
  centre <- mean(values[known])
  model <- terrain_interp(grid$pts[known, , drop = FALSE],
    values[known] - centre,
    depth = choose_depth(sum(known)), delta = 1.1, region = grid$pts
  )
  stats::predict(model, points) + centre
}

test_that("the interpolant of several columns is that of each column", {
  grid <- som_grid(12, 8, topology = "hexagonal")
  values <- withr::with_seed(1, matrix(stats::rnorm(grid$size * 3), ncol = 3))
  points <- withr::with_seed(2, cbind(
    stats::runif(200, 1, 12), stats::runif(200, 1, 7)
  ))
  depth <- choose_depth(grid$size)
  model <- terrain_interp(grid$pts, values, depth = depth, delta = 1.1)
  one_by_one <- vapply(1:3, function(j) {
    column <- terrain_interp(grid$pts, values[, j], depth = depth, delta = 1.1)
    stats::predict(column, points)
  }, numeric(200))
  expect_equal(stats::predict(model, points), one_by_one, tolerance = 1e-10)
  ## through the values of the units
  expect_equal(stats::predict(model, grid$pts), values, tolerance = 1e-10)
  ## a vector of values gives a vector
  column <- terrain_interp(grid$pts, values[, 1], depth = depth, delta = 1.1)
  expect_null(dim(stats::predict(column, points)))
})

test_that("the smooth planes interpolate the values of the units", {
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(8, 6, topology = topology)
    values <- withr::with_seed(3, matrix(stats::rnorm(grid$size * 2), ncol = 2))
    values[, 2] <- values[, 2] + 1000
    surface <- unit_surface(grid, values)
    nodes <- plane_nodes(grid)
    expect_named(surface, c("x", "y", "value1", "value2", "inside"))
    expect_identical(cbind(surface$x, surface$y), unname(nodes))
    expect_true(all(surface$inside))
    for (j in 1:2) {
      expect_equal(surface[[paste0("value", j)]],
        centred_interpolation(grid, values[, j], nodes),
        tolerance = 1e-10
      )
    }
    ## the offset does not change the surface
    expect_equal(surface$value2 - 1000,
      unit_surface(grid, values[, 2] - 1000)$value1,
      tolerance = 1e-10
    )
    ## a unit without a value is left out of its column only, the
    ## surface covering the whole map
    values[c(1:8, 41:48), 2] <- NA
    missing <- unit_surface(grid, values)
    expect_equal(missing$value2,
      centred_interpolation(grid, values[, 2], nodes),
      tolerance = 1e-10
    )
    expect_true(all(is.finite(missing$value2)))
    expect_equal(missing$value1, surface$value1, tolerance = 1e-10)
  }
  ## a plane of a single unit known
  grid <- som_grid(4, 3)
  surface <- unit_surface(grid, c(5, rep(NA, grid$size - 1L)))
  expect_true(all(abs(surface$value1 - 5) < 1e-8))
  ## no unit known
  surface <- unit_surface(grid, rep(NA_real_, grid$size))
  expect_true(all(is.na(surface$value1)))
  ## a constant plane is in the middle of the scale of its own
  planes <- smooth_planes_frame(
    data.frame(x = 1:3, y = 1, value1 = 2, value2 = 1:3), c("a", "b")
  )
  expect_identical(planes$relative, c(0.5, 0.5, 0.5, 0, 0.5, 1))
  expect_identical(levels(planes$variable), c("a", "b"))
  ## a plane without values stays empty
  planes <- smooth_planes_frame(
    data.frame(x = 1:2, y = 1, value1 = NA_real_), "a"
  )
  expect_identical(planes$relative, c(NA_real_, NA_real_))
})

test_that("the smooth planes follow the structure of the map", {
  ## a line: the values along the row, over the height of a unit
  grid <- som_grid(10, 1)
  surface <- unit_surface(grid, cbind(sin(1:10)))
  spans <- tapply(surface$value1, surface$x, function(v) diff(range(v)))
  expect_lt(max(spans), 1e-12)
  expect_gt(diff(range(surface$y)), 0)
  row <- cbind(surface$x, 1)
  expect_equal(surface$value1,
    centred_interpolation(grid, sin(1:10), row),
    tolerance = 1e-10
  )
  ## a torus: the surfaces continue across its edges, the values on the
  ## opposite edges within a few thousandths of their range
  map <- smooth_map(som_grid(10, 8, topology = "hexagonal", wrap = "both"))
  surface <- unit_surface(map$model$grid, map$prototypes)
  left <- surface$x == min(surface$x)
  right <- surface$x == max(surface$x)
  bottom <- surface$y == min(surface$y)
  top <- surface$y == max(surface$y)
  for (j in 1:4) {
    value <- surface[[paste0("value", j)]]
    expect_lt(max(abs(value[left] - value[right])), 0.01 * diff(range(value)))
    expect_lt(max(abs(value[bottom] - value[top])), 0.01 * diff(range(value)))
  }
  ## a sphere: the nodes on its map, the values continuing it beyond
  grid <- som_sphere(3)
  values <- grid$sphere[, 3]
  surface <- unit_surface(grid, values)
  expect_identical(
    surface$inside, surface_grid(grid, magnification_nodes(grid))$inside
  )
  expect_true(all(is.finite(surface$value1)))
  expect_true(any(!surface$inside))
})

test_that("the component planes of a map are smooth on request", {
  skip_if_not_installed("ggplot2")
  map <- smooth_map()
  grid <- map$model$grid
  variables <- colnames(map$prototypes)
  data <- ggplot2::fortify(map, type = "components", form = "smooth")
  expect_named(data, c("x", "y", "variable", "value", "relative"))
  expect_identical(levels(data$variable), variables)
  surface <- unit_surface(grid, map$prototypes)
  for (j in 1:4) {
    plane <- data[data$variable == variables[j], ]
    expect_identical(plane$value, surface[[paste0("value", j)]])
    expect_equal(range(plane$relative), c(0, 1))
  }
  ## the variables chosen, in their order
  chosen <- ggplot2::fortify(map,
    type = "components", form = "smooth", variables = c(4, 1)
  )
  expect_identical(levels(chosen$variable), variables[c(4, 1)])
  ## the cells by default
  expect_identical(
    ggplot2::fortify(map, type = "components", form = "cells"),
    ggplot2::fortify(map, type = "components")
  )
  ## the display of a sphere is NA outside its map
  sphere <- smooth_map(som_sphere(3))
  data <- ggplot2::fortify(sphere, type = "components", form = "smooth")
  sphere_grid <- sphere$model$grid
  nodes <- rep(
    surface_grid(sphere_grid, magnification_nodes(sphere_grid))$inside, 4
  )
  expect_identical(is.na(data$value), !nodes)
  expect_equal(range(data$relative, na.rm = TRUE), c(0, 1))
})

test_that("the smooth planes of a formula leave the empty units out", {
  skip_if_not_installed("ggplot2")
  map <- smooth_map()
  grid <- map$model$grid
  flowers <- datasets::iris
  ## the mean per unit, NA in the empty units
  cells <- ggplot2::fortify(map,
    type = "components", planes = ~ mean(Sepal.Length), data = flowers
  )
  first <- !duplicated(cells$unit)
  means <- rep(NA_real_, grid$size)
  means[cells$unit[first]] <- cells$value[first]
  expect_true(anyNA(means))
  data <- ggplot2::fortify(map,
    type = "components", planes = ~ mean(Sepal.Length) + main(Species),
    data = flowers, form = c("smooth", "main")
  )
  smooth <- data[data$variable == "mean(Sepal.Length)", ]
  expect_true(all(is.na(smooth$unit) & is.na(smooth$group)))
  expect_identical(unique(smooth$kind), "value")
  expect_identical(smooth$value, unit_surface(grid, means)$value1)
  ## the planes of the factor do not change
  main <- data[data$variable == "main(Species)", ]
  reference <- ggplot2::fortify(map,
    type = "components", planes = ~ mean(Sepal.Length) + main(Species),
    data = flowers, form = "main"
  )
  reference <- reference[reference$variable == "main(Species)", ]
  expect_equal(main, reference, ignore_attr = TRUE)
  ## numerical planes only are drawn in one plot, the borders clipped to
  ## their surfaces
  numerical <- ggplot2::autoplot(map,
    type = "components", planes = ~ mean(Sepal.Length) + Petal.Width,
    data = flowers, form = "smooth", borders = rep(1:2, length.out = grid$size)
  )
  expect_s3_class(numerical, "ggplot")
  expect_false(inherits(numerical, "patchwork"))
  borders <- ggplot2::layer_data(numerical, 2)
  expect_gt(nrow(borders), 0L)
  expect_true(all(
    c(borders$x, borders$xend) >= min(grid$pts[, 1]) - 1e-8 &
      c(borders$x, borders$xend) <= max(grid$pts[, 1]) + 1e-8
  ))
  ## the planes of a factor alone are not smooth
  expect_identical(
    ggplot2::fortify(map,
      type = "components", planes = ~ main(Species), data = flowers,
      form = "smooth"
    ),
    ggplot2::fortify(map,
      type = "components", planes = ~ main(Species), data = flowers
    )
  )
})

test_that("the forms of the planes are checked", {
  skip_if_not_installed("ggplot2")
  map <- smooth_map()
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(map, type = "components", form = c("smooth", "cells"))
  })
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(map, type = "components", form = c("bars", "main"))
  })
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(map, type = "components", form = "contours")
  })
  single <- fit(som_model(som_grid(1, 1)), scale(datasets::iris[1:4]))
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(single, type = "components", form = "smooth")
  })
})

test_that("smooth component planes are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  skip_if_not_installed("patchwork")
  map <- smooth_map()
  clusters <- super_cluster(map, k = 3)$cluster
  ## grey under the observations, the borders stopping at the surfaces
  vdiffr::expect_doppelganger(
    "smooth components with observations",
    ggplot2::autoplot(map,
      type = "components", form = "smooth", borders = clusters,
      values = datasets::iris$Petal.Width
    )
  )
  vdiffr::expect_doppelganger(
    "smooth planes with a factor",
    ggplot2::autoplot(map,
      type = "components", planes = ~ mean(Sepal.Length) + main(Species),
      data = datasets::iris, form = c("smooth", "main")
    )
  )
})

test_that("the smooth planes of a sphere are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  # isoband starts its polygons differently with libc++ (see test-autoplot.R)
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "smooth components of a sphere",
    ggplot2::autoplot(smooth_map(som_sphere(3)),
      type = "components", form = "smooth", common_scale = TRUE
    )
  )
})

test_that("the interactive smooth planes are heatmaps switched by a menu", {
  skip_if_not_installed("plotly")
  map <- smooth_map()
  grid <- map$model$grid
  variables <- colnames(map$prototypes)
  clusters <- super_cluster(map, k = 3)$cluster
  figure <- plotly_built(som_plotly(map,
    type = "components", form = "smooth", borders = clusters
  ))
  types <- vapply(figure$data, `[[`, "", "type")
  expect_identical(types, c(rep("heatmap", 4), "scatter", "scatter"))
  menu <- figure$layout$updatemenus[[1]]
  expect_identical(menu$name, "yasomi-components")
  expect_identical(vapply(menu$buttons, `[[`, "", "label"), variables)
  ## the tooltips of the second plane give its values in the units
  button <- menu$buttons[[2]]
  expect_identical(unlist(button$args[[2]]), c(0:3, 4L))
  expect_match(button$args[[1]]$hovertext[[5]][6], paste0(
    "<b>", variables[2], ": ", format_values(map$prototypes[6, 2]), "</b>"
  ))
  ## the values of the second plane, coded as integers
  data <- ggplot2::fortify(map, type = "components", form = "smooth")
  plane <- data[data$variable == variables[2], ]
  nodes <- plotly_nodes(plane$x, plane$y)
  step <- 10^(floor(log10(diff(range(plane$value[nodes$rows])))) - 3)
  expect_equal(as.vector(t(figure$data[[2]]$z)) * step,
    plane$value[nodes$rows],
    tolerance = step
  )
  ## the borders stop at the edges of the surfaces
  borders <- figure$data[[6]]
  expect_true(all(
    borders$x >= min(grid$pts[, 1]) - 1e-8 &
      borders$x <= max(grid$pts[, 1]) + 1e-8,
    na.rm = TRUE
  ))
  ## the smooth planes of a torus do not rotate, unlike its cells
  torus <- smooth_map(som_grid(8, 6, wrap = "both"))
  smooth <- som_plotly(torus, type = "components", form = "smooth")
  expect_null(smooth$x$layout$meta$rotation)
  cells <- som_plotly(torus, type = "components")
  expect_false(is.null(cells$x$layout$meta$rotation))
  ## factors are drawn in cells only
  expect_snapshot(error = TRUE, {
    som_plotly(map,
      type = "components", planes = ~ mean(Sepal.Length) + main(Species),
      data = datasets::iris, form = "smooth"
    )
  })
})

test_that("the smooth planes of som_girafe() have tooltips", {
  skip_if_not_installed("ggiraph")
  map <- smooth_map()
  size <- map$model$grid$size
  variables <- colnames(map$prototypes)
  plot <- som_girafe(map, type = "components", form = "smooth", ggplot = TRUE)
  data <- hover_data(plot)
  expect_identical(length(unique(data$PANEL)), 4L)
  tooltips <- unit_tooltips(data[data$PANEL == 3, ], size)
  expect_match(tooltips[5], paste0(
    variables[3], ": ", format_values(map$prototypes[5, 3])
  ), fixed = TRUE)
  expect_s3_class(
    som_girafe(map, type = "components", form = "smooth"), "girafe"
  )
})
