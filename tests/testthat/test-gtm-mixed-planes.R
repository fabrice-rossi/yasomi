# The displays of a generalised GTM (#227): its component planes draw the
# means and the probabilities of the levels that the mapping gives, against
# naive versions; the interactive displays and vdiffr snapshots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples draw the displays there.
skip_on_cran()
skip_if_not_installed("ggplot2")

#' The images of latent points by the weights of a flat generalised GTM,
#' from the definition of its basis functions: the probabilities of the
#' levels of a factor are the softmax of its columns
#' @noRd
naive_images <- function(map, points) {
  t(apply(points, 1, function(x) {
    values <- mapped_point(map$model, map$mapping, x)
    for (columns in map$multinomial) {
      e <- exp(values[columns])
      values[columns] <- e / sum(e)
    }
    values
  }))
}

test_that("the planes of a generalised GTM draw its probabilities", {
  data <- multinomial_data()
  weights <- rep(c(1, 2, 1), length.out = nrow(data))
  map <- multinomial_gtm(data, weights = weights)
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  images <- naive_images(map, nodes$latent)
  # the mapping anywhere: means and probabilities
  expect_equal(mapping_at(map, nodes$latent), images, ignore_attr = TRUE)
  expect_equal(mapping_at(map, latent_points(grid)), map$prototypes,
    ignore_attr = TRUE
  )
  planes <- ggplot2::fortify(map, type = "components")
  expect_identical(
    levels(planes$variable), c("x", "y", "z", "colour", "shape")
  )
  # a numerical variable is its mean
  y <- planes[planes$variable == "y", ]
  expect_identical(unique(y$kind), "value")
  expect_equal(y$value, unname(images[, 2]), tolerance = 1e-10)
  expect_equal(unique(y$r_squared), naive_pooled_r_squared(map, 2))
  # a factor is its most probable level
  levels <- c("red", "blue", "green")
  probabilities <- unname(images[, 4:6])
  expect_equal(rowSums(probabilities), rep(1, nrow(probabilities)))
  colour <- planes[planes$variable == "colour", ]
  expect_identical(unique(colour$kind), "main")
  expect_identical(colour$level, levels[max.col(probabilities, "first")])
  expect_equal(colour$value, apply(probabilities, 1, max), tolerance = 1e-10)
  expect_true(all(colour$value > 1 / 3 & colour$value <= 1))
  # the share explained of its indicators: one minus the Brier score of
  # the probabilities over that of the proportions of the levels
  expect_equal(unique(colour$r_squared), naive_pooled_r_squared(map, 4:6))
  rebuilt <- unname(responsibilities(map)) %*% map$prototypes[, 4:6]
  indicators <- naive_indicators(data$colour, levels)
  proportions <- colSums(weights * indicators) / sum(weights)
  expect_equal(
    unique(colour$r_squared),
    1 - sum(weights * (indicators - rebuilt)^2) /
      sum(weights * sweep(indicators, 2, proportions)^2)
  )
  # the same planes by a formula
  chosen <- ggplot2::fortify(map,
    type = "components", planes = ~ x + y + z + colour + shape
  )
  expect_equal(chosen, planes)
})

test_that("the probabilities of a generalised GTM are drawn by unit", {
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  levels <- c("red", "blue", "green")
  probabilities <- unname(map$prototypes[, 4:6])
  expect_equal(
    as.matrix(tidy(map)[paste0("colour_", levels)]), probabilities,
    ignore_attr = TRUE
  )
  best <- max.col(probabilities, "first")
  cells <- ggplot2::fortify(map, type = "components", form = "cells")
  main <- unit_rows(cells, "colour")
  expect_identical(main$level, levels[best])
  expect_equal(main$value, probabilities[cbind(1:30, best)])
  expect_equal(unit_rows(cells, "z")$value, unname(map$prototypes[, "z"]))
  # the bars are the probabilities, which need no clipping
  bars <- ggplot2::fortify(map, type = "components", form = "bars")
  bars <- bars[bars$variable == "colour", ]
  bars <- bars[!duplicated(bars$group), ]
  expect_equal(
    bars$value, probabilities[cbind(bars$unit, match(bars$level, levels))]
  )
  # one plane per level
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  smooth <- naive_images(map, nodes$latent)[, 4:6]
  props <- ggplot2::fortify(map,
    type = "components", variables = "colour", form = "props"
  )
  in_cells <- ggplot2::fortify(map,
    type = "components", variables = "colour", form = c("cells", "props")
  )
  labels <- paste0("colour: ", levels)
  for (k in 1:3) {
    level <- props[props$variable == labels[k], ]
    expect_equal(level$value, unname(smooth[, k]), tolerance = 1e-10)
    expect_equal(unit_rows(in_cells, labels[k])$value, probabilities[, k])
  }
})

test_that("a factor of a single level is drawn", {
  data <- multinomial_data()
  data$constant <- factor("a")
  map <- multinomial_gtm(data)
  planes <- ggplot2::fortify(map, type = "components", form = "cells")
  constant <- unit_rows(planes, "constant")
  expect_identical(unique(constant$level), "a")
  expect_equal(constant$value, rep(1, 30))
  # no variance to explain
  expect_true(all(is.na(constant$r_squared)))
})

test_that("a generalised GTM is drawn on every structure", {
  skip_if_not_installed("patchwork")
  data <- multinomial_data()
  grids <- gtm_grids()
  for (name in c("cylinder", "torus", "sphere")) {
    map <- suppressWarnings(multinomial_gtm(data, grid = grids[[name]]))
    planes <- ggplot2::fortify(map, type = "components")
    colour <- planes[planes$variable == "colour", ]
    inside <- !is.na(colour$value)
    expect_true(all(colour$level[inside] %in% c("red", "blue", "green")))
    expect_true(all(colour$value[inside] > 1 / 3 & colour$value[inside] <= 1))
    plot <- ggplot2::autoplot(map, type = "components")
    expect_s3_class(plot, "patchwork")
    expect_no_error(ggplot2::ggplot_build(plot[[4]]))
    surface <- ggplot2::fortify(map, type = "magnification")
    expect_true(all(surface$magnification > 0, na.rm = TRUE))
  }
})

test_that("the other displays of a generalised GTM use its geometry", {
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  grid <- map$model$grid
  # the magnification factors of the display are those of the Fisher metric
  surface <- ggplot2::fortify(map, type = "magnification")
  nodes <- surface_grid(grid, magnification_nodes(grid))
  expect_equal(
    surface$magnification, magnification_at(map, nodes$latent)
  )
  # the posterior means and the responsibilities of an observation
  means <- ggplot2::fortify(map, type = "means")
  expect_equal(
    as.matrix(means[c("x", "y")]), as.matrix(posterior_means(map)),
    ignore_attr = TRUE
  )
  for (type in c("mass", "prototypes", "training")) {
    expect_s3_class(ggplot2::autoplot(map, type = type), "ggplot")
  }
  # the projection needs distances between the observations, which the
  # model does not define
  expect_snapshot(ggplot2::autoplot(map, type = "projection"), error = TRUE)
  expect_error(
    ggplot2::fortify(map, type = "projection"),
    class = "yasomi_error_unsupported"
  )
  # a GTM of coded factors has it
  coded <- without_coarse_warning(
    fit(update(map$model, factors = "balanced"), data)
  )
  expect_s3_class(ggplot2::autoplot(coded, type = "projection"), "ggplot")
  expect_s3_class(
    ggplot2::autoplot(map, type = "responsibilities", observation = 3),
    "ggplot"
  )
})

test_that("the interactive displays draw a generalised GTM", {
  skip_if_not_installed("patchwork")
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  size <- map$model$grid$size
  levels <- c("red", "blue", "green")
  probabilities <- unname(map$prototypes[, 4:6])
  best <- max.col(probabilities, "first")
  main <- paste0(
    "colour: ", levels[best], "</b> (",
    round(100 * probabilities[cbind(1:30, best)]), "%)"
  )
  if (rlang::is_installed("ggiraph")) {
    plot <- som_girafe(map, type = "components", ggplot = TRUE)
    expect_s3_class(plot, "patchwork")
    tooltips <- unit_tooltips(hover_data(plot[[4]]), size)
    expect_true(all(mapply(grepl, main, tooltips, fixed = TRUE)))
    expect_s3_class(som_girafe(map), "girafe")
    expect_error(
      som_girafe(map, type = "projection"),
      class = "yasomi_error_unsupported"
    )
  }
  if (rlang::is_installed("plotly")) {
    figure <- som_plotly(map, type = "components")
    labels <- vapply(
      figure$x$layout$updatemenus[[1]]$buttons, `[[`, "", "label"
    )
    expect_identical(labels, c("x", "y", "z", "colour", "shape"))
    expect_no_warning(plotly::plotly_build(figure))
    expect_no_warning(
      plotly::plotly_build(som_plotly(map, type = "magnification"))
    )
    expect_no_warning(plotly::plotly_build(som_plotly(map)))
    expect_error(
      som_plotly(map, type = "projection"),
      class = "yasomi_error_unsupported"
    )
  }
})

test_that("the planes of a generalised GTM are drawn", {
  skip_if_not_installed("vdiffr")
  skip_if_not_installed("patchwork")
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  vdiffr::expect_doppelganger(
    "generalised gtm planes in cells",
    ggplot2::autoplot(map,
      type = "components", variables = c("y", "colour", "shape"),
      form = "cells"
    )
  )
  vdiffr::expect_doppelganger(
    "generalised gtm bars",
    ggplot2::autoplot(map,
      type = "components", variables = c("colour", "shape"),
      form = c("cells", "bars")
    )
  )
  # filled contours (see test-gtm-autoplot.R)
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "generalised gtm planes",
    ggplot2::autoplot(map, type = "components")
  )
  vdiffr::expect_doppelganger(
    "generalised gtm magnification",
    ggplot2::autoplot(map, type = "magnification")
  )
})
