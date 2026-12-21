## Sharing the scales of several plots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## the trained limits of the scale of an aesthetic of a plot
trained_limits <- function(plot, aesthetic = "fill") {
  built <- ggplot2::ggplot_build(plot)
  built$plot$scales$get_scales(aesthetic)$get_limits()
}

test_that("share_scales() gives the plots the same limits", {
  skip_if_not_installed("ggplot2")
  small <- fit_reference_map("numeric")
  large <- fit(
    som_model(som_grid(6, 5, topology = "hexagonal")),
    reference_data()$train
  )
  plots <- list(
    small = ggplot2::autoplot(small, type = "u_matrix", form = "full"),
    large = ggplot2::autoplot(large, type = "u_matrix", form = "full")
  )
  ranges <- lapply(plots, trained_limits)
  expect_no_message(shared <- share_scales(plots))
  expect_named(shared, c("small", "large"))
  for (plot in shared) {
    expect_equal(trained_limits(plot), range(unlist(ranges)))
  }
  # identical legends, which patchwork collects
  expect_identical(
    ggplot2::get_guide_data(shared$small, "fill"),
    ggplot2::get_guide_data(shared$large, "fill")
  )
  # the plots given are unchanged
  expect_identical(lapply(plots, trained_limits), ranges)
  # the scale of each display is kept: the greys under the observations
  values <- seq_along(small$unit)
  greys <- list(
    ggplot2::autoplot(small, type = "u_matrix", values = values),
    ggplot2::autoplot(large, type = "u_matrix", values = seq_along(large$unit))
  )
  shared <- share_scales(greys)
  fills <- ggplot2::layer_data(shared[[1]], 1)$fill
  rgb <- grDevices::col2rgb(fills)
  expect_true(all(rgb[1, ] == rgb[2, ] & rgb[2, ] == rgb[3, ]))
  # the colours of the observations too
  expect_equal(
    trained_limits(shared[[2]], "colour"),
    c(1, length(large$unit))
  )
  # limits imposed, "color" understood
  shared <- share_scales(plots, limits = list(fill = c(0, 5)))
  expect_equal(trained_limits(shared$large), c(0, 5))
  shared <- share_scales(greys, aesthetics = "color")
  expect_equal(trained_limits(shared[[1]], "colour"), c(1, length(large$unit)))
  expect_equal(trained_limits(shared[[1]]), trained_limits(greys[[1]]))
})

test_that("share_scales() shares the limits in the units of the data", {
  skip_if_not_installed("ggplot2")
  frame <- data.frame(x = 1:3, y = 1:3)
  logged <- ggplot2::ggplot(frame, ggplot2::aes(x, y, fill = c(1, 10, 100))) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_continuous(transform = "log10")
  plain <- ggplot2::ggplot(frame, ggplot2::aes(x, y, fill = c(5, 50, 500))) +
    ggplot2::geom_tile()
  shared <- share_scales(list(logged, plain))
  # the trained limits of a transformed scale are transformed
  expect_equal(trained_limits(shared[[1]]), log10(c(1, 500)))
  expect_equal(trained_limits(shared[[2]]), c(1, 500))
  shared <- share_scales(list(logged, plain), limits = list(fill = c(1, 1e3)))
  expect_equal(trained_limits(shared[[1]]), c(0, 3))
  expect_equal(trained_limits(shared[[2]]), c(1, 1e3))
})

test_that("share_scales() joins the levels of factors", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  size <- map$model$grid$size
  plots <- list(
    ggplot2::autoplot(map, fill = factor(rep(c("a", "b"), length.out = size))),
    ggplot2::autoplot(map, fill = factor(rep(c("c", "a"), length.out = size)))
  )
  expect_no_warning(shared <- share_scales(plots))
  for (plot in shared) {
    expect_identical(trained_limits(plot), c("a", "b", "c"))
  }
  # the same colour for the same level
  level_colours <- function(plot) {
    data <- ggplot2::get_guide_data(plot, "fill")
    stats::setNames(data$fill, data$.value)
  }
  expect_identical(level_colours(shared[[1]]), level_colours(shared[[2]]))
  # a plot without the aesthetic is left as it is
  plain <- ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
    ggplot2::geom_point()
  shared <- share_scales(list(plots[[1]], plain))
  expect_identical(shared[[2]], plain)
})

test_that("share_scales() leaves the bands of filled contours", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  large <- fit(
    som_model(som_grid(6, 5, topology = "hexagonal")),
    reference_data()$train
  )
  smooth <- list(
    ggplot2::autoplot(map, type = "u_matrix", form = "smooth"),
    ggplot2::autoplot(large, type = "u_matrix", form = "smooth")
  )
  expect_snapshot(shared <- share_scales(smooth))
  expect_identical(shared, smooth)
  # the same bands can be shared
  same <- list(smooth[[1]], smooth[[1]])
  expect_no_warning(share_scales(same))
})

test_that("share_scales() checks its arguments", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  hits <- ggplot2::autoplot(map)
  filled <- ggplot2::autoplot(map, fill = seq_len(map$model$grid$size))
  factors <- ggplot2::autoplot(map, fill = rep(c("a", "b"), 6))
  expect_snapshot(
    {
      share_scales(hits)
      share_scales(list(hits, 1, "a"))
      share_scales(list(hits), aesthetics = 1)
      share_scales(list(hits), limits = c(0, 1))
      share_scales(list(filled, factors))
    },
    error = TRUE
  )
})
