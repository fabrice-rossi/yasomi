# The display of the saliencies of the variables of a GTM (#229): its
# data, its interactive versions and vdiffr snapshots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples draw the displays there.
skip_on_cran()
skip_if_not_installed("ggplot2")

test_that("the display of the saliencies draws them and their history", {
  data <- saliency_data()
  map <- saliency_gtm(data)
  bars <- ggplot2::fortify(map, type = "saliency")
  expect_named(bars, c("variable", "saliency", "explained"))
  expect_identical(levels(bars$variable), colnames(data))
  expect_identical(bars$saliency, unname(map$saliency))
  expect_equal(
    bars$explained,
    ifelse(map$saliency == 0, NA, 1 - map$variances / map$common$variance),
    ignore_attr = TRUE
  )
  expect_identical(
    ggplot2::fortify(map, type = "saliency", form = "bars"), bars
  )
  expect_identical(
    ggplot2::fortify(map, type = "saliency", form = "explained"), bars
  )
  history <- ggplot2::fortify(map, type = "saliency", form = "history")
  steps <- nrow(map$trace)
  expect_named(history, c("iteration", "variable", "saliency"))
  expect_identical(nrow(history), 5L * steps)
  expect_identical(history$iteration, rep(map$trace$iteration, 5))
  expect_identical(
    history$saliency[history$variable == "c"],
    unname(map$saliency_history[, "c"])
  )
  # the bars are those of the saliencies, the most salient at the top
  plot <- ggplot2::autoplot(map, type = "saliency")
  built <- ggplot2::layer_data(plot)
  expect_setequal(built$x, map$saliency)
  expect_identical(plot$labels$x, "saliency")
  # the variables that the map leaves out have a line and no bar
  plot <- ggplot2::autoplot(map, type = "saliency", form = "explained")
  built <- ggplot2::layer_data(plot)
  expect_setequal(built$x, bars$explained)
  expect_identical(
    is.na(built$x[order(built$y)]), c(TRUE, FALSE, FALSE, FALSE, FALSE)
  )
  lines <- ggplot2::autoplot(map, type = "saliency", form = "history")
  expect_identical(nrow(ggplot2::layer_data(lines)), 5L * steps)
  expect_error(
    ggplot2::autoplot(map, type = "saliency", form = "cells"),
    "should be one of"
  )
  # an option of another display
  expect_warning(
    ggplot2::autoplot(map, type = "saliency", fade = TRUE), "fade"
  )
})

test_that("given saliencies are drawn by the shares explained", {
  map <- saliency_gtm(saliency = gtm_saliency(1))
  plot <- ggplot2::autoplot(map, type = "saliency")
  expect_identical(plot$labels$x, "share of the variance explained")
  expect_setequal(
    ggplot2::layer_data(plot)$x, 1 - map$variances / map$common$variance
  )
  expect_identical(
    ggplot2::autoplot(map, type = "saliency", form = "bars")$labels$x,
    "saliency"
  )
})

test_that("a GTM without saliencies has no display of them", {
  map <- saliency_gtm(saliency = FALSE)
  expect_error(
    ggplot2::autoplot(map, type = "saliency"),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    ggplot2::fortify(map, type = "saliency"),
    class = "yasomi_error_unsupported"
  )
})

test_that("the interactive displays draw the saliencies", {
  map <- saliency_gtm()
  skip_if_not_installed("plotly")
  figure <- som_plotly(map, type = "saliency")
  expect_s3_class(figure, "plotly")
  built <- plotly::plotly_build(figure)
  expect_identical(length(built$x$data[[1]]$x), 5L)
  skip_if_not_installed("ggiraph")
  expect_s3_class(som_girafe(map, type = "saliency"), "girafe")
  plot <- som_girafe(map, type = "saliency", form = "history", ggplot = TRUE)
  expect_identical(
    length(plot$layers),
    length(ggplot2::autoplot(map, type = "saliency", form = "history")$layers)
  )
})

test_that("the displays of a GTM with saliencies are drawn", {
  skip_if_not_installed("vdiffr")
  map <- saliency_gtm(saliency_data(400))
  vdiffr::expect_doppelganger(
    "gtm saliencies", ggplot2::autoplot(map, type = "saliency")
  )
  vdiffr::expect_doppelganger(
    "gtm saliencies explained",
    ggplot2::autoplot(map, type = "saliency", form = "explained")
  )
  variance <- saliency_gtm(saliency_data(400), saliency = gtm_saliency(1))
  vdiffr::expect_doppelganger(
    "gtm variance per variable", ggplot2::autoplot(variance, type = "saliency")
  )
  # filled contours (see test-gtm-autoplot.R)
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "gtm saliency magnification",
    ggplot2::autoplot(map, type = "magnification")
  )
})
