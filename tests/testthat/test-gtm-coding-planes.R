# The component planes of a GTM fitted with factors (#226): one plane per
# variable, a factor through the proportions of its levels given by the
# mapping, against naive versions; the interactive displays and vdiffr
# snapshots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples draw the displays there.
skip_on_cran()
skip_if_not_installed("ggplot2")

#' A GTM of the mixed data of the tests of the coding
#' @noRd
planes_gtm <- function(data, ..., grid = som_grid(6, 5, topology = "hexagonal"),
                       formula = NULL, weights = NULL) {
  model <- gtm_model(grid, scaling = "unit_variance")
  without_coarse_warning(
    fit(model, data, formula = formula, weights = weights, ...)
  )
}

#' The mixed data with the variables of the tests of the planes
#' @noRd
planes_data <- function() {
  mixed_data()[c("x", "y", "colour", "shape")]
}

#' The mapping of a flat GTM at latent points, from the definition of its
#' basis functions, with the scaling of the columns undone
#' @noRd
naive_mapping <- function(map, points, columns) {
  mapped <- t(apply(points, 1, function(x) {
    mapped_point(map$model, map$mapping, x)
  }))[, columns, drop = FALSE]
  unname(sweep(
    sweep(mapped, 2, map$scaling$scale[columns], "*"),
    2, map$scaling$centre[columns], "+"
  ))
}

#' The share of the variance of columns of a GTM explained together by the
#' reconstructions of the observations, column by column
#' @noRd
naive_pooled_r_squared <- function(map, columns) {
  rebuilt <- unname(responsibilities(map)) %*% map$prototypes
  w <- map$weights %||% rep(1, nrow(rebuilt))
  residual <- 0
  total <- 0
  for (j in columns) {
    observed <- !is.na(map$data[, j])
    x <- map$data[observed, j]
    centre <- stats::weighted.mean(x, w[observed])
    residual <- residual + sum(w[observed] * (x - rebuilt[observed, j])^2)
    total <- total + sum(w[observed] * (x - centre)^2)
  }
  1 - residual / total
}

#' The rows of the first vertex of each unit of a plane of cells, by unit
#' @noRd
unit_rows <- function(data, label) {
  piece <- data[data$variable == label, ]
  first <- piece[!duplicated(piece$unit), ]
  first[order(first$unit), ]
}

test_that("a GTM with factors draws one plane per variable", {
  data <- planes_data()
  weights <- rep(c(1, 2, 1), length.out = nrow(data))
  map <- planes_gtm(data, weights = weights)
  planes <- ggplot2::fortify(map, type = "components")
  expect_identical(levels(planes$variable), c("x", "y", "colour", "shape"))
  expect_identical(
    tapply(planes$kind, planes$variable, unique),
    array(c("value", "value", "main", "main"),
      dimnames = list(c("x", "y", "colour", "shape"))
    )
  )
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  # a numerical variable is the mapping, in the units of the map
  x <- planes[planes$variable == "x", ]
  expect_equal(x$x, nodes$positions[, 1])
  expect_equal(x$y, nodes$positions[, 2])
  expect_equal(
    x$value,
    unname(t(apply(nodes$latent, 1, function(point) {
      mapped_point(map$model, map$mapping, point)
    }))[, 1]),
    tolerance = 1e-10
  )
  expect_equal(unique(x$r_squared), naive_pooled_r_squared(map, 1))
  # a factor is its main level, from the proportions of the mapping
  levels <- c("red", "blue", "green")
  columns <- 3:5
  proportions <- naive_mapping(map, nodes$latent, columns)
  expect_equal(rowSums(proportions), rep(1, nrow(proportions)))
  colour <- planes[planes$variable == "colour", ]
  expect_identical(colour$level, levels[max.col(proportions, "first")])
  expect_equal(
    colour$value, pmin(pmax(apply(proportions, 1, max), 0), 1),
    tolerance = 1e-10
  )
  expect_true(all(is.na(colour$unit)))
  expect_equal(
    unique(colour$r_squared), naive_pooled_r_squared(map, columns)
  )
  expect_equal(colour$density, x$density)
  # the variables of the data, by name or by index
  some <- ggplot2::fortify(map, type = "components", variables = c("shape", "x"))
  expect_identical(levels(some$variable), c("shape", "x"))
  expect_equal(
    some[some$variable == "shape", "value"],
    planes[planes$variable == "shape", "value"]
  )
  third <- ggplot2::fortify(map, type = "components", variables = 3)
  expect_identical(levels(third$variable), "colour")
  expect_snapshot(error = TRUE, {
    ggplot2::fortify(map, type = "components", variables = "colour_red")
  })
  # the same planes by a formula
  chosen <- ggplot2::fortify(map,
    type = "components", planes = ~ x + y + colour + shape
  )
  expect_equal(chosen, planes)
})

test_that("the factors of a GTM are drawn in cells, bars and levels", {
  data <- planes_data()
  map <- planes_gtm(data)
  levels <- c("red", "blue", "green")
  proportions <- as.matrix(tidy(map)[paste0("colour_", levels)])
  clipped <- pmin(pmax(proportions, 0), 1)
  # the main level of each unit
  cells <- ggplot2::fortify(map, type = "components", form = "cells")
  main <- unit_rows(cells, "colour")
  expect_identical(main$kind, rep("main", 30))
  expect_identical(main$level, levels[max.col(proportions, "first")])
  expect_equal(
    main$value, unname(clipped[cbind(1:30, max.col(proportions, "first"))])
  )
  expect_equal(
    unit_rows(cells, "y")$value, unname(map$prototypes[, "y"])
  )
  # bars of the proportions, clipped to [0, 1]
  for (form in list("bars", c("cells", "bars"))) {
    bars <- ggplot2::fortify(map, type = "components", form = form)
    bars <- bars[bars$variable == "colour", ]
    expect_identical(unique(bars$kind), "bars")
    bars <- bars[!duplicated(bars$group), ]
    expect_equal(
      bars$value, unname(clipped[cbind(bars$unit, match(bars$level, levels))])
    )
    expect_equal(
      unique(bars$r_squared), naive_pooled_r_squared(map, 3:5)
    )
  }
  # one plane per level, as the mapping gives it
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  smooth <- naive_mapping(map, nodes$latent, 3:5)
  props <- ggplot2::fortify(map,
    type = "components", variables = "colour", form = "props"
  )
  labels <- paste0("colour: ", levels)
  expect_identical(levels(props$variable), labels)
  in_cells <- ggplot2::fortify(map,
    type = "components", variables = "colour", form = c("cells", "props")
  )
  for (k in 1:3) {
    level <- props[props$variable == labels[k], ]
    expect_identical(unique(level$kind), "value")
    expect_equal(level$value, smooth[, k], tolerance = 1e-10)
    expect_equal(
      unique(level$r_squared), naive_pooled_r_squared(map, 2 + k)
    )
    expect_equal(
      unit_rows(in_cells, labels[k])$value, unname(proportions[, k])
    )
  }
})

test_that("the planes of a GTM mix its factors and other properties", {
  skip_if_not_installed("patchwork")
  data <- planes_data()
  map <- planes_gtm(data)
  others <- data.frame(
    other = factor(rep(c("a", "b", "c", "b", "a"), length.out = nrow(data))),
    ratio = data$x / (3 + data$y)
  )
  mixed <- ggplot2::fortify(map, cbind(data, others),
    type = "components", planes = ~ colour + other + ratio + shape + x
  )
  expect_identical(
    levels(mixed$variable), c("colour", "other", "ratio", "shape", "x")
  )
  variables <- ggplot2::fortify(map, type = "components")
  alone <- ggplot2::fortify(map, others,
    type = "components", planes = ~ other + ratio
  )
  columns <- c("x", "y", "kind", "value", "level", "r_squared")
  for (name in c("colour", "shape", "x")) {
    expect_equal(
      mixed[mixed$variable == name, columns],
      variables[variables$variable == name, columns],
      ignore_attr = TRUE
    )
  }
  for (name in c("other", "ratio")) {
    expect_equal(
      mixed[mixed$variable == name, columns],
      alone[alone$variable == name, columns],
      ignore_attr = TRUE
    )
  }
  # a factor of the data that is not a training variable has no R squared
  expect_true(all(is.na(mixed$r_squared[mixed$variable == "other"])))
  expect_s3_class(
    ggplot2::autoplot(map,
      type = "components", data = cbind(data, others),
      planes = ~ colour + other + ratio + shape + x
    ),
    "patchwork"
  )
  # new observations do not change the planes of the variables
  expect_warning(
    with_new <- ggplot2::fortify(map,
      type = "components", new_data = data[1:10, ]
    ),
    class = "yasomi_warning_unused_argument"
  )
  expect_equal(with_new, variables)
})

test_that("a variable of several columns has one plane per column", {
  data <- planes_data()
  map <- planes_gtm(data, formula = ~ poly(x, 2) + colour)
  planes <- ggplot2::fortify(map, type = "components")
  expect_identical(
    levels(planes$variable), c("poly(x, 2)1", "poly(x, 2)2", "colour")
  )
  expect_identical(
    unique(planes$kind[planes$variable == "poly(x, 2)2"]), "value"
  )
  second <- ggplot2::fortify(map,
    type = "components", variables = "poly(x, 2)", form = "cells"
  )
  expect_identical(levels(second$variable), c("poly(x, 2)1", "poly(x, 2)2"))
  expect_equal(
    unit_rows(second, "poly(x, 2)2")$value,
    unname(map$prototypes[, "poly(x, 2)2"])
  )
})

test_that("the planes of the factors are drawn on every structure", {
  skip_if_not_installed("patchwork")
  data <- planes_data()
  grids <- gtm_grids()
  for (name in c("cylinder", "torus", "sphere")) {
    map <- planes_gtm(data, grid = grids[[name]])
    planes <- ggplot2::fortify(map, type = "components")
    colour <- planes[planes$variable == "colour", ]
    inside <- !is.na(colour$value)
    expect_true(all(colour$level[inside] %in% c("red", "blue", "green")))
    expect_true(all(colour$value[inside] >= 0 & colour$value[inside] <= 1))
    plot <- ggplot2::autoplot(map, type = "components")
    expect_s3_class(plot, "patchwork")
    expect_no_error(ggplot2::ggplot_build(plot[[3]]))
  }
})

test_that("the planes of the factors do without the data", {
  data <- planes_data()
  data$constant <- factor("a")
  map <- planes_gtm(data)
  planes <- ggplot2::fortify(map, type = "components", form = "cells")
  # a factor of a single level has no variance to explain
  expect_true(all(is.na(planes$r_squared[planes$variable == "constant"])))
  expect_identical(unique(unit_rows(planes, "constant")$level), "a")
  bare <- planes_gtm(data, keep_data = FALSE)
  without <- ggplot2::fortify(bare, type = "components", form = "cells")
  expect_true(all(is.na(without$r_squared)))
  expect_null(without$density)
  columns <- c("unit", "variable", "kind", "value", "level")
  expect_equal(without[columns], planes[columns])
})

test_that("som_girafe() draws the planes of a GTM with factors", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("patchwork")
  data <- planes_data()
  map <- planes_gtm(data)
  size <- map$model$grid$size
  levels <- c("red", "blue", "green")
  proportions <- as.matrix(tidy(map)[paste0("colour_", levels)])
  best <- max.col(proportions, "first")
  shares <- round(100 * pmin(pmax(proportions[cbind(1:30, best)], 0), 1))
  main <- paste0("colour: ", levels[best], "</b> (", shares, "%)")
  for (form in list(c("smooth", "cells"), "cells")) {
    plot <- som_girafe(map, type = "components", form = form, ggplot = TRUE)
    expect_s3_class(plot, "patchwork")
    tooltips <- unit_tooltips(hover_data(plot[[3]]), size)
    expect_true(all(mapply(grepl, main, tooltips, fixed = TRUE)))
    numerical <- unit_tooltips(hover_data(plot[[2]]), size)
    expect_true(all(mapply(grepl,
      paste0("y: ", format_values(map$prototypes[, "y"])), numerical,
      fixed = TRUE
    )))
  }
  # the bars of the proportions, as percentages
  plot <- som_girafe(map,
    type = "components", variables = "colour", form = "bars", ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  percent <- round(100 * pmin(pmax(proportions, 0), 1))
  text <- vapply(seq_len(size), function(unit) {
    shown <- percent[unit, ] > 0
    paste(levels[shown], paste0(percent[unit, shown], "%"), collapse = ", ")
  }, "")
  expect_true(all(mapply(grepl, text, tooltips, fixed = TRUE)))
})

test_that("som_plotly() draws the planes of a GTM with factors in cells", {
  skip_if_not_installed("plotly")
  data <- planes_data()
  map <- planes_gtm(data)
  figure <- som_plotly(map, type = "components")
  labels <- vapply(
    figure$x$layout$updatemenus[[1]]$buttons, `[[`, "", "label"
  )
  expect_identical(labels, c("x", "y", "colour", "shape"))
  cells <- som_plotly(map, type = "components", form = "cells")
  expect_identical(figure$x$data, cells$x$data)
  expect_no_warning(plotly::plotly_build(figure))
  # the numerical variables alone are smooth, as those of a formula
  numerical <- som_plotly(map, type = "components", variables = c("x", "y"))
  expect_identical(numerical$x$data[[1]]$type, "heatmap")
  chosen <- som_plotly(map, type = "components", planes = ~ x + y)
  expect_identical(chosen$x$data[[1]]$type, "heatmap")
  expect_snapshot(error = TRUE, {
    som_plotly(map, type = "components", form = "smooth")
  })
})

test_that("the planes of a GTM with factors are drawn", {
  skip_if_not_installed("vdiffr")
  skip_if_not_installed("patchwork")
  data <- planes_data()
  map <- planes_gtm(data)
  vdiffr::expect_doppelganger(
    "gtm factor planes in cells",
    ggplot2::autoplot(map,
      type = "components", variables = c("y", "colour", "shape"),
      form = "cells"
    )
  )
  vdiffr::expect_doppelganger(
    "gtm factor bars",
    ggplot2::autoplot(map,
      type = "components", variables = c("colour", "shape"),
      form = c("cells", "bars")
    )
  )
  # filled contours (see test-gtm-autoplot.R)
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "gtm factor planes",
    ggplot2::autoplot(map, type = "components")
  )
})
