# The component planes of a GTM chosen by a formula (#157): the property
# and class landscapes against naive versions, the other structures, the
# errors, the interactive displays and vdiffr snapshots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples draw the displays there.
skip_on_cran()
skip_if_not_installed("ggplot2")

#' Variables of the observations of gtm_data(): their species, a ratio and
#' a variable with missing values
#' @noRd
plane_data <- function() {
  rows <- seq(1, 150, by = 3)
  data.frame(
    species = iris$Species[rows],
    ratio = iris$Petal.Width[rows] / iris$Petal.Length[rows],
    missing = replace(iris$Sepal.Length[rows], c(2, 17, 40), NA)
  )
}

#' The weighted sums of values at the units, and the sums of the weights,
#' from the responsibilities, observation by observation
#' @noRd
naive_unit_sums <- function(map, values) {
  r <- unname(responsibilities(map))
  w <- map$weights %||% rep(1, nrow(r))
  sums <- matrix(0, ncol(r), 2)
  for (n in seq_len(nrow(r))) {
    if (!is.na(values[n])) {
      sums[, 1] <- sums[, 1] + w[n] * r[n, ] * values[n]
      sums[, 2] <- sums[, 2] + w[n] * r[n, ]
    }
  }
  sums
}

#' The share of the variance of values explained by a GTM, each observation
#' predicted by the landscape of the others (the units whose sums without
#' it are below 1e-8 of their totals left out)
#' @noRd
naive_loo_r_squared <- function(map, values) {
  r <- unname(responsibilities(map))
  w <- map$weights %||% rep(1, nrow(r))
  all <- naive_unit_sums(map, values)
  kept <- which(!is.na(values))
  predicted <- vapply(kept, function(n) {
    without <- naive_unit_sums(map, replace(values, n, NA))
    usable <- without[, 2] > 1e-8 * all[, 2]
    means <- without[usable, 1] / without[usable, 2]
    sum(r[n, usable] * means) / sum(r[n, usable])
  }, numeric(1))
  x <- values[kept]
  centre <- weighted.mean(x, w[kept])
  1 - sum(w[kept] * (x - predicted)^2) / sum(w[kept] * (x - centre)^2)
}

#' The posterior counts of the levels of a factor at the units
#' @noRd
naive_level_counts <- function(map, f) {
  r <- unname(responsibilities(map))
  w <- map$weights %||% rep(1, nrow(r))
  sapply(levels(f), function(level) colSums(w * r * (f == level)))
}

#' The values of the units of a plane of cells
#' @noRd
cell_values <- function(data, label) {
  piece <- data[data$variable == label, ]
  first <- piece[!duplicated(piece$unit), ]
  first$value[order(first$unit)]
}

test_that("the planes of properties are means weighted by the responsibilities", {
  X <- gtm_data()
  data <- plane_data()
  weights <- rep(1:2, length.out = nrow(X))
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X,
    weights = weights
  )
  cells <- ggplot2::fortify(map, data,
    type = "components", planes = ~ ratio + missing, form = "cells"
  )
  expect_identical(levels(cells$variable), c("ratio", "missing"))
  for (name in c("ratio", "missing")) {
    sums <- naive_unit_sums(map, data[[name]])
    expect_equal(cell_values(cells, name), sums[, 1] / sums[, 2])
  }
  # the share of the variance explained, each observation predicted by
  # the values of the units computed without it
  for (name in c("ratio", "missing")) {
    values <- data[[name]]
    expect_equal(
      unique(cells$r_squared[cells$variable == name]),
      naive_loo_r_squared(map, values)
    )
  }
  # smooth: the ratio of the weighted sums smoothed at the nodes
  smooth <- ggplot2::fortify(map, data, type = "components", planes = ~ratio)
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  smoothed <- naive_smooth(
    map, naive_unit_sums(map, data$ratio), nodes$latent, 0.5
  )
  expect_equal(smooth$x, nodes$positions[, 1])
  expect_equal(smooth$y, nodes$positions[, 2])
  expect_equal(smooth$value, smoothed[, 1] / smoothed[, 2])
  expect_true(all(is.na(smooth$unit)))
  expect_identical(unique(smooth$kind), "value")
  # a training variable is the mapping, as in the component planes
  both <- ggplot2::fortify(map, data,
    type = "components", planes = ~ Sepal.Length + ratio
  )
  plain <- ggplot2::fortify(map, type = "components", variables = "Sepal.Length")
  expect_equal(both$value[both$variable == "Sepal.Length"], plain$value)
  expect_equal(both$density[both$variable == "Sepal.Length"], plain$density)
  expect_equal(
    unique(both$r_squared[both$variable == "Sepal.Length"]),
    unique(plain$r_squared)
  )
  expect_equal(
    both$density[both$variable == "ratio"],
    plain$density
  )
  # random values are not explained, constant values have no variance
  withr::local_seed(1)
  random <- ggplot2::fortify(map, data.frame(noise = rnorm(nrow(X))),
    type = "components", planes = ~ noise + I(noise * 0), form = "cells"
  )
  expect_lt(random$r_squared[random$variable == "noise"][1], 0)
  expect_true(all(is.na(random$r_squared[random$variable != "noise"])))
  # without the fade
  expect_null(ggplot2::fortify(map, data,
    type = "components", planes = ~ratio, fade = FALSE
  )$density)
})

test_that("the planes of a factor come from its posterior counts", {
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  counts <- naive_level_counts(map, data$species)
  levels <- levels(data$species)
  cells <- ggplot2::fortify(map, data,
    type = "components", planes = ~ species + bars(species), form = "cells"
  )
  main <- cells[cells$kind == "main", ]
  main <- main[!duplicated(main$unit), ]
  main <- main[order(main$unit), ]
  expect_identical(main$level, levels[max.col(counts, "first")])
  expect_equal(main$value, apply(counts, 1, max) / rowSums(counts))
  bars <- cells[cells$kind == "bars", ]
  bars <- bars[!duplicated(bars$group), ]
  expect_equal(
    bars$value,
    unname(counts[cbind(bars$unit, match(bars$level, levels))])
  )
  props <- ggplot2::fortify(map, data,
    type = "components", planes = ~ props(species), form = "cells"
  )
  posterior <- ggplot2::fortify(map, data,
    type = "components", planes = ~ counts(species), form = "cells"
  )
  for (k in seq_along(levels)) {
    label <- paste0("species: ", levels[k])
    expect_equal(cell_values(props, label), counts[, k] / rowSums(counts))
    expect_equal(cell_values(posterior, label), unname(counts[, k]))
  }
  expect_true(all(is.na(props$r_squared)))
  # the form of a factor
  expect_identical(
    ggplot2::fortify(map, data,
      type = "components", planes = ~species, form = c("cells", "props")
    ),
    props
  )
  # smooth: the level of largest smoothed count at each node
  smooth <- ggplot2::fortify(map, data, type = "components", planes = ~species)
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  smoothed <- naive_smooth(map, counts, nodes$latent, 0.5)
  expect_identical(smooth$kind, rep("main", nrow(smoothed)))
  expect_identical(smooth$level, levels[max.col(smoothed, "first")])
  expect_equal(smooth$value, apply(smoothed, 1, max) / rowSums(smoothed))
  expect_true(all(is.na(smooth$r_squared)))
  main <- ggplot2::fortify(map, data,
    type = "components", planes = ~ main(species)
  )
  expect_identical(levels(main$variable), "main(species)")
  columns <- setdiff(names(smooth), "variable")
  expect_equal(main[columns], smooth[columns])
})

test_that("the planes of a factor can rebalance its levels", {
  X <- gtm_data()
  data <- plane_data()
  data$group <- factor(ifelse(data$species == "setosa", "setosa", "other"))
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  counts <- naive_level_counts(map, data$group)
  totals <- colSums(counts)
  balanced <- sweep(counts, 2L, mean(totals) / totals, "*")
  levels <- levels(data$group)
  cells <- ggplot2::fortify(map, data,
    type = "components", form = "cells",
    planes = ~ main(group, balanced = TRUE) + props(group, balanced = TRUE)
  )
  main <- cells[cells$kind == "main", ]
  main <- main[!duplicated(main$unit), ]
  main <- main[order(main$unit), ]
  expect_identical(main$level, levels[max.col(balanced, "first")])
  expect_equal(main$value, apply(balanced, 1, max) / rowSums(balanced))
  for (k in seq_along(levels)) {
    label <- paste0("group: ", levels[k], " (balanced)")
    expect_equal(cell_values(cells, label), balanced[, k] / rowSums(balanced))
  }
  # smooth: the level of largest smoothed balanced count at each node
  smooth <- ggplot2::fortify(map, data,
    type = "components", planes = ~ main(group, balanced = TRUE)
  )
  grid <- map$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  smoothed <- naive_smooth(map, balanced, nodes$latent, 0.5)
  expect_identical(smooth$level, levels[max.col(smoothed, "first")])
  expect_equal(smooth$value, apply(smoothed, 1, max) / rowSums(smoothed))
  # the rare level takes more of the map
  raw <- ggplot2::fortify(map, data,
    type = "components", planes = ~ main(group)
  )
  expect_gt(mean(smooth$level == "setosa"), mean(raw$level == "setosa"))
})

test_that("the planes of a GTM describe new observations", {
  X <- gtm_data()
  data <- plane_data()
  train <- seq(1, 50, by = 2)
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X[train, ])
  new_data <- X[-train, ]
  described <- data[-train, ]
  r <- unname(responsibilities(map, new_data))
  # a property: the means weighted by the responsibilities of the new
  # observations; a factor: their posterior counts
  cells <- ggplot2::fortify(map, described,
    new_data = new_data, type = "components", form = "cells",
    planes = ~ ratio + counts(species)
  )
  sums <- crossprod(r, cbind(described$ratio, 1))
  expect_equal(cell_values(cells, "ratio"), sums[, 1] / sums[, 2])
  for (level in levels(described$species)) {
    expect_equal(
      cell_values(cells, paste0("species: ", level)),
      colSums(r * (described$species == level))
    )
  }
  # the fade follows the posterior mass of the new observations
  grid <- map$model$grid
  mass <- colSums(r)
  smoothed <- naive_smooth(map, matrix(mass), latent_points(grid), 1)
  first <- cells[cells$variable == "ratio", ]
  first <- first[!duplicated(first$unit), ]
  expect_equal(
    first$density[order(first$unit)], smoothed[, 1] / mean(mass)
  )
  # two collections stacked: their comparative landscape
  stacked <- rbind(X[train, ], new_data)
  collection <- factor(rep(c("training", "new"), c(length(train), 25)))
  compared <- ggplot2::fortify(map, data.frame(collection),
    new_data = stacked, type = "components", form = "cells",
    planes = ~ main(collection, balanced = TRUE)
  )
  r <- unname(responsibilities(map, stacked))
  counts <- sapply(levels(collection), function(level) {
    colSums(r * (collection == level))
  })
  counts <- sweep(counts, 2L, mean(colSums(counts)) / colSums(counts), "*")
  main <- compared[!duplicated(compared$unit), ]
  main <- main[order(main$unit), ]
  expect_identical(main$level, levels(collection)[max.col(counts, "first")])
  # the training variables are the mapping, whatever the new observations
  mapping <- ggplot2::fortify(map,
    new_data = new_data, type = "components", planes = ~Sepal.Length,
    fade = FALSE
  )
  expect_identical(
    mapping,
    ggplot2::fortify(map,
      type = "components", planes = ~Sepal.Length, fade = FALSE
    )
  )
  # the interactive displays
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("plotly")
  plot <- som_girafe(map,
    new_data = new_data, type = "components", data = described,
    planes = ~ratio, form = "cells", ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), grid$size)
  expect_true(all(mapply(grepl,
    paste0("ratio: ", format_values(sums[, 1] / sums[, 2])), tooltips,
    fixed = TRUE
  )))
  figure <- som_plotly(map,
    new_data = new_data, type = "components", data = described,
    planes = ~ratio
  )
  expect_no_warning(plotly::plotly_build(figure))
  expect_snapshot(error = TRUE, {
    ggplot2::fortify(map,
      new_data = new_data, type = "components", planes = ~ratio
    )
    ggplot2::fortify(map,
      new_data = new_data, type = "components", data = data,
      planes = ~ratio
    )
  })
  expect_warning(
    ggplot2::fortify(map, new_data = new_data, type = "components"),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("the planes of a relational GTM are those of the vector GTM", {
  X <- gtm_data()
  data <- plane_data()
  grid <- som_grid(6, 5, topology = "hexagonal")
  vector <- small_gtm(grid, X)
  relational <- small_gtm(grid, dist(X))
  for (form in list(c("smooth", "cells"), "cells")) {
    expect_equal(
      ggplot2::fortify(relational, data,
        type = "components", planes = ~ ratio + species, form = form
      ),
      ggplot2::fortify(vector, data,
        type = "components", planes = ~ ratio + species, form = form
      ),
      tolerance = 1e-6
    )
  }
  # the training data describe vector data only
  expect_error(
    ggplot2::fortify(relational, type = "components", planes = ~ratio),
    class = "yasomi_error_unsupported"
  )
})

test_that("the planes of a GTM are drawn on every structure", {
  X <- gtm_data()
  data <- plane_data()
  withr::local_pdf(NULL)
  for (grid in gtm_grids()) {
    map <- small_gtm(grid, X)
    planes <- ggplot2::fortify(map, data,
      type = "components", planes = ~ Sepal.Length + ratio + species
    )
    nodes <- surface_grid(grid, magnification_nodes(grid))
    expect_identical(nrow(planes), 3L * nrow(nodes$positions))
    if (is_sphere(grid)) {
      outside <- rep(!nodes$inside, 3)
      expect_true(all(is.na(planes$value[outside])))
      expect_true(all(is.na(planes$level[outside])))
      expect_true(all(is.na(planes$density[outside])))
      expect_false(anyNA(planes$value[!outside]))
    }
    expect_no_warning(print(ggplot2::autoplot(map,
      type = "components", data = data,
      planes = ~ Sepal.Length + ratio + species, borders = rep(1:2, length.out = grid$size)
    )))
    expect_no_warning(print(ggplot2::autoplot(map,
      type = "components", data = data,
      planes = ~ ratio + species + bars(species), form = "cells"
    )))
  }
})

test_that("the planes of a GTM handle rare and single levels", {
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  # a level of one observation among the setosa is the main level nowhere,
  # but stays in the legend
  data$rare <- replace(as.character(data$species), 1, "rare")
  data$single <- "all"
  planes <- ggplot2::fortify(map, data,
    type = "components", planes = ~ rare + single
  )
  expect_false("rare" %in% planes$level)
  expect_identical(unique(planes$level[planes$variable == "single"]), "all")
  expect_equal(unique(planes$value[planes$variable == "single"]), 1)
  withr::local_pdf(NULL)
  plot <- ggplot2::autoplot(map,
    type = "components", data = data, planes = ~ rare + single
  )
  built <- ggplot2::ggplot_build(plot[[1]])
  expect_true("rare" %in% built$plot$scales$get_scales("fill")$get_limits())
  # the bars of the factors beside smooth numerical planes, on a common
  # scale
  mixed <- ggplot2::fortify(map, data,
    type = "components", planes = ~ ratio + missing + bars(species),
    common_scale = TRUE
  )
  expect_true(all(is.na(mixed$unit[mixed$kind == "value"])))
  expect_false(anyNA(mixed$unit[mixed$kind == "bars"]))
  expect_no_warning(print(ggplot2::autoplot(map,
    type = "components", data = data,
    planes = ~ ratio + missing + bars(species), common_scale = TRUE
  )))
  # a unit without posterior counts has no bars in its tooltip
  tips <- gtm_plane_tips(list(list(
    kind = "bars", label = "f", levels = c("a", "b"),
    counts = rbind(c(0, 0), c(1, 1e-3)), legend = "f"
  )))
  expect_identical(tips[[1]]$value, c("", "<b>f:</b> a 1"))
})

test_that("the planes of a GTM are ordered by correlation in their places", {
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  planes <- ~ ratio + Sepal.Length + species + Petal.Length + Sepal.Width
  data_order <- ggplot2::fortify(map, data,
    type = "components", planes = planes, form = "cells"
  )
  numerical <- c("ratio", "Sepal.Length", "Petal.Length", "Sepal.Width")
  values <- sapply(numerical, function(label) {
    cell_values(data_order, label)
  })
  ordered <- numerical[correlation_order(values)]
  correlation <- ggplot2::fortify(map, data,
    type = "components", planes = planes, form = "cells",
    order = "correlation"
  )
  expect_identical(
    levels(correlation$variable),
    c(ordered[1:2], "species", ordered[3:4])
  )
})

test_that("the planes of a GTM check their arguments", {
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  bare <- without_coarse_warning(fit(
    gtm_model(som_grid(6, 5, topology = "hexagonal")), X,
    keep_data = FALSE
  ))
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(map, type = "components", data = data, planes = ~ mean(ratio))
    ggplot2::autoplot(map, type = "components", data = data, planes = ~ n())
    ggplot2::autoplot(map, type = "components", data = data, planes = ~ log(main(species)))
    ggplot2::autoplot(map,
      type = "components", data = data, planes = ~ratio,
      variables = "Sepal.Length"
    )
    ggplot2::autoplot(map, type = "components", data = data)
    ggplot2::autoplot(map, type = "components", data = data[1:10, ], planes = ~ratio)
    ggplot2::autoplot(bare, type = "components", data = data, planes = ~ratio)
    ggplot2::autoplot(map,
      type = "components", data = data, planes = ~ratio,
      form = c("cells", "smooth")
    )
  })
  # the training variables need no data
  expect_s3_class(
    ggplot2::fortify(bare, type = "components", planes = ~ Sepal.Length + Petal.Length),
    "data.frame"
  )
})

test_that("som_girafe() draws the planes of a GTM", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("patchwork")
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  size <- map$model$grid$size
  sums <- naive_unit_sums(map, data$ratio)
  counts <- naive_level_counts(map, data$species)
  levels <- levels(data$species)
  shares <- round(100 * apply(counts, 1, max) / rowSums(counts))
  expected <- list(
    paste0("ratio: ", format_values(sums[, 1] / sums[, 2])),
    paste0(
      "species: ", levels[max.col(counts, "first")], "</b> (", shares, "%)"
    )
  )
  for (form in list(c("smooth", "cells"), "cells")) {
    plot <- som_girafe(map,
      type = "components", data = data, planes = ~ ratio + species,
      form = form, ggplot = TRUE
    )
    expect_s3_class(plot, "patchwork")
    for (k in 1:2) {
      hover <- hover_data(plot[[k]])
      tooltips <- unit_tooltips(hover, size)
      expect_true(all(mapply(grepl, expected[[k]], tooltips, fixed = TRUE)))
    }
  }
  # the planes of the bars, in one plot of numerical planes
  plot <- som_girafe(map,
    type = "components", data = data, planes = ~ bars(species),
    form = "cells", ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  shown <- counts >= 0.005 * rowSums(counts)
  text <- vapply(seq_len(size), function(unit) {
    paste(levels[shown[unit, ]], format_values(counts[unit, shown[unit, ]]),
      collapse = ", "
    )
  }, "")
  expect_true(all(mapply(grepl, text, tooltips, fixed = TRUE)))
  plot <- som_girafe(map,
    type = "components", data = data, planes = ~ ratio + Sepal.Length,
    ggplot = TRUE
  )
  hover <- hover_data(plot)
  expect_equal(nrow(hover), 2 * size)
})

test_that("som_plotly() draws the numerical planes of a GTM", {
  skip_if_not_installed("plotly")
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  sums <- naive_unit_sums(map, data$ratio)
  figure <- som_plotly(map,
    type = "components", data = data, planes = ~ ratio + props(species)
  )
  r_squared <- ggplot2::fortify(map, data,
    type = "components", planes = ~ratio
  )$r_squared[1]
  buttons <- figure$x$layout$updatemenus[[1]]$buttons
  expect_identical(
    vapply(buttons, `[[`, "", "label"),
    c(
      sprintf("ratio (R\u00b2 %.2f)", r_squared),
      paste0("species: ", levels(data$species))
    )
  )
  traces <- figure$x$data
  hover <- traces[[length(traces)]]
  expect_true(all(mapply(grepl,
    paste0("ratio: ", format_values(sums[, 1] / sums[, 2])), hover$hovertext,
    fixed = TRUE
  )))
  expect_no_warning(plotly::plotly_build(figure))
  # in cells, the factors too
  cells <- som_plotly(map,
    type = "components", data = data, planes = ~ ratio + species,
    form = "cells"
  )
  expect_length(cells$x$layout$updatemenus[[1]]$buttons, 2L)
  expect_no_warning(plotly::plotly_build(cells))
  expect_snapshot(error = TRUE, {
    som_plotly(map, type = "components", data = data, planes = ~ ratio + species)
  })
})

test_that("the planes of a GTM are drawn", {
  skip_if_not_installed("vdiffr")
  skip_if_not_installed("patchwork")
  X <- gtm_data()
  data <- plane_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), X)
  vdiffr::expect_doppelganger(
    "gtm planes in cells",
    ggplot2::autoplot(map,
      type = "components", data = data,
      planes = ~ ratio + species + bars(species), form = "cells"
    )
  )
  # filled contours (see test-gtm-autoplot.R)
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "gtm planes",
    ggplot2::autoplot(map,
      type = "components", data = data,
      planes = ~ Sepal.Length + ratio + species
    )
  )
  sphere <- small_gtm(som_sphere(2), X)
  vdiffr::expect_doppelganger(
    "gtm planes on a sphere",
    ggplot2::autoplot(sphere,
      type = "components", data = data, planes = ~ ratio + species
    )
  )
})
