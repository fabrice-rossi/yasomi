## The displays of ggiraph of a GTM (#157): the figures of autoplot() with a
## layer of tooltips, transparent points at the units of the smooth
## displays and over the posterior means, checked in the data of the ggplot
## objects.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## a GTM of the helper data, with named observations
girafe_gtm <- function(...) {
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  small_gtm(som_grid(8, 6, topology = "hexagonal"), data, ...)
}

test_that("som_girafe() adds tooltips to the displays of a GTM (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  size <- map$model$grid$size
  types <- c(
    "means", "responsibilities", "magnification", "mass", "components",
    "prototypes", "projection"
  )
  for (type in types) {
    plot <- som_girafe(map, type = type, observation = 1, ggplot = TRUE) |>
      suppressWarnings(classes = "yasomi_warning_unused_argument")
    expect_s3_class(plot, "ggplot")
    static <- ggplot2::autoplot(map, type = type, observation = 1) |>
      suppressWarnings(classes = "yasomi_warning_unused_argument")
    ## the layers of autoplot(), then those of the tooltips
    extra <- if (type %in% c("responsibilities", "projection")) 2L else 1L
    expect_length(plot$layers, length(static$layers) + extra)
    ## the units of the projection are its prototypes, after its
    ## observations
    layer <- length(static$layers) + if (type == "projection") 2L else 1L
    data <- hover_data(plot, layer)
    if (type == "means") {
      expect_identical(nrow(data), length(map$unit))
      expect_identical(as.integer(data$data_id), as.integer(map$unit))
    } else {
      expect_setequal(as.integer(unique(data$data_id)), seq_len(size))
    }
  }
  ## the training has no tooltips
  plot <- som_girafe(map, type = "training", ggplot = TRUE)
  expect_length(
    plot$layers, length(ggplot2::autoplot(map, type = "training")$layers)
  )
  expect_s3_class(som_girafe(map), "girafe")
})

test_that("the units of the smooth displays of a GTM are points (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  grid <- map$model$grid
  size <- as.integer(grid$size)
  plot <- som_girafe(map, type = "magnification", tooltip = "value", ggplot = TRUE)
  data <- hover_data(plot)
  ## one transparent point per unit, at the unit, hovered from anywhere
  expect_identical(nrow(data), size)
  expect_equal(cbind(data$x, data$y), unname(grid$pts))
  expect_identical(unique(data$alpha), 0)
  expect_true(plot$layers[[length(plot$layers)]]$aes_params$hover_nearest)
  tips <- unit_tips(map, tip_options("value"), "tooltip")
  expected <- tip_text(tips, seq_len(size), fill_value(
    magnification(map), "magnification"
  ))
  expect_identical(data$tooltip, expected)
  expect_match(data$tooltip[2], "<b>Unit 2</b><br>.*<br>magnification: ")
  ## the mass, of the training data or of new data
  data <- hover_data(som_girafe(map,
    type = "mass", tooltip = "value", ggplot = TRUE
  ))
  mass <- colSums(responsibilities(map))
  expect_identical(data$tooltip, tip_text(
    tips, seq_len(size), fill_value(mass, "posterior mass")
  ))
  new <- gtm_data()[1:5, ]
  data <- hover_data(som_girafe(map,
    type = "mass", new_data = new, tooltip = "value", ggplot = TRUE
  ))
  expect_identical(data$tooltip, tip_text(
    tips, seq_len(size),
    fill_value(colSums(responsibilities(map, new)), "posterior mass")
  ))
  ## in cells, the cells of the units
  plot <- som_girafe(map, type = "mass", form = "cells", ggplot = TRUE)
  data <- hover_data(plot)
  cells <- grid_cells(grid)
  expect_identical(nrow(data), nrow(cells))
  expect_identical(as.integer(data$data_id), cells$unit)
})

test_that("the responsibilities of a GTM give those of their units (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  size <- map$model$grid$size
  plot <- som_girafe(map,
    type = "responsibilities", observation = "flower 7",
    tooltip = "value", ggplot = TRUE
  )
  layers <- length(plot$layers)
  row <- responsibilities(map)[7, ]
  data <- hover_data(plot, layers - 1L)
  tips <- unit_tips(map, tip_options("value"), "tooltip")
  expect_identical(data$tooltip, tip_text(
    tips, seq_len(size), fill_value(row, "responsibility")
  ))
  ## the posterior mean of the observation
  mean <- hover_data(plot, layers)
  expect_equal(
    c(mean$x, mean$y), unlist(posterior_means(map)[7, c("x", "y")]),
    ignore_attr = TRUE
  )
  expect_identical(mean$tooltip, "<b>flower 7</b><br>posterior mean")
  expect_identical(as.integer(mean$data_id), unname(which.max(row)))
})

test_that("the posterior means of a GTM describe the observations (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  n <- length(map$unit)
  colour <- rep(c("a", "b"), length.out = n)
  groups <- rep(1:3, length.out = map$model$grid$size)
  plot <- som_girafe(map,
    colour = colour, borders = groups, ggplot = TRUE
  )
  data <- hover_data(plot)
  means <- posterior_means(map)
  expect_equal(data$x, means$x)
  expect_equal(data$y, means$y)
  largest <- apply(responsibilities(map), 1, max)
  text <- sub("^<div style=\"max-width:[0-9.]+px\">", "", data$tooltip)
  expect_true(all(startsWith(text, paste0(
    "<b>flower ", seq_len(n), "</b><br>unit ", map$unit,
    ", responsibility ", signif(largest, 3), ", group ",
    groups[map$unit], "<br>colour: ", colour, "</div><svg"
  ))))
  ## a map of the responsibilities, without the glyph unless asked for
  expect_true(all(grepl("<circle", data$tooltip)))
  expect_false(any(grepl("<path", data$tooltip)))
  data <- hover_data(som_girafe(map,
    tooltip = c("glyph", "responsibilities"), ggplot = TRUE
  ))
  expect_true(all(grepl("<circle", data$tooltip) & grepl("<path", data$tooltip)))
  ## the names and units only
  data <- hover_data(som_girafe(map, tooltip = NULL, ggplot = TRUE))
  expect_identical(data$tooltip, paste0(
    "<div style=\"max-width:180px\"><b>flower ", seq_len(n), "</b><br>unit ",
    map$unit, ", responsibility ", signif(largest, 3), "</div>"
  ))
  ## new observations, without names
  new <- gtm_data()[1:3, ]
  rownames(new) <- NULL
  data <- hover_data(som_girafe(map, new_data = new, tooltip = NULL, ggplot = TRUE))
  expect_match(data$tooltip, "^<div style=\"max-width:180px\"><b>observation [1-3]</b>")
})

test_that("responsibility_svg() draws the responsibilities on the map (#157)", {
  map <- girafe_gtm()
  grid <- map$model$grid
  rows <- responsibilities(map)[1:2, ]
  rows[2, ] <- 0
  rows[2, c(3, 5)] <- c(0.75, 0.25)
  rows[2, 7] <- 0.01 # below 2% of the largest
  means <- as.matrix(posterior_means(map)[1:2, c("x", "y")])
  maps <- responsibility_svg(grid, rows, means, size = 100)
  expect_length(maps$svg, 2L)
  expect_identical(maps$width, 108)
  ## a disc per unit above the threshold, the largest of radius half the
  ## spacing of the units, their areas proportional to the responsibilities
  discs <- regmatches(maps$svg[2], gregexpr("<circle [^>]*/>", maps$svg[2]))[[1]]
  expect_length(discs, 3L) # two units and the posterior mean
  radius <- as.numeric(sub(".* r=\"([0-9.]+)\".*", "\\1", discs[1:2]))
  outline <- latent_outline(grid)
  scale <- 100 / diff(range(outline[, 1]))
  expect_equal(radius, c(0.5 * scale, 0.5 * scale * sqrt(1 / 3)), tolerance = 0.05)
  first <- regmatches(maps$svg[1], gregexpr("<circle [^>]*/>", maps$svg[1]))[[1]]
  expect_identical(
    length(first) - 1L, sum(rows[1, ] >= 0.02 * max(rows[1, ]))
  )
  ## at most max_units discs, the largest first
  few <- responsibility_svg(grid, rows[1, , drop = FALSE], means[1, , drop = FALSE],
    size = 100, threshold = 0, max_units = 4L
  )
  expect_length(regmatches(few$svg, gregexpr("<circle", few$svg))[[1]], 5L)
  ## the posterior mean in the coordinates of the map
  mean <- discs[3]
  x <- as.numeric(sub(".* cx=\"([0-9.]+)\".*", "\\1", mean))
  expect_equal(x, 4 + (means[2, 1] - min(outline[, 1])) * scale, tolerance = 0.06)
})

test_that("the component planes of a GTM give their values at the units (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  size <- as.integer(map$model$grid$size)
  plot <- som_girafe(map,
    type = "components", variables = c("Petal.Length", "Sepal.Width"),
    tooltip = "value", ggplot = TRUE
  )
  data <- hover_data(plot)
  ## a point per unit in each plane
  expect_identical(nrow(data), 2L * size)
  expect_identical(as.integer(table(data$PANEL)), c(size, size))
  first <- data[data$PANEL == 1, ]
  expect_identical(first$tooltip, paste0(
    tip_text(unit_tips(map, tip_options("value"), "tooltip"), seq_len(size)),
    "<br><b>Petal.Length: ", signif(map$prototypes[, "Petal.Length"], 3), "</b>"
  ))
  ## in cells, the cells of the self-organising maps
  plot <- som_girafe(map, type = "components", form = "cells", ggplot = TRUE)
  expect_identical(
    nrow(hover_data(plot)), nrow(grid_cells(map$model$grid)) * 4L
  )
})

test_that("the planes of a GTM of principal coordinates give the variables", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  data <- gtm_data()
  grid <- som_grid(8, 6, topology = "hexagonal")
  ## all the axes: the tooltips of the GTM of the data
  map <- small_gtm(grid, reduced_data(data, rank = 4))
  reference <- small_gtm(grid, data)
  for (form in c("smooth", "cells")) {
    plot <- som_girafe(map,
      type = "components", variables = c(4, 1), form = form, ggplot = TRUE
    )
    expected <- som_girafe(reference,
      type = "components", variables = c(4, 1), form = form, ggplot = TRUE
    )
    expect_identical(hover_data(plot)$tooltip, hover_data(expected)$tooltip)
  }
  ## a wide map: the glyphs of the variables of the planes
  withr::local_seed(1)
  x <- matrix(stats::rnorm(200 * 120), 200)
  x[, 1:3] <- x[, 1:3] + rep(c(0, 4), each = 100)
  colnames(x) <- paste0("w", 1:120)
  wide <- small_gtm(som_grid(6, 5), reduced_data(x, rank = 3))
  plot <- som_girafe(wide,
    type = "components", variables = c("w7", "w2"),
    tooltip = c("glyph", "value"), ggplot = TRUE
  )
  tooltips <- hover_data(plot)$tooltip
  expect_true(all(grepl("<svg", tooltips, fixed = TRUE)))
  expect_match(tooltips[1], paste0(
    "<b>w7: ", format_values(original_prototypes(wide, 7)[1, 1]), "</b>"
  ), fixed = TRUE)
})

test_that("som_girafe() checks the arguments of the displays of a GTM (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- girafe_gtm()
  expect_warning(
    som_girafe(map, type = "training", tooltip = "value", ggplot = TRUE),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    som_girafe(map, type = "means", variables = "Sepal.Width", ggplot = TRUE),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(error = TRUE, {
    som_girafe(map, tooltip = "data")
    som_girafe(map, glyph_size = -1)
    som_girafe(map, type = "components", ggplot = NA)
  })
})

test_that("som_girafe() draws relational GTMs (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  grid <- som_grid(8, 6, topology = "hexagonal")
  vector <- small_gtm(grid, data)
  relational <- small_gtm(grid, dist(data))
  ## the prototypes of the relational GTM have no glyph
  parts <- c("observations", "group", "value", "responsibilities")
  for (type in c("means", "responsibilities", "magnification", "mass")) {
    options <- list(type = type, ggplot = TRUE, tooltip = parts)
    if (type == "responsibilities") options$observation <- 1
    plot <- rlang::exec(som_girafe, relational, !!!options)
    expected <- rlang::exec(som_girafe, vector, !!!options)
    layer <- length(plot$layers)
    expect_equal(hover_data(plot, layer), hover_data(expected, layer),
      tolerance = 1e-8
    )
  }
})
