## The plotly displays: the traces and the layout of the built figures, no
## images. Each figure must build without warning: plotly R warns about
## the attributes that plotly.js does not know.

## a map of iris with named observations, and some empty units
plotly_map <- function(..., keep_data = TRUE) {
  X <- scale(iris[1:4])
  rownames(X) <- paste0("flower ", seq_len(nrow(X)), "&")
  fit(som_model(som_grid(7, 5, topology = "hexagonal"), ...), X,
    keep_data = keep_data
  )
}

## the built figure, without warning, and without the marks of plotly R
plotly_built <- function(figure) {
  expect_s3_class(figure, "plotly")
  expect_no_warning(built <- plotly::plotly_build(figure))
  plain <- function(x) {
    if (is.list(x)) {
      x[] <- lapply(x, plain)
    }
    attr(x, "apiSrc") <- NULL
    if (inherits(x, "AsIs")) {
      class(x) <- setdiff(class(x), "AsIs")
    }
    x
  }
  plain(built$x)
}

## the vertices of an SVG path of a shape, as a data frame
shape_vertices <- function(shape) {
  path <- sub("^M", "", sub("Z$", "", shape$path))
  points <- strsplit(strsplit(path, "L", fixed = TRUE)[[1]], ",", fixed = TRUE)
  data.frame(
    x = as.numeric(vapply(points, `[`, "", 1)),
    y = as.numeric(vapply(points, `[`, "", 2))
  )
}

## the polygons of a trace whose polygons are closed and separated by NA
trace_polygons <- function(trace) {
  x <- unlist(lapply(trace$x, function(v) if (is.null(v)) NA else v))
  y <- unlist(lapply(trace$y, function(v) if (is.null(v)) NA else v))
  piece <- cumsum(is.na(x))
  keep <- !is.na(x)
  lapply(split(data.frame(x = x[keep], y = y[keep]), piece[keep]), function(p) {
    # the first vertex closes the polygon
    expect_equal(p[nrow(p), ], p[1, ], ignore_attr = TRUE)
    p[-nrow(p), ]
  })
}

## the colours of the viridis scale, written from its definition
viridis_ref <- function(values, limits = range(values)) {
  palette <- substr(viridisLite::viridis(256), 1, 7)
  palette[1 + round(255 * (values - limits[1]) / diff(limits))]
}

test_that("som_plotly() draws the hit map with the tooltips of the units", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  figure <- plotly_built(som_plotly(map))
  expect_length(figure$data, 3)
  outline <- trace_polygons(figure$data[[1]])
  cells <- grid_cells(grid)
  expect_length(outline, grid$size)
  expect_equal(outline[[7]], cells[cells$unit == 7, c("x", "y")],
    ignore_attr = TRUE
  )
  ## the filled cells are those of fortify()
  hits <- tabulate(map$unit, grid$size)
  expect_true(any(hits == 0))
  scaled <- som_fit_display(map, "hits", list(), character())$data
  filled <- trace_polygons(figure$data[[2]])
  expect_length(filled, sum(hits > 0))
  expect_equal(
    do.call(rbind, filled), scaled[c("x", "y")],
    ignore_attr = TRUE
  )
  expect_identical(figure$data[[2]]$hoverinfo, "skip")
  ## the tooltips, on invisible points at the centres of the units
  hover <- figure$data[[3]]
  expect_equal(cbind(unlist(hover$x), unlist(hover$y)), grid$pts,
    ignore_attr = TRUE
  )
  expect_identical(hover$marker$opacity, 0)
  text <- unlist(hover$text)
  expect_length(text, grid$size)
  for (k in c(which.max(hits), which(hits == 1)[1], which(hits == 0)[1])) {
    expect_match(text[k], paste0("<b>Unit ", k, "</b>"), fixed = TRUE)
    count <- switch(min(hits[k], 2) + 1,
      "no observation",
      "1 observation",
      paste(hits[k], "observations")
    )
    expect_match(text[k], paste0("<br>", count, "<br>"), fixed = TRUE)
  }
  ## the names of the observations (escaped), eight at most
  first <- which(map$unit == which.max(hits))
  expect_match(text[which.max(hits)],
    paste0("flower ", first[1], "&amp;, flower ", first[2], "&amp;"),
    fixed = TRUE
  )
  expect_match(text[which.max(hits)],
    paste0("and ", hits[which.max(hits)] - 8, " more<br>"),
    fixed = TRUE
  )
  ## the values of the prototype
  k <- which(hits == 1)[1]
  expect_match(text[k], paste0(
    "<br>Sepal.Length: ", signif(map$prototypes[k, 1], 3),
    "<br>Sepal.Width: ", signif(map$prototypes[k, 2], 3)
  ), fixed = TRUE)
  expect_identical(figure$layout$hovermode, "closest")
  expect_identical(figure$layout$hoverdistance, -1L)
  expect_false(figure$layout$xaxis$visible)
  expect_identical(figure$layout$xaxis$scaleanchor, "y")
})

test_that("som_plotly() colours the hit map by numbers and by levels", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  hits <- tabulate(map$unit, grid$size)
  value <- map$prototypes[, 3]
  figure <- plotly_built(som_plotly(map, fill = value))
  ## numbers: one shape per non-empty unit, coloured by the viridis scale
  shapes <- figure$layout$shapes
  expect_length(shapes, sum(hits > 0))
  drawn <- which(hits > 0)
  expect_identical(
    vapply(shapes, `[[`, "", "fillcolor"),
    viridis_ref(value[drawn])
  )
  scaled <- som_fit_display(map, "hits", list(), character())$data
  expect_equal(shape_vertices(shapes[[2]]),
    scaled[scaled$unit == drawn[2], c("x", "y")],
    tolerance = 1e-4, ignore_attr = TRUE
  )
  expect_identical(shapes[[1]]$layer, "below")
  hover <- figure$data[[2]]
  expect_equal(unlist(hover$marker$color), value)
  expect_equal(c(hover$marker$cmin, hover$marker$cmax), range(value[drawn]))
  expect_identical(hover$marker$colorbar$title$text, "value")
  expect_match(unlist(hover$text)[5],
    paste0("<br>value: ", signif(value[5], 3)),
    fixed = TRUE
  )
  ## levels: one filled trace per level present, in the legend
  groups <- c("b", "a", "c")[1 + seq_len(grid$size) %% 3]
  groups[1] <- NA
  figure <- plotly_built(som_plotly(map, fill = groups))
  levels <- figure$data[2:5]
  expect_identical(vapply(levels, `[[`, "", "name"), c("a", "b", "c", "NA"))
  expect_identical(
    vapply(levels, `[[`, "", "fillcolor"),
    c("#F8766D", "#00BA38", "#619CFF", "#7F7F7F")
  )
  expect_true(all(vapply(levels, `[[`, TRUE, "showlegend")))
  expect_identical(levels[[1]]$hoveron, "points")
  expect_length(trace_polygons(levels[[1]]), sum(hits > 0 & groups %in% "a"))
  expect_identical(figure$layout$legend$title$text, "groups")
  expect_length(figure$layout$shapes, 0)
})

test_that("som_plotly() draws the borders between groups", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  groups <- rep(1:2, c(14, 21))
  figure <- plotly_built(som_plotly(map, borders = groups))
  borders <- figure$data[[4]]
  segments <- grid_borders(grid, groups)
  x <- unlist(lapply(borders$x, function(v) if (is.null(v)) NA else v))
  expect_equal(x, as.vector(rbind(segments$x, segments$xend, NA)))
  expect_identical(borders$line$width, 3)
  expect_match(unlist(figure$data[[3]]$text)[20], "<br>group: 2<br>",
    fixed = TRUE
  )
  ## a single group has no border
  figure <- plotly_built(som_plotly(map, borders = rep(1, grid$size)))
  expect_length(figure$data, 3)
})

test_that("som_plotly() draws the forms of the u-matrix", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  um <- u_matrix(map)
  figure <- plotly_built(som_plotly(map, type = "u_matrix"))
  expect_length(figure$data, 1)
  expect_identical(
    vapply(figure$layout$shapes, `[[`, "", "fillcolor"),
    viridis_ref(um$distance)
  )
  text <- unlist(figure$data[[1]]$text)
  expect_match(text[3], paste0(
    "<br>mean distance to the neighbours: ", signif(um$distance[3], 3)
  ), fixed = TRUE)
  ## the full form: the values between the units too
  full <- u_matrix(map, form = "full")
  figure <- plotly_built(som_plotly(map, type = "u_matrix", form = "full"))
  expect_length(figure$layout$shapes, nrow(full))
  hover <- figure$data[[1]]
  expect_equal(unlist(hover$x), full$x)
  between <- which(is.na(full$unit))[1]
  expect_identical(
    unlist(hover$text)[between],
    paste0("distance between neighbours: ", signif(full$distance[between], 3))
  )
  ## the smooth form: filled contours of the surface
  figure <- plotly_built(som_plotly(map, type = "u_matrix", form = "smooth"))
  contour <- figure$data[[1]]
  expect_identical(contour$type, "contour")
  surface <- distance_surface(map, nx = 71, ny = 51)
  z <- contour$z
  expect_equal(dim(z), c(51L, 71L))
  expect_equal(as.vector(t(z)), surface$distance)
  expect_equal(unlist(contour$x), unique(surface$x))
  expect_length(figure$layout$shapes, 0)
  ## the polygon form
  figure <- plotly_built(som_plotly(map,
    type = "u_matrix", form = "polygon",
    borders = rep(1:2, c(14, 21))
  ))
  expect_length(figure$layout$shapes, grid$size)
  expect_length(figure$data, 2)
})

test_that("som_plotly() shows the components one at a time", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  figure <- plotly_built(som_plotly(map,
    type = "components",
    variables = c("Petal.Width", "Sepal.Length")
  ))
  menu <- figure$layout$updatemenus[[1]]
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    c("Petal.Width", "Sepal.Length")
  )
  ## the first variable is shown
  value <- unname(map$prototypes[, "Petal.Width"])
  expect_identical(
    vapply(figure$layout$shapes, `[[`, "", "fillcolor"),
    viridis_ref(value)
  )
  hover <- figure$data[[1]]
  expect_equal(unlist(hover$marker$color), value)
  expect_identical(hover$marker$colorbar$title$text, "Petal.Width")
  ## the second button shows the second variable
  args <- menu$buttons[[2]]$args
  value <- unname(map$prototypes[, "Sepal.Length"])
  expect_equal(unlist(args[[1]][["marker.color"]]), value)
  expect_equal(
    c(args[[1]][["marker.cmin"]], args[[1]][["marker.cmax"]]),
    range(value)
  )
  expect_identical(args[[1]][["marker.colorbar.title.text"]], "Sepal.Length")
  expect_match(unlist(args[[1]]$text)[4],
    paste0("<b>Sepal.Length: ", signif(value[4], 3), "</b>"),
    fixed = TRUE
  )
  expect_identical(
    vapply(args[[2]]$shapes, `[[`, "", "fillcolor"),
    viridis_ref(value)
  )
  expect_equal(unlist(args[[3]]), 0)
  ## a common scale
  figure <- plotly_built(som_plotly(map,
    type = "components", common_scale = TRUE,
    borders = rep(1:2, c(14, 21))
  ))
  limits <- range(map$prototypes)
  args <- figure$layout$updatemenus[[1]]$buttons[[3]]$args
  expect_equal(c(args[[1]][["marker.cmin"]], args[[1]][["marker.cmax"]]), limits)
  expect_identical(args[[1]][["marker.colorbar.title.text"]], "value")
  expect_identical(
    vapply(args[[2]]$shapes, `[[`, "", "fillcolor"),
    viridis_ref(map$prototypes[, 3], limits)
  )
  expect_length(figure$data, 2)
})

test_that("som_plotly() writes the labels of the observations", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  figure <- plotly_built(som_plotly(map,
    type = "labels",
    values = iris$Species, borders = rep(1:2, c(14, 21))
  ))
  expect_length(figure$data, 4)
  labels <- figure$data[[2]]
  expect_identical(labels$mode, "text")
  expect_identical(unlist(labels$text), as.character(iris$Species))
  expect_identical(
    unlist(labels$hovertext),
    unit_tooltips(map, rep(1:2, c(14, 21)))[map$unit]
  )
  expect_gte(labels$textfont$size, 6)
  ## the rows and the columns of a contingency table
  counts <- table(
    rep(c("a", "b", "c"), c(10, 20, 5)),
    rep(c("u", "v", "w", "v", "u"), 7)
  )
  map <- fit(som_model(som_grid(2, 2)), counts)
  figure <- plotly_built(som_plotly(map, type = "labels"))
  kinds <- figure$data[2:3]
  expect_identical(vapply(kinds, `[[`, "", "name"), c("row", "column"))
  expect_identical(unlist(kinds[[1]]$text), c("a", "b", "c"))
  expect_identical(unlist(kinds[[2]]$text), c("u", "v", "w"))
})

test_that("som_plotly() draws the projection and the scaling", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  hits <- tabulate(map$unit, grid$size)
  figure <- plotly_built(som_plotly(map, type = "projection"))
  expect_length(figure$data, 3)
  observations <- figure$data[[1]]
  expect_length(unlist(observations$x), 150)
  expect_identical(
    unlist(observations$text)[2],
    paste0("flower 2&amp;<br>unit ", map$unit[2])
  )
  expect_match(figure$layout$xaxis$title$text, "^PC1")
  expect_identical(figure$layout$yaxis$scaleanchor, "x")
  ## without the data, the prototypes only
  bare <- plotly_map(keep_data = FALSE)
  figure <- plotly_built(som_plotly(bare, type = "projection"))
  expect_length(figure$data, 2)
  ## the scaling: the areas of the points, crosses for the empty units
  figure <- plotly_built(som_plotly(map, type = "mds"))
  expect_length(figure$data, 3)
  empty <- figure$data[[2]]
  expect_identical(empty$marker$symbol, "x-thin")
  expect_length(unlist(empty$x), sum(hits == 0))
  points <- figure$data[[3]]
  expect_equal(unlist(points$marker$size), hits[hits > 0])
  expect_identical(points$marker$sizemode, "area")
  expect_equal(points$marker$sizeref, 2 * max(hits) / 24^2)
  ## coloured by numbers or by levels
  value <- map$prototypes[, 1]
  figure <- plotly_built(som_plotly(map, type = "mds", fill = value))
  points <- figure$data[[3]]
  expect_equal(unlist(points$marker$color), value[hits > 0])
  expect_equal(
    c(points$marker$cmin, points$marker$cmax),
    range(value[hits > 0])
  )
  groups <- factor(1 + seq_len(grid$size) %% 2)
  figure <- plotly_built(som_plotly(map, type = "mds", fill = groups))
  expect_identical(
    vapply(figure$data[3:4], `[[`, "", "name"),
    c("1", "2")
  )
  expect_identical(figure$layout$legend$itemsizing, "constant")
  ## a map without empty unit
  full <- fit(som_model(som_grid(3, 2)), scale(iris[1:4]))
  figure <- plotly_built(som_plotly(full, type = "mds"))
  expect_length(figure$data, 2)
})

test_that("som_plotly() draws the u-matrix as a landscape", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_length(figure$data, 2)
  surface <- figure$data[[1]]
  expect_identical(surface$type, "surface")
  expected <- distance_surface(map, nx = 71, ny = 51)
  z <- surface$z
  expect_equal(as.vector(t(z)), expected$distance)
  ## the observations lie just above the surface, near their units
  points <- figure$data[[2]]
  expect_identical(points$type, "scatter3d")
  x <- unlist(points$x)
  y <- unlist(points$y)
  distance <- sqrt((x - grid$pts[map$unit, 1])^2 + (y - grid$pts[map$unit, 2])^2)
  expect_true(all(distance <= 0.35 + 1e-12))
  ## the first observation of a unit at its centre
  first <- !duplicated(map$unit)
  expect_equal(distance[first], rep(0, sum(first)))
  matrix <- surface_matrix(expected)
  height <- surface_heights(matrix, cbind(x, y))
  expect_equal(unlist(points$z), height + 0.01 * diff(range(z)))
  expect_identical(unlist(points$text)[3], paste0("flower 3&amp;<br>unit ", map$unit[3]))
  ## coloured by levels or by numbers
  figure <- plotly_built(som_plotly(map, type = "surface", values = iris$Species))
  expect_identical(
    vapply(figure$data[-1], `[[`, "", "name"),
    levels(iris$Species)
  )
  expect_identical(figure$layout$legend$title$text, "iris$Species")
  expect_match(unlist(figure$data[[2]]$text)[1], "<br>iris\\$Species: setosa$")
  figure <- plotly_built(som_plotly(map,
    type = "surface",
    values = iris$Petal.Length
  ))
  points <- figure$data[[2]]
  expect_equal(unlist(points$marker$color), iris$Petal.Length)
  expect_identical(points$marker$colorbar$title$text, "iris$Petal.Length")
  expect_identical(figure$layout$scene$xaxis$visible, FALSE)
  ## a character vector is a factor
  figure <- plotly_built(som_plotly(map,
    type = "surface",
    values = as.character(iris$Species)
  ))
  expect_length(figure$data, 4)
})

test_that("the heights on the surface are interpolated", {
  surface <- list(x = c(0, 1, 2), y = c(0, 1), z = rbind(c(0, 1, 4), c(2, 3, 8)))
  ## at the nodes, the values; in between, the bilinear interpolation;
  ## outside, the nearest edge
  positions <- rbind(c(1, 0), c(2, 1), c(0.5, 0.5), c(1.5, 0.25), c(-1, 3))
  expect_equal(
    surface_heights(surface, positions),
    c(1, 8, 1.5, 0.75 * 2.5 + 0.25 * 5.5, 2)
  )
  ## a single row
  surface <- list(x = c(0, 1), y = 0, z = rbind(c(1, 3)))
  expect_equal(surface_heights(surface, rbind(c(0.5, 2))), 2)
})

test_that("som_plotly() draws the landscape of a single row", {
  skip_if_not_installed("plotly")
  map <- fit(som_model(som_grid(6, 1)), scale(iris[1:4]))
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_equal(figure$layout$scene$aspectratio$y, 1 / 5)
})

test_that("the tooltips describe the units", {
  map <- plotly_map()
  text <- unit_tooltips(map, max_items = 2)
  expect_match(text[1], "<br>and 2 more variables$")
  ## the names on lines of about 40 characters
  expect_identical(
    item_lines(c("a", "bb", "ccc"), max_items = 5, width = 5),
    "<br>a, bb,<br>ccc"
  )
  expect_identical(
    item_lines(c("a", "bb", "ccc"), max_items = 2, width = 40),
    "<br>a, bb<br>and 1 more"
  )
  expect_identical(item_lines(character(), max_items = 2), "")
  ## maps without names, and without vectors
  bare <- fit(som_model(som_grid(3, 2)), unname(scale(iris[1:4])))
  expect_identical(observation_labels(bare)[2], "observation 2")
  relational <- fit(som_model(som_grid(3, 2)), dist(scale(iris[1:4])))
  text <- unit_tooltips(relational)
  expect_false(any(grepl("Sepal", text)))
  expect_true(startsWith(text[1], "<b>Unit 1</b><br>"))
  expect_identical(html_escape("<a & b>"), "&lt;a &amp; b&gt;")
  expect_identical(format_values(c(1.23456, 100)), c("1.23", "100"))
  expect_identical(format_values(factor("a")), "a")
})

test_that("the scales of the colours handle missing and equal values", {
  expect_identical(scale_limits(c(NA, NA)), c(0, 1))
  expect_identical(scale_limits(c(2, NA, 2)), c(1.5, 2.5))
  expect_identical(scale_limits(c(3, 1, NA)), c(1, 3))
  colours <- scale_colours(c(1, NA, 3, 5), c(1, 3))
  expect_identical(colours[2], "#7F7F7F")
  expect_identical(colours[4], colours[3])
  scale <- colour_scale(3)
  expect_equal(vapply(scale, `[[`, 0, 1), c(0, 0.5, 1))
})

test_that("som_plotly() converts the other displays from autoplot()", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  map <- plotly_map()
  for (type in c("prototypes", "data", "training")) {
    figure <- plotly_built(som_plotly(map, type = type))
    expect_gt(length(figure$data), 0)
  }
})

test_that("the figures of som_plotly() can be extended", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  figure <- som_plotly(map, type = "u_matrix")
  figure <- plotly::add_trace(figure,
    x = 1, y = 1, type = "scatter",
    mode = "markers"
  )
  figure <- plotly::layout(figure, title = "u-matrix")
  built <- plotly_built(figure)
  expect_length(built$data, 2)
  expect_identical(built$layout$title, "u-matrix")
  expect_false(built$layout$xaxis$visible)
})

test_that("som_plotly() checks its arguments", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  expect_warning(
    som_plotly(map, type = "surface", fill = 1),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    som_plotly(map, type = "mds", borders = 1),
    class = "yasomi_warning_unused_argument"
  )
  expect_error(
    som_plotly(map, type = "surface", values = 1:3),
    class = "yasomi_error_dimension"
  )
  expect_snapshot(
    {
      som_plotly(map, type = "surface", values = 1:3)
      som_plotly(map, type = "surface", values = matrix(1:150, 75))
      som_plotly(map, fill = 1:3)
      som_plotly(map, type = "u_matrix", borders = 1:3)
      som_plotly(map, type = "volume")
      som_plotly(map, colour = "red")
      som_plotly(list())
    },
    error = TRUE
  )
})
