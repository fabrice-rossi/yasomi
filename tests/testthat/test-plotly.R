## The plotly displays: the traces and the layout of the built figures, no
## images. Each figure must build without warning: plotly R warns about
## the attributes that plotly.js does not know.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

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

## the prototypes rescaled for the glyphs of the tooltips, as the glyphs
## of autoplot(), and their mean
glyph_ref <- function(map, global_scale = FALSE) {
  values <- rbind(map$prototypes, colMeans(map$prototypes))
  scaled <- if (global_scale) {
    (values - min(values)) / diff(range(values))
  } else {
    sweep(
      sweep(values, 2, apply(values, 2, min)), 2,
      apply(values, 2, function(v) diff(range(v))), "/"
    )
  }
  round(1000 * unname(scaled))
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
  text <- unlist(hover$hovertext)
  expect_length(text, grid$size)
  for (k in c(which.max(hits), which(hits == 1)[1], which(hits == 0)[1])) {
    count <- switch(min(hits[k], 2) + 1,
      "no observation",
      "1 observation",
      paste(hits[k], "observations")
    )
    expect_match(text[k], paste0("^<b>Unit ", k, "</b><br>", count))
  }
  ## the names of the observations (escaped), four at most
  most <- which.max(hits)
  first <- which(map$unit == most)
  ## the box of the glyphs breaks the lines between the names
  expect_identical(text[most], paste0(
    "<b>Unit ", most, "</b><br>", hits[most], " observations<br>",
    paste0(
      "<span style=\"white-space: nowrap\">flower ", first[1:4],
      "&amp;</span>",
      collapse = ", "
    ),
    "<br>and ", hits[most] - 4, " more"
  ))
  ## the glyphs of the prototypes, drawn by the script of the figure
  expect_identical(hover$hoverinfo, "none")
  scaled <- glyph_ref(map)
  expect_equal(unlist(hover$customdata[[5]]), scaled[5, ])
  expect_identical(hover$meta$tooltip, "glyph")
  expect_identical(hover$meta$glyph, "stars")
  expect_equal(hover$meta$size, 120)
  expect_equal(unlist(hover$meta$mean), scaled[grid$size + 1, ])
  expect_identical(unlist(hover$meta$variables), colnames(map$prototypes))
  expect_false(hover$meta$clock)
  expect_identical(figure_scripts(som_plotly(map)), tooltip_script())
  expect_match(tooltip_script(), "^// Tooltips")
  expect_match(tooltip_script(), "el.on(\"plotly_hover\"", fixed = TRUE)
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
  expect_match(
    unlist(hover$hovertext)[5],
    paste0("<br>value: ", signif(value[5], 3), "$")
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
  expect_match(
    unlist(figure$data[[3]]$hovertext)[20],
    "^<b>Unit 20</b><br>[^<]*, group 2<br>"
  )
  ## a single group has no border
  figure <- plotly_built(som_plotly(map, borders = rep(1, grid$size)))
  expect_length(figure$data, 3)
})

test_that("the tooltips leave out the group of the units of no group", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  groups <- rep(c("b", NA), length.out = 35)
  data <- plotly_built(som_plotly(map, borders = groups))
  tips <- Filter(function(trace) length(trace$hovertext) == 35L, data$data)
  expect_identical(unname(tooltip_groups(tips[[1]])), groups)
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
  text <- unlist(figure$data[[1]]$hovertext)
  expect_match(text[3], paste0(
    "<br>mean distance to the neighbours: ", signif(um$distance[3], 3), "$"
  ))
  ## the full form: the values between the units too
  full <- u_matrix(map, form = "full")
  figure <- plotly_built(som_plotly(map, type = "u_matrix", form = "full"))
  expect_length(figure$layout$shapes, nrow(full))
  hover <- figure$data[[1]]
  expect_equal(unlist(hover$x), full$x)
  between <- which(is.na(full$unit))[1]
  expect_identical(
    unlist(hover$hovertext)[between],
    paste0("distance between neighbours: ", signif(full$distance[between], 3))
  )
  ## no glyph between the units
  expect_length(hover$customdata[[between]], 0)
  unit <- which(!is.na(full$unit))[2]
  expect_equal(
    unlist(hover$customdata[[unit]]),
    glyph_ref(map)[full$unit[unit], ]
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
  ## named for the select element of the touch screens (#147)
  expect_identical(menu$name, "yasomi-components")
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    c("Petal.Width", "Sepal.Length")
  )
  ## in the order of the planes (#23)
  ordered <- plotly_built(som_plotly(map,
    type = "components", order = "correlation"
  ))
  expect_identical(
    vapply(ordered$layout$updatemenus[[1]]$buttons, `[[`, "", "label"),
    levels(ggplot2::fortify(map,
      type = "components", order = "correlation"
    )$variable)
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
  ## the glyphs highlight the variable
  expect_identical(hover$meta$highlight, 4L)
  ## the second button shows the second variable
  args <- menu$buttons[[2]]$args
  value <- unname(map$prototypes[, "Sepal.Length"])
  expect_equal(unlist(args[[1]][["marker.color"]]), value)
  expect_equal(
    c(args[[1]][["marker.cmin"]], args[[1]][["marker.cmax"]]),
    range(value)
  )
  expect_identical(args[[1]][["marker.colorbar.title.text"]], "Sepal.Length")
  expect_match(
    unlist(args[[1]]$hovertext)[4],
    paste0("<br><b>Sepal.Length: ", signif(value[4], 3), "</b>$")
  )
  expect_identical(args[[1]]$meta[[1]]$highlight, 1L)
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
  ## without glyphs, the buttons change the text of the tooltips only
  figure <- plotly_built(som_plotly(map,
    type = "components", tooltip = "value"
  ))
  args <- figure$layout$updatemenus[[1]]$buttons[[2]]$args
  expect_null(args[[1]]$meta)
  expect_identical(
    unlist(args[[1]]$hovertext)[1],
    paste0(
      "<b>Unit 1</b><br>", sum(map$unit == 1), " observations<br><b>",
      "Sepal.Width: ", signif(map$prototypes[1, 2], 3), "</b>"
    )
  )
})

test_that("som_plotly() draws the planes of factors and formulas (#153)", {
  skip_if_not_installed("plotly")
  map <- factor_map()
  size <- map$model$grid$size
  species <- levels(datasets::iris$Species)
  ## a plane per variable, the species drawn whole
  figure <- plotly_built(som_plotly(map, type = "components"))
  menu <- figure$layout$updatemenus[[1]]
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    c("Petal.Length", "Petal.Width", "Species")
  )
  ## its bars: the outlines of the cells, then one shape per bar, in the
  ## colour of its level
  bars <- ggplot2::fortify(map, type = "components", variables = "Species")
  corners <- bars[!duplicated(bars$group), ]
  args <- menu$buttons[[3]]$args
  shapes <- args[[2]]$shapes
  expect_length(shapes, size + nrow(corners))
  outlines <- shapes[seq_len(size)]
  expect_identical(
    vapply(outlines, `[[`, "", "fillcolor"), rep("rgba(0,0,0,0)", size)
  )
  expect_identical(outlines[[1]]$line$color, "#D9D9D9")
  expect_identical(
    vapply(shapes[-seq_len(size)], `[[`, "", "fillcolor"),
    three_hues()[match(corners$level, species)]
  )
  ## a colour bar of one band per level, the first one at the top
  restyle <- args[[1]]
  expect_identical(restyle[["marker.colorbar.tickmode"]], "array")
  expect_identical(
    unlist(restyle[["marker.colorbar.ticktext"]]), rev(species)
  )
  expect_equal(unlist(restyle[["marker.colorbar.tickvals"]]), 1:3)
  expect_equal(
    c(restyle[["marker.cmin"]], restyle[["marker.cmax"]]), c(0.5, 3.5)
  )
  expect_identical(restyle[["marker.colorbar.title.text"]], "Species")
  scale <- restyle[["marker.colorscale"]][[1]]
  expect_equal(
    vapply(scale, function(stop) stop[[1]], 0), c(0, 1, 1, 2, 2, 3) / 3
  )
  expect_identical(
    vapply(scale, function(stop) stop[[2]], ""), rep(rev(three_hues()), each = 2)
  )
  ## each unit coloured by its largest bar, its proportions in the tooltip
  proportions <- species_proportions(map)
  largest <- max.col(proportions, ties.method = "first")
  expect_equal(unlist(restyle[["marker.color"]]), 4 - largest)
  tooltips <- unlist(restyle$hovertext)
  for (unit in c(1, 7, size)) {
    expect_match(
      tooltips[unit],
      paste0("<br>", species_text(proportions, unit), "$")
    )
  }
  ## the numerical planes keep their scale, without the ticks of the levels
  restyle <- menu$buttons[[1]]$args[[1]]
  expect_identical(restyle[["marker.colorbar.tickmode"]], "auto")
  expect_length(restyle[["marker.colorscale"]][[1]], 33L)
  expect_null(restyle[["marker.colorbar.ticktext"]])
  ## and the figure of numerical planes alone is unchanged
  figure <- plotly_built(som_plotly(map, type = "components", variables = 1:2))
  restyle <- figure$layout$updatemenus[[1]]$buttons[[1]]$args[[1]]
  expect_null(restyle[["marker.colorscale"]])
  expect_null(restyle[["marker.colorbar.tickmode"]])
  ## the main level of the units, as the other forms of the factors
  figure <- plotly_built(som_plotly(map,
    type = "components", variables = "Species", form = "main"
  ))
  shapes <- figure$layout$shapes
  expect_length(shapes, 2L * size)
  expect_identical(shapes[[1]]$line$color, "#B3B3B3")
  hover <- figure$data[[1]]
  expect_equal(unlist(hover$marker$color), 4 - largest)
  expect_identical(hover$marker$colorbar$tickmode, "array")
  expect_identical(unlist(hover$marker$colorbar$ticktext), rev(species))
  figure <- plotly_built(som_plotly(map,
    type = "components", variables = "Species", form = "props"
  ))
  expect_identical(
    vapply(figure$layout$updatemenus[[1]]$buttons, `[[`, "", "label"),
    paste0("Species: ", species)
  )
  ## a formula of summaries of other data
  flowers <- datasets::iris
  figure <- plotly_built(som_plotly(map,
    type = "components", data = flowers,
    planes = ~ main(Species) + mean(Sepal.Width) + Petal.Width
  ))
  menu <- figure$layout$updatemenus[[1]]
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    c("main(Species)", "mean(Sepal.Width)", "Petal.Width")
  )
  units <- factor(map$unit, levels = seq_len(size))
  means <- vapply(split(flowers$Sepal.Width, units), function(x) {
    if (length(x) == 0L) NA_real_ else mean(x)
  }, 0)
  restyle <- menu$buttons[[2]]$args[[1]]
  expect_equal(unlist(restyle[["marker.color"]]), unname(means))
  counts <- table(units, flowers$Species)
  hit <- which(rowSums(counts) > 0)[1]
  main <- which.max(counts[hit, ])
  share <- round(100 * max(counts[hit, ]) / sum(counts[hit, ]))
  expect_match(
    unlist(menu$buttons[[1]]$args[[1]]$hovertext)[hit],
    paste0(
      "<br><b>main\\(Species\\): ", species[main], "</b> \\(", share,
      "%\\)$"
    )
  )
  ## the empty units have no main level
  empty <- which(rowSums(counts) == 0)
  if (length(empty) > 0L) {
    expect_true(is.na(unlist(
      menu$buttons[[1]]$args[[1]][["marker.color"]]
    )[empty[1]]))
  }
  ## the counts of the observations in the tooltips of their bars
  figure <- plotly_built(som_plotly(map,
    type = "components", data = flowers, planes = ~ bars(Species)
  ))
  tooltips <- unlist(figure$data[[1]]$hovertext)
  shown <- counts[hit, ] > 0
  expect_match(tooltips[hit], paste0(
    "<br><b>bars\\(Species\\):</b> ",
    paste(species[shown], counts[hit, shown], collapse = ", "), "$"
  ))
  ## with the borders of super-clusters
  clusters <- super_cluster(map, k = 2)
  figure <- plotly_built(som_plotly(clusters,
    type = "components", data = flowers, planes = ~ main(Species)
  ))
  expect_identical(
    figure$layout$updatemenus[[1]]$buttons[[1]]$label, "main(Species)"
  )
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
  tips <- unit_tips(map, tip_options(), character(), rep(1:2, c(14, 21)))
  expect_identical(unlist(labels$hovertext), tip_text(tips, map$unit))
  expect_equal(unlist(labels$customdata[[7]]), glyph_ref(map)[map$unit[7], ])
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
  prototypes <- figure$data[[3]]
  expect_identical(prototypes$hoverinfo, "none")
  expect_match(unlist(prototypes$hovertext)[3], "^<b>Unit 3</b>")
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
  expect_equal(
    unlist(points$customdata[[2]]),
    glyph_ref(map)[which(hits > 0)[2], ]
  )
  expect_match(
    unlist(empty$hovertext)[1],
    paste0("^<b>Unit ", which(hits == 0)[1], "</b><br>no observation")
  )
  expect_identical(points$marker$sizemode, "area")
  expect_equal(points$marker$sizeref, 2 * max(hits) / 24^2)
  ## coloured by numbers or by levels
  value <- map$prototypes[, 1]
  figure <- plotly_built(som_plotly(map, type = "mds", fill = value))
  points <- figure$data[[3]]
  expect_equal(unlist(points$marker$color), value[hits > 0])
  expect_match(
    unlist(points$hovertext)[1],
    paste0("<br>value: ", signif(value[hits > 0][1], 3), "$")
  )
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
  ## the viridis scale, as the u-matrix of the flat displays, and the
  ## contour lines at the levels of the smooth u-matrix
  expect_identical(surface$colorscale, colour_scale())
  levels <- landscape_levels(expected$distance)
  expect_identical(surface$contours$z$show, TRUE)
  expect_equal(
    unlist(surface$contours$z[c("start", "end", "size")]),
    c(start = levels[1], end = levels[length(levels)], size = 0.1)
  )
  expect_equal(diff(levels), rep(0.1, length(levels) - 1L))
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
  expect_identical(
    unlist(points$hovertext)[3],
    paste0("<b>flower 3&amp;</b><br>unit ", map$unit[3])
  )
  ## the width of the kernel of the smooth u-matrix (#206)
  wide <- plotly_built(som_plotly(map, type = "surface", sigma = 1))
  expect_equal(
    as.vector(t(wide$data[[1]]$z)),
    distance_surface(map, nx = 71, ny = 51, sigma = 1)$distance
  )
  ## the glyph of the unit of each observation
  expect_identical(points$hoverinfo, "none")
  expect_equal(unlist(points$customdata[[3]]), glyph_ref(map)[map$unit[3], ])
  ## coloured by levels or by numbers, named by the column
  figure <- plotly_built(som_plotly(map, type = "surface", values = iris$Species))
  expect_identical(
    vapply(figure$data[-1], `[[`, "", "name"),
    levels(iris$Species)
  )
  expect_identical(figure$layout$legend$title$text, "Species")
  expect_match(unlist(figure$data[[2]]$hovertext)[1], "<br>Species: setosa$")
  ## with the values of the prototype and without the value
  figure <- plotly_built(som_plotly(map,
    type = "surface", values = iris$Species, tooltip = "prototype"
  ))
  points <- figure$data[[2]]
  expect_identical(points$hoverinfo, "text")
  expect_identical(
    unlist(points$hovertext)[1],
    paste0(
      "<b>flower 1&amp;</b><br>unit ", map$unit[1], "<br>",
      paste0("<br>", colnames(map$prototypes), ": ",
        signif(map$prototypes[map$unit[1], ], 3),
        collapse = ""
      )
    )
  )
  expect_length(
    figure_scripts(som_plotly(map, type = "surface", tooltip = NULL)), 0
  )
  figure <- plotly_built(som_plotly(map,
    type = "surface",
    values = iris$Petal.Length
  ))
  points <- figure$data[[2]]
  expect_equal(unlist(points$marker$color), iris$Petal.Length)
  expect_identical(points$marker$colorbar$title$text, "Petal.Length")
  ## the numbers take the viridis scale, the surface is grey
  expect_identical(
    figure$data[[1]]$colorscale, landscape_colours(grey = TRUE)
  )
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
  tips <- unit_tips(map, tip_options("prototype"), character(),
    max_variables = 2
  )
  expect_match(tips$prototype[1], "<br>and 2 more variables$")
  expect_null(tips$glyphs)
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
  ## a long name alone on its line
  expect_identical(
    item_lines(c("abcdefgh", "a", "b"), max_items = 5, width = 5),
    "<br>abcdefgh,<br>a, b"
  )
  ## the lines left to the box of the glyphs
  expect_identical(
    item_lines(c("a b", "c&"), max_items = 1, width = NULL),
    "<br><span style=\"white-space: nowrap\">a b</span><br>and 1 more"
  )
  ## maps without names, and without vectors
  bare <- fit(som_model(som_grid(3, 2)), unname(scale(iris[1:4])))
  expect_identical(observation_labels(bare)[2], "observation 2")
  relational <- fit(som_model(som_grid(3, 2)), dist(scale(iris[1:4])))
  tips <- unit_tips(
    relational, tip_options(c("glyph", "prototype")),
    character()
  )
  expect_identical(tips$prototype, rep("", 6))
  expect_null(tips$glyphs)
  expect_identical(
    tips$text[1],
    paste0("<b>Unit 1</b><br>", sum(relational$unit == 1), " observations")
  )
  expect_identical(html_escape("<a & b>"), "&lt;a &amp; b&gt;")
  expect_identical(format_values(c(1.23456, 100)), c("1.23", "100"))
  expect_identical(format_values(factor("a")), "a")
})

test_that("som_plotly() shows the chosen parts of the tooltips", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  hits <- tabulate(map$unit, map$model$grid$size)
  groups <- rep(1:2, c(14, 21))
  k <- which(hits == 1)[1]
  ## the index and the number of observations only
  for (tooltip in list(NULL, character())) {
    figure <- som_plotly(map, fill = groups, borders = groups, tooltip = tooltip)
    expect_length(figure_scripts(figure), 0)
    hover <- plotly_built(figure)$data[[2]]
    expect_identical(hover$hoverinfo, "text")
    expect_null(hover$customdata)
    expect_identical(
      unlist(hover$hovertext)[k],
      paste0("<b>Unit ", k, "</b><br>1 observation")
    )
  }
  ## the parts, partially matched, in a fixed order
  figure <- plotly_built(som_plotly(map,
    fill = groups, borders = groups,
    tooltip = c("proto", "val", "group", "obs")
  ))
  expect_identical(
    unlist(figure$data[[2]]$hovertext)[k],
    paste0(
      "<b>Unit ", k, "</b><br>1 observation, group ", groups[k], "<br>",
      "flower ", which(map$unit == k), "&amp;<br>groups: ", groups[k], "<br>",
      paste0("<br>", colnames(map$prototypes), ": ",
        signif(map$prototypes[k, ], 3),
        collapse = ""
      )
    )
  )
  ## the scale and the direction of the stars
  figure <- plotly_built(som_plotly(map,
    type = "u_matrix", tooltip = "glyph", global_scale = TRUE, clock = TRUE
  ))
  hover <- figure$data[[1]]
  scaled <- glyph_ref(map, global_scale = TRUE)
  expect_equal(unlist(hover$customdata[[2]]), scaled[2, ])
  expect_equal(unlist(hover$meta$mean), scaled[nrow(scaled), ])
  expect_true(hover$meta$clock)
  ## the variables are not named on the glyphs beyond eight
  set.seed(1)
  wide <- fit(som_model(som_grid(3, 2)), matrix(rnorm(90), 10))
  hover <- plotly_built(som_plotly(wide))$data[[3]]
  expect_null(hover$meta$variables)
  expect_length(unlist(hover$customdata[[1]]), 9)
  ## the other glyphs and their size
  figure <- plotly_built(som_plotly(map,
    type = "mds", glyph = "ba", glyph_size = 200
  ))
  meta <- figure$data[[3]]$meta
  expect_identical(meta$glyph, "bars")
  expect_equal(meta$size, 200)
  ## the bars have the colours of the variables of the glyphs of the map
  bars <- plotly_built(som_plotly(map, type = "prototypes", glyph = "bars"))
  expect_identical(
    unlist(meta$colours),
    vapply(bars$data[2:5], function(trace) trace$fillcolor, "")
  )
  expect_null(plotly_built(som_plotly(map))$data[[3]]$meta$colours)
  ## a map without vector prototypes has no glyph
  relational <- fit(som_model(som_grid(3, 2)), dist(scale(iris[1:4])))
  figure <- som_plotly(relational, tooltip = c("glyph", "prototype"))
  expect_length(figure_scripts(figure), 0)
  expect_identical(plotly_built(figure)$data[[3]]$hoverinfo, "text")
})

test_that("the glyphs of the tooltips draw the observations of the units", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  parts <- c("observations", "glyph", "data")
  figure <- som_plotly(map, tooltip = parts)
  expect_length(figure_scripts(figure), 1)
  data <- plotly_built(figure)
  ## the observations of each unit, once for the figure, rescaled with the
  ## prototypes and their mean
  members <- data$layout$meta$members
  expect_length(members, grid$size)
  all <- rbind(map$prototypes, colMeans(map$prototypes), map$data)
  scaled <- round(1000 * unname(sweep(
    sweep(all, 2, apply(all, 2, min)), 2,
    apply(all, 2, function(v) diff(range(v))), "/"
  )))
  observations <- scaled[-seq_len(grid$size + 1), ]
  k <- which(tabulate(map$unit, grid$size) > 1)[1]
  expect_equal(
    do.call(rbind, lapply(members[[k]], unlist)),
    observations[map$unit == k, ],
    ignore_attr = TRUE
  )
  expect_length(members[[which(tabulate(map$unit, grid$size) == 0)[1]]], 0)
  ## the prototypes on the same scale, and the unit of each point
  hover <- data$data[[length(data$data)]]
  expect_equal(unlist(hover$customdata[[k]]), scaled[k, ])
  expect_equal(unlist(hover$meta$mean), scaled[grid$size + 1, ])
  expect_identical(unlist(hover$meta$unit_of), seq_len(grid$size))
  ## the labels give the unit of each observation
  data <- plotly_built(som_plotly(map, type = "labels", tooltip = parts))
  expect_identical(unlist(data$data[[2]]$meta$unit_of), unname(map$unit))
  ## at most max_members observations of each unit, evenly spread
  glyphs <- tooltip_glyphs(map$prototypes, seq_len(grid$size), grid$size,
    "stars", 120, FALSE, FALSE,
    members = list(values = map$data, units = map$unit), max_members = 2L
  )
  crowded <- which.max(tabulate(map$unit, grid$size))
  rows <- which(map$unit == crowded)
  expect_equal(
    do.call(rbind, lapply(glyphs$members[[crowded]], unclass)),
    observations[rows[c(1, length(rows))], ],
    ignore_attr = TRUE
  )
  ## not without the glyphs, nor where the glyphs are not the prototypes
  no_members <- function(...) {
    expect_null(plotly_built(som_plotly(map, ...))$layout$meta$members)
  }
  no_members(tooltip = c("observations", "data"))
  no_members(type = "data", tooltip = parts)
  no_members(type = "prototypes", values = map$prototypes[, 1:2], tooltip = parts)
  data <- plotly_built(som_plotly(map, type = "prototypes", tooltip = parts))
  expect_length(data$layout$meta$members, grid$size)
  ## a map without vector prototypes has no glyphs to draw them in
  relational <- fit(som_model(som_grid(3, 2)), dist(scale(iris[1:4])))
  expect_null(
    plotly_built(som_plotly(relational, tooltip = parts))$layout$meta$members
  )
  ## the training data are needed
  map$data <- NULL
  expect_error(
    som_plotly(map, tooltip = parts),
    class = "yasomi_error_missing_data"
  )
  expect_snapshot(som_plotly(map, tooltip = parts), error = TRUE)
})

test_that("the glyphs of the tooltips of wide maps draw the variables shown", {
  skip_if_not_installed("plotly")
  withr::local_seed(1)
  x <- matrix(stats::rnorm(200 * 120), 200)
  x[, 1:3] <- x[, 1:3] + rep(c(0, 4), each = 100)
  colnames(x) <- paste0("w", 1:120)
  map <- fit(som_model(som_grid(5, 4)), reduced_data(x, rank = 3))
  ## the trace of the tooltips
  tips <- function(figure) {
    Filter(function(trace) !is.null(trace$hovertext), plotly_built(figure)$data)[[1]]
  }
  ## more than 100 variables: no glyph, silently unless asked for
  hover <- tips(som_plotly(map))
  expect_identical(hover$hoverinfo, "text")
  expect_null(hover$meta$tooltip)
  expect_snapshot(
    figure <- som_plotly(map, tooltip = c("glyph", "prototype"))
  )
  hover <- tips(figure)
  expect_null(hover$meta$tooltip)
  expect_match(unlist(hover$hovertext)[1], "<br>w1: ")
  ## the component planes draw the glyphs of their variables
  figure <- som_plotly(map, type = "components", variables = c("w7", "w2"))
  hover <- tips(figure)
  expect_identical(unlist(hover$meta$variables), c("w7", "w2"))
  expect_identical(hover$meta$highlight, 1L)
  prototypes <- original_prototypes(map, c(7, 2))
  scaled <- round(1000 * unname(sweep(
    sweep(prototypes, 2, apply(prototypes, 2, min)), 2,
    apply(prototypes, 2, function(v) diff(range(v))), "/"
  )))
  expect_equal(
    do.call(rbind, lapply(hover$customdata, unlist)), scaled,
    ignore_attr = TRUE
  )
  ## too many planes for a glyph
  wide <- som_plotly(map, type = "components", variables = colnames(x)[1:101])
  expect_null(tips(wide)$meta$tooltip)
  ## the variables of the data keep their glyphs
  small <- fit(som_model(som_grid(5, 4)), x[, 1:100])
  hover <- tips(som_plotly(small))
  expect_length(hover$meta$mean, 100)
})

test_that("the glyphs of maps of reduced data draw the projections (#67)", {
  skip_if_not_installed("plotly")
  ## all the principal axes: the projections are the observations
  X <- scale(iris[1:4])
  model <- som_model(som_grid(5, 4))
  map <- fit(model, X)
  reduced <- fit(model, reduced_data(X, rank = 4))
  members <- function(map) {
    figure <- som_plotly(map, tooltip = c("glyph", "data"))
    members <- plotly_built(figure)$layout$meta$members
    do.call(rbind, lapply(unlist(members, recursive = FALSE), unlist))
  }
  ## in thousandths of their ranges, rounded
  expect_lte(max(abs(members(reduced) - members(map))), 1)
  expect_identical(nrow(members(reduced)), nrow(X))
  ## the projections on two axes
  two <- fit(model, reduced_data(X, rank = 2))
  expect_identical(ncol(members(two)), 4L)
})

test_that("the scales of the colours handle missing and equal values", {
  skip_if_not_installed("viridisLite")
  expect_identical(scale_limits(c(NA, NA)), c(0, 1))
  expect_identical(scale_limits(c(2, NA, 2)), c(1.5, 2.5))
  expect_identical(scale_limits(c(3, 1, NA)), c(1, 3))
  colours <- scale_colours(c(1, NA, 3, 5), c(1, 3))
  expect_identical(colours[2], "#7F7F7F")
  expect_identical(colours[4], colours[3])
  scale <- colour_scale(3)
  expect_equal(vapply(scale, `[[`, 0, 1), c(0, 0.5, 1))
})

test_that("som_plotly() draws the glyphs of the prototypes", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  options <- list(glyph = "lines", global_scale = FALSE, clock = FALSE)
  ## the lines: a single trace of paths, as fortify(), and the vertices of
  ## a highlighted variable
  figure <- plotly_built(som_plotly(map, type = "prototypes", glyph = "lines"))
  expect_length(figure$data, 4)
  expect_identical(figure$data[[1]]$line$color, "#D9D9D9")
  lines <- figure$data[[2]]
  data <- som_fit_display(map, "prototypes", options, character())$data
  x <- unlist(lapply(lines$x, function(v) if (is.null(v)) NA else v))
  expect_equal(x, unlist(lapply(split(data$x, data$group), c, NA)),
    ignore_attr = TRUE
  )
  expect_identical(lines$line$color, "rgba(0, 0, 0, 1)")
  ## the tooltips draw the same glyphs
  hover <- figure$data[[3]]
  expect_identical(hover$meta$glyph, "lines")
  expect_equal(unlist(hover$customdata[[4]]), glyph_ref(map)[4, ])
  ## the stars are closed
  options$glyph <- "stars"
  figure <- plotly_built(som_plotly(map,
    type = "prototypes", glyph = "stars", global_scale = TRUE
  ))
  expect_length(trace_polygons(figure$data[[2]]), grid$size)
  expect_identical(figure$data[[3]]$meta$glyph, "stars")
  expect_equal(
    unlist(figure$data[[3]]$customdata[[4]]),
    glyph_ref(map, global_scale = TRUE)[4, ]
  )
  ## the bars: a filled trace per variable, in the legend
  figure <- plotly_built(som_plotly(map,
    type = "prototypes", glyph = "bars", borders = rep(1:2, c(14, 21))
  ))
  bars <- figure$data[2:5]
  expect_identical(
    vapply(bars, `[[`, "", "name"),
    colnames(map$prototypes)
  )
  expect_identical(
    vapply(bars, `[[`, "", "fillcolor"),
    c("#F8766D", "#7CAE00", "#00BFC4", "#C77CFF")
  )
  options$glyph <- "bars"
  data <- som_fit_display(map, "prototypes", options, character())$data
  rects <- trace_polygons(bars[[2]])
  expect_length(rects, grid$size)
  second <- data[data$variable == "Sepal.Width", ][2, ]
  expect_equal(rects[[2]]$x, c(second$xmin, second$xmax, second$xmax, second$xmin))
  expect_equal(rects[[2]]$y, c(second$ymin, second$ymin, second$ymax, second$ymax))
  expect_identical(figure$layout$legend$title$text, "variable")
  expect_length(figure$data, 7)
  ## more than twelve variables have no legend
  set.seed(2)
  wide <- fit(som_model(som_grid(3, 2)), matrix(rnorm(260), 20))
  figure <- plotly_built(som_plotly(wide, type = "prototypes", glyph = "bars"))
  expect_false(any(vapply(figure$data[2:14], `[[`, TRUE, "showlegend")))
  expect_null(figure$layout$legend)
})

test_that("som_plotly() draws the glyphs of the data", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  hits <- tabulate(map$unit, grid$size)
  ## the observations, transparent
  figure <- plotly_built(som_plotly(map, type = "data", glyph = "lines"))
  lines <- figure$data[[2]]
  expect_identical(lines$line$color, "rgba(0, 0, 0, 0.4)")
  expect_identical(sum(is.na(unlist(lapply(lines$x, function(v) {
    if (is.null(v)) NA else v
  })))), 150L)
  ## the tooltips draw the observations of the units, rescaled as the
  ## display
  hover <- figure$data[[3]]
  expect_identical(hover$meta$glyph, "lines")
  k <- which(hits == 2)[1]
  series <- hover$customdata[[k]]
  expect_length(series, 2)
  data <- rbind(map$data, colMeans(map$data))
  scaled <- sweep(
    sweep(data, 2, apply(data, 2, min)), 2,
    apply(data, 2, function(v) diff(range(v))), "/"
  )
  expect_equal(
    unlist(series[[2]]),
    round(1000 * unname(scaled[which(map$unit == k)[2], ]))
  )
  expect_equal(
    unlist(hover$meta$mean),
    round(1000 * unname(scaled[nrow(scaled), ]))
  )
  expect_length(hover$customdata[[which(hits == 0)[1]]], 0)
  ## the counts of the levels of a factor, as bars and in the tooltips
  figure <- plotly_built(som_plotly(map,
    type = "data", values = iris$Species, glyph = "bars"
  ))
  bars <- figure$data[2:4]
  expect_identical(vapply(bars, `[[`, "", "name"), levels(iris$Species))
  expect_identical(figure$layout$legend$title$text, "Species")
  hover <- figure$data[[5]]
  counts <- table(factor(map$unit, levels = seq_len(grid$size)), iris$Species)
  k <- which(counts[, "versicolor"] > 0 & counts[, "virginica"] > 0)[1]
  expect_match(unlist(hover$hovertext)[k], paste0(
    "<br>versicolor: ", counts[k, "versicolor"],
    "<br>virginica: ", counts[k, "virginica"], "$"
  ))
  ## no value for an empty unit
  expect_match(
    unlist(hover$hovertext)[which(hits == 0)[1]],
    "<br>no observation$"
  )
  ## the tooltips draw the bars of the counts, on a common scale, in the
  ## colours of the levels
  expect_identical(hover$meta$glyph, "bars")
  expect_identical(
    unlist(hover$meta$colours),
    vapply(bars, function(trace) trace$fillcolor, "")
  )
  drawn <- counts[rowSums(counts) > 0, ]
  expect_equal(
    unlist(hover$customdata[[k]]),
    round(1000 * as.vector(counts[k, ]) / max(drawn))
  )
  expect_equal(
    unlist(hover$meta$mean),
    round(1000 * colMeans(drawn) / max(drawn)),
    ignore_attr = TRUE
  )
  expect_identical(unlist(hover$meta$variables), levels(iris$Species))
  ## the glyphs of other values of a map without vector prototypes
  relational <- fit(som_model(som_grid(3, 2)), dist(scale(iris[1:4])))
  figure <- som_plotly(relational,
    type = "data", values = iris$Species, glyph = "bars"
  )
  ## the highlight of a variable and the tooltips
  expect_length(figure_scripts(figure), 2)
  expect_identical(plotly_built(figure)$data[[5]]$hoverinfo, "none")
  ## the prototypes display draws the values given in the tooltips too
  values <- matrix(seq_len(12), ncol = 2)
  figure <- plotly_built(som_plotly(relational,
    type = "prototypes", values = values
  ))
  hover <- highlight_traces(figure)$tips[[1]]
  expect_equal(unlist(hover$customdata[[1]]), c(0, 0))
  expect_identical(unlist(hover$meta$variables), c("V1", "V2"))
})

test_that("som_plotly() converts the training from autoplot()", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  map <- plotly_map()
  figure <- plotly_built(som_plotly(map, type = "training"))
  expect_gt(length(figure$data), 0)
  adaptive <- fit(
    update(map$model, algorithm = som_batch(adaptive = TRUE)),
    iris[1:4]
  )
  figure <- plotly_built(som_plotly(adaptive, type = "weights"))
  expect_length(figure$data, 4)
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

test_that("every figure of som_plotly() supports touch screens", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  tree <- super_cluster(map, k = 3)
  description <- describe_units(map, clusters = tree)
  set.seed(1)
  figures <- list(
    som_plotly(map),
    som_plotly(map, type = "components"),
    som_plotly(map, type = "surface"),
    som_plotly(tree, k = 2:4),
    som_plotly(description),
    som_plotly(description, type = "heatmap"),
    som_plotly(project_graph(map, cbind(1:149, 2:150))),
    som_plotly(variable_importance(map, n_perm = 2))
  )
  for (figure in figures) {
    ## the script, last (see figure_scripts()), and the stylesheet
    figure_scripts(figure)
    dependencies <- Filter(
      function(dependency) identical(dependency$name, "yasomi-plotly"),
      figure$dependencies
    )
    expect_length(dependencies, 1)
    expect_identical(dependencies[[1]]$stylesheet, "yasomi-plotly.css")
  }
  css <- file.path(dependencies[[1]]$src$file, "yasomi-plotly.css")
  expect_match(
    paste(readLines(css), collapse = "\n"), ".modebar-btn",
    fixed = TRUE
  )
  expect_match(touch_script(), "^// Touch screens")
  expect_match(touch_script(), "Plotly.Fx.hover(el, down", fixed = TRUE)
  ## the units of the points of the tooltips, for the taps
  tipped <- function(figure) {
    Filter(function(trace) !is.null(trace$hovertext), plotly_built(figure)$data)
  }
  hover <- tipped(som_plotly(map, tooltip = NULL))
  expect_length(hover, 1)
  expect_identical(hover[[1]]$meta$unit_of, seq_len(map$model$grid$size))
  labels <- tipped(som_plotly(map, type = "labels", tooltip = NULL))
  expect_identical(labels[[1]]$meta$unit_of, unname(map$unit))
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
  ## the arguments of the glyphs apply to the tooltips
  expect_no_warning(som_plotly(map,
    clock = TRUE, global_scale = TRUE, glyph = "stars", glyph_size = 80
  ))
  expect_no_warning(som_plotly(map, type = "surface", tooltip = "glyph"))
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
      som_plotly(map, colour = "red")
      som_plotly(list())
      som_plotly(map, tooltip = 1)
      som_plotly(map, clock = NA)
      som_plotly(map, glyph_size = 0)
    },
    error = TRUE
  )
  ## the messages of match.arg() change with the versions of R
  expect_error(som_plotly(map, type = "volume"), "should be one of")
  expect_error(som_plotly(map, tooltip = "names"), "should be one of")
  expect_error(som_plotly(map, glyph = "circles"), "should be one of")
  expect_snapshot(figure <- som_plotly(map, glyph = "lines", clock = TRUE))
  expect_no_warning(som_plotly(map,
    type = "data", tooltip = "glyph", glyph_size = 100, glyph = "stars",
    clock = TRUE
  ))
  skip_if_not_installed("ggplot2")
  expect_snapshot(
    figure <- som_plotly(map,
      type = "training", tooltip = "glyph", glyph_size = 100
    )
  )
})

test_that("som_plotly() links the observations with other views", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  keys <- as.character(seq_len(150))
  pts <- map$model$grid$pts
  for (type in c("hits", "u_matrix", "components", "prototypes", "data")) {
    figure <- som_plotly(map, type = type, link = flowers)
    built <- plotly::plotly_build(figure)
    expect_true("crosstalk" %in% vapply(built$dependencies, `[[`, "", "name"))
    data <- plotly_built(figure)
    linked <- data$data[[length(data$data)]]
    expect_identical(linked$key, keys)
    expect_identical(linked$set, "flowers")
    expect_identical(linked$hoverinfo, "skip")
    expect_identical(linked$marker$opacity, 0)
    positions <- spread_positions(unname(map$unit), pts, 0.35)
    expect_equal(cbind(linked$x, linked$y), positions)
    ## the other traces carry no key
    expect_true(all(vapply(data$data[-length(data$data)], function(trace) {
      is.null(trace$key)
    }, logical(1))))
    expect_identical(data$highlight$on, "plotly_selected")
    expect_identical(data$highlight$off, "plotly_deselect")
    expect_identical(data$highlight$ctGroups, "flowers")
    expect_identical(data$highlight$selected$marker$color, "#D62728")
    expect_identical(as.character(data$layout$dragmode), "select")
    expect_linked_selection(figure)
  }
  ## the cells of the units are smaller on the full u-matrix
  data <- plotly_built(som_plotly(map,
    type = "u_matrix", form = "full", link = flowers
  ))
  linked <- data$data[[length(data$data)]]
  expect_equal(
    cbind(linked$x, linked$y), spread_positions(unname(map$unit), pts, 0.2)
  )
  ## keys given by a column
  named <- data.frame(name = paste("flower", 1:150), iris)
  shared <- crosstalk::SharedData$new(named, key = ~name, group = "names")
  data <- plotly_built(som_plotly(map,
    type = "labels", values = iris$Species, link = shared
  ))
  linked <- data$data[[length(data$data)]]
  expect_identical(linked$key, named$name)
  expect_identical(linked$set, "names")
})

test_that("som_plotly() links the projection and the landscape", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  keys <- as.character(seq_len(150))
  ## the points of the projection
  figure <- som_plotly(map, type = "projection", link = flowers)
  data <- plotly_built(figure)
  keyed <- Filter(function(trace) !is.null(trace$key), data$data)
  expect_length(keyed, 1L)
  expect_identical(keyed[[1]]$key, keys)
  expect_identical(keyed[[1]]$hoverinfo, "text")
  expect_linked_selection(figure)
  ## without the data, at the prototypes
  bare <- plotly_map(keep_data = FALSE)
  data <- plotly_built(som_plotly(bare, type = "projection", link = flowers))
  keyed <- Filter(function(trace) !is.null(trace$key), data$data)
  expect_length(keyed, 1L)
  prototypes <- data$data[[length(data$data) - 1L]]
  unit <- unname(bare$unit)
  expect_equal(keyed[[1]]$x, prototypes$x[unit])
  expect_equal(keyed[[1]]$y, prototypes$y[unit])
  ## the points of the landscape, one trace per species, selected by a click
  figure <- som_plotly(map,
    type = "surface", values = iris$Species, link = flowers
  )
  data <- plotly_built(figure)
  expect_linked_selection(figure)
  keyed <- Filter(function(trace) !is.null(trace$key), data$data)
  expect_identical(
    lapply(keyed, `[[`, "key"), unname(split(keys, iris$Species))
  )
  expect_identical(unique(vapply(keyed, `[[`, "", "set")), "flowers")
  expect_identical(data$highlight$on, "plotly_click")
  expect_identical(data$highlight$off, "plotly_doubleclick")
  expect_identical(data$highlight$selected$marker$size, 5)
})

test_that("som_plotly() checks the link", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  expect_warning(
    figure <- som_plotly(map, type = "mds", link = flowers),
    class = "yasomi_warning_unused_argument"
  )
  data <- plotly_built(figure)
  expect_true(all(vapply(data$data, function(trace) {
    is.null(trace$key)
  }, logical(1))))
  expect_linked_selection(figure, linked = FALSE)
  expect_linked_selection(som_plotly(map), linked = FALSE)
  expect_error(
    som_plotly(map, link = crosstalk::SharedData$new(iris[1:10, ])),
    class = "yasomi_error_dimension"
  )
  expect_snapshot(error = TRUE, {
    som_plotly(map, link = iris)
    som_plotly(map, link = crosstalk::SharedData$new(iris[1:10, ]))
  })
})

test_that("the menu of the groups of a linked map selects their observations", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  groups <- rep(c(3L, 1L), length.out = 35)
  groups[2] <- NA
  for (type in c("hits", "components")) {
    figure <- som_plotly(map, type = type, borders = groups, link = flowers)
    data <- plotly_built(figure)
    linked <- data$data[[length(data$data)]]
    expect_identical(linked$meta$groups, as.character(groups)[map$unit])
    menus <- data$layout$updatemenus
    menu <- menus[[length(menus)]]
    expect_identical(menu$name, "yasomi-groups")
    expect_identical(menu$direction, "up")
    labels <- vapply(menu$buttons, `[[`, "", "label")
    expect_identical(labels, c("no group", "group 1", "group 3"))
    expect_identical(
      lapply(menu$buttons, `[[`, "args"), list(list(NULL), list("1"), list("3"))
    )
    expect_true(all(vapply(menu$buttons, `[[`, "", "method") == "skip"))
    hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
    expect_true(group_script() %in% hooks)
  }
  ## the variables keep their own menu on the component planes
  expect_length(menus, 2L)
  ## the levels of a factor, and no menu without groups or without link
  super <- factor(c("b", "a")[rep(1:2, length.out = 35)],
    levels = c("c", "b", "a")
  )
  data <- plotly_built(som_plotly(map, borders = super, link = flowers))
  menu <- data$layout$updatemenus[[1]]
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"), c("no group", "group b", "group a")
  )
  data <- plotly_built(som_plotly(map, link = flowers))
  expect_null(data$layout$updatemenus)
  figure <- som_plotly(map, borders = groups)
  expect_null(plotly_built(figure)$layout$updatemenus)
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_false(group_script() %in% hooks)
})

test_that("a flat landscape has no contour lines", {
  skip_if_not_installed("plotly")
  map <- fit(
    som_model(som_grid(2, 1), init = som_init_given(rbind(c(0, 0), c(0, 0)))),
    matrix(0, 4, 2)
  )
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_null(figure$data[[1]]$contours)
})
