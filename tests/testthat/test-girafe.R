## The displays of ggiraph (#148): the figures of autoplot() with a layer of
## tooltips, checked in the data of the ggplot objects, and the glyphs of
## the tooltips written as SVG.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

test_that("som_girafe() adds tooltips to the displays of autoplot()", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  types <- c(
    "hits", "u_matrix", "components", "prototypes", "data", "labels",
    "projection", "mds"
  )
  for (type in types) {
    plot <- som_girafe(map, type = type, ggplot = TRUE)
    expect_s3_class(plot, "ggplot")
    static <- ggplot2::autoplot(map, type = type)
    ## the layers of autoplot(), then those of the tooltips
    extra <- if (type == "projection") 2L else 1L
    expect_length(plot$layers, length(static$layers) + extra)
    data <- hover_data(plot)
    ## every unit has a tooltip, its unit as data_id
    expect_setequal(as.integer(unique(data$data_id)), seq_len(size))
    tooltips <- sub("^<div style=\"max-width:[0-9.]+px\">", "", unit_tooltips(data, size))
    expect_true(all(startsWith(tooltips, paste0("<b>Unit ", seq_len(size), "</b>"))))
  }
})

test_that("the tooltips of som_girafe() are those of som_plotly()", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  groups <- rep(1:5, length.out = size)
  fill <- seq_len(size) / 2
  plot <- som_girafe(map,
    fill = fill, borders = groups, tooltip = c("group", "value"),
    ggplot = TRUE
  )
  tips <- unit_tips(map, tip_options(c("group", "value")), "tooltip", groups)
  expected <- tip_text(tips, seq_len(size), fill_value(fill, "fill"))
  expect_identical(unit_tooltips(hover_data(plot), size), expected)
  expect_match(expected[3], "<b>Unit 3</b><br>.*, group 3<br>fill: 1.5")
  ## the glyphs of the prototypes, stars by default
  plot <- som_girafe(map, tooltip = "glyph", ggplot = TRUE)
  tooltips <- unit_tooltips(hover_data(plot), size)
  tips <- unit_tips(map, tip_options("glyph"), "tooltip")
  svg <- glyph_svg(tips$glyphs$values[[7]], tips$glyphs$meta)
  expect_identical(
    tooltips[7],
    paste0(
      "<div style=\"max-width:", svg_number(max(svg$width, 180)), "px\">",
      tips$text[7], "</div>", svg$svg
    )
  )
  ## the stars of the four variables, named
  expect_match(tooltips[7], "<svg width=")
  expect_length(gregexpr("<polygon", tooltips[7])[[1]], 2L)
  expect_match(tooltips[7], ">Petal.Width</text>", fixed = TRUE)
  ## no tooltip but the unit and its count
  plot <- som_girafe(map, tooltip = NULL, ggplot = TRUE)
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_identical(tooltips, unit_tips(map, tip_options(NULL), "tooltip")$text)
  expect_error(
    som_girafe(map, tooltip = "data"),
    "should be one of"
  )
})

test_that("the cells of a full u-matrix have the distances of their neighbours", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  plot <- som_girafe(map,
    type = "u_matrix", form = "full", tooltip = "value", ggplot = TRUE
  )
  data <- hover_data(plot)
  um <- u_matrix(map, form = "full")
  between <- is.na(data$data_id)
  expect_true(any(between))
  expect_true(all(startsWith(
    data$tooltip[between], "distance between neighbours: "
  )))
  expect_true(all(grepl(
    "mean distance to the neighbours", data$tooltip[!between]
  )))
  ## the glyphs of the units, none between them
  plot <- som_girafe(map, type = "u_matrix", form = "full", ggplot = TRUE)
  data <- hover_data(plot)
  between <- is.na(data$data_id)
  expect_false(any(grepl("<svg", data$tooltip[between], fixed = TRUE)))
  expect_true(all(grepl("<svg", data$tooltip[!between], fixed = TRUE)))
  ## the smooth and polygon forms have the cells of the units
  for (form in c("smooth", "polygon")) {
    plot <- som_girafe(map, type = "u_matrix", form = form, ggplot = TRUE)
    data <- hover_data(plot)
    expect_false(anyNA(data$data_id))
    expect_identical(nrow(data), nrow(grid_cells(map$model$grid)))
  }
})

test_that("the component planes give the value of their variable", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  plot <- som_girafe(map, type = "components", ggplot = TRUE)
  data <- hover_data(plot)
  ## a unit in every plane, without glyph by default
  expect_identical(length(unique(data$PANEL)), 4L)
  expect_false(any(grepl("<svg", data$tooltip)))
  in_panel <- data[data$PANEL == 3, ]
  tooltips <- unit_tooltips(in_panel, size)
  expect_match(
    tooltips[5],
    paste0(
      "<b>Petal.Length: ", format_values(map$prototypes[5, 3]), "</b>"
    ),
    fixed = TRUE
  )
  ## the glyph when asked, the variable of the plane highlighted
  plot <- som_girafe(map,
    type = "components", variables = "Petal.Length",
    tooltip = c("value", "glyph"), ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_match(tooltips[5], "<svg")
  expect_match(tooltips[5], highlight_colour(), fixed = TRUE)
  expect_match(tooltips[5], "font-weight=\"bold\"", fixed = TRUE)
})

test_that("som_girafe() draws the planes of factors and formulas (#153)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("patchwork")
  map <- factor_map()
  grid <- map$model$grid
  size <- grid$size
  species <- levels(datasets::iris$Species)
  ## a plot per plane, each with the cells of its plane, which carry the
  ## value of the plane and the unit
  plot <- som_girafe(map, type = "components", ggplot = TRUE)
  expect_s3_class(plot, "patchwork")
  expect_length(plot, 3L)
  for (k in 1:3) {
    data <- hover_data(plot[[k]])
    expect_identical(nrow(data), nrow(grid_cells(grid)))
    expect_identical(length(unique(data$PANEL)), 1L)
  }
  tooltips <- unit_tooltips(hover_data(plot[[1]]), size)
  expect_match(
    tooltips[3],
    paste0(
      "<b>Petal.Length: ",
      format_values(map$prototypes[3, "Petal.Length"]), "</b>"
    ),
    fixed = TRUE
  )
  proportions <- species_proportions(map)
  tooltips <- unit_tooltips(hover_data(plot[[3]]), size)
  for (unit in c(1, 7, size)) {
    expect_match(tooltips[unit], species_text(proportions, unit), fixed = TRUE)
  }
  ## a formula of summaries of other data, with the observations
  flowers <- datasets::iris
  plot <- som_girafe(map,
    type = "components", data = flowers,
    planes = ~ main(Species) + mean(Sepal.Width), values = flowers$Species,
    ggplot = TRUE
  )
  units <- factor(map$unit, levels = seq_len(size))
  counts <- table(units, flowers$Species)
  hit <- which(rowSums(counts) > 0)[1]
  main <- which.max(counts[hit, ])
  tooltips <- unit_tooltips(hover_data(plot[[1]]), size)
  expect_match(
    tooltips[hit],
    paste0("<b>main(Species): ", species[main], "</b> ("),
    fixed = TRUE
  )
  expect_s3_class(
    som_girafe(map,
      type = "components", data = flowers, planes = ~ main(Species)
    ),
    "girafe"
  )
  ## numerical planes stay the facets of one plot
  plot <- som_girafe(map, type = "components", variables = 1:2, ggplot = TRUE)
  expect_false(inherits(plot, "patchwork"))
  expect_identical(length(unique(hover_data(plot)$PANEL)), 2L)
  ## the editor of the groups goes in every plot
  figure <- som_girafe(map, type = "components", edit_groups = TRUE)
  expect_s3_class(figure, "girafe")
  ## with the borders of super-clusters
  clusters <- super_cluster(map, k = 2)
  plot <- som_girafe(clusters,
    type = "components", data = flowers, planes = ~ main(Species),
    ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_match(tooltips[hit], "group", fixed = TRUE)
})

test_that("the glyph displays draw the glyphs of the units in their tooltips", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  ## the observations of each unit, lighter, and no glyph in empty units
  plot <- som_girafe(map, type = "data", glyph = "lines", ggplot = TRUE)
  tooltips <- unit_tooltips(hover_data(plot), size)
  counts <- tabulate(map$unit, size)
  hit <- which(counts > 1)[1]
  expect_length(gregexpr("<polyline", tooltips[hit])[[1]], counts[hit] + 1L)
  expect_match(tooltips[hit], "rgba(0,0,0,0.45)", fixed = TRUE)
  if (any(counts == 0)) {
    expect_false(grepl("<svg", tooltips[which(counts == 0)[1]]))
  }
  ## the counts of the levels of a factor, as bars
  plot <- som_girafe(map,
    type = "data", values = iris$Species, ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_match(tooltips[hit], "<rect", fixed = TRUE)
  expect_match(tooltips[hit], "setosa: |versicolor: |virginica: ")
})

test_that("the projection and the scaling have tooltips on their points", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  plot <- som_girafe(map, type = "projection", tooltip = NULL, ggplot = TRUE)
  observations <- hover_data(plot, length(plot$layers) - 1L)
  expect_identical(nrow(observations), nrow(iris))
  expect_identical(as.integer(observations$data_id), unname(map$unit))
  expect_identical(
    observations$tooltip[2],
    paste0("flower 2&amp;<br>unit ", map$unit[2])
  )
  prototypes <- hover_data(plot)
  expect_identical(as.integer(prototypes$data_id), seq_len(size))
  ## without the data, the prototypes only
  plot <- som_girafe(plotly_map(keep_data = FALSE),
    type = "projection", ggplot = TRUE
  )
  expect_length(
    plot$layers, length(ggplot2::autoplot(map, type = "projection")$layers) + 1L
  )
  ## every unit of the scaling, the empty ones too
  plot <- som_girafe(map,
    type = "mds", fill = factor(rep(1:2, length.out = size)),
    tooltip = "value", ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_match(tooltips[2], "factor\\(rep\\(1:2, length.out = size\\)\\): 2")
})

test_that("som_girafe() draws figures of ggiraph", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  groups <- rep(1:2, length.out = map$model$grid$size)
  figure <- som_girafe(map, type = "u_matrix", borders = groups)
  expect_s3_class(figure, "girafe")
  expect_match(figure$x$html, "data-id='1'", fixed = TRUE)
  expect_match(figure$x$settings$hover$css, highlight_colour(), fixed = TRUE)
  expect_identical(figure$x$settings$select$type, "none")
  ## the training has no tooltip
  expect_warning(
    figure <- som_girafe(map, type = "training", tooltip = "glyph"),
    class = "yasomi_warning_unused_argument"
  )
  expect_s3_class(figure, "girafe")
  expect_identical(
    length(som_girafe(map, type = "training", ggplot = TRUE)$layers),
    length(ggplot2::autoplot(map, type = "training")$layers)
  )
  adaptive <- fit(
    update(map$model, algorithm = som_batch(adaptive = TRUE)),
    map$data
  )
  expect_s3_class(som_girafe(adaptive, type = "weights"), "girafe")
  expect_identical(
    length(som_girafe(adaptive, type = "weights", ggplot = TRUE)$layers),
    1L
  )
  options <- som_girafe_options()
  expect_true(all(vapply(options, is.list, logical(1))))
  ## the toolbar stays on touch screens, without the zoom by a rectangle
  settings <- som_girafe(map)$x$settings
  expect_true(settings$toolbar$fixed)
  expect_true("zoom_rect" %in% settings$toolbar$hidden)
  expect_identical(settings$zoom$max, 5)
  expect_error(som_girafe(map, ggplot = "yes"), class = "rlang_error")
})

test_that("som_girafe() links its units with other views (#148)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("crosstalk")
  skip_if_not_installed("htmlwidgets")
  map <- plotly_map()
  size <- map$model$grid$size
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  figure <- som_girafe(map, link = flowers)
  ## the script, given the group and the keys of the observations of each
  ## unit, and crosstalk
  hook <- figure$jsHooks$render[[1]]
  expect_match(hook$code, "yasomiLink", fixed = TRUE)
  expect_identical(hook$data$group, "flowers")
  expect_length(hook$data$keys, size)
  expected <- lapply(seq_len(size), function(u) {
    as.character(flowers$key())[map$unit == u]
  })
  expect_identical(lapply(hook$data$keys, as.vector), expected)
  expect_null(hook$data$labels)
  expect_true("crosstalk" %in% vapply(figure$dependencies, `[[`, "", "name"))
  ## the menu of the groups with borders, on the displays on the grid
  groups <- rep(c(2, 1, NA), length.out = size)
  hook <- som_girafe(map, type = "u_matrix", borders = groups, link = flowers)$
    jsHooks$render[[1]]
  expect_identical(as.vector(hook$data$labels), c("1", "2"))
  expect_identical(as.vector(hook$data$groups), as.character(groups))
  ## none on the projection, whose points select their units too
  hook <- som_girafe(map, type = "projection", link = flowers)$
    jsHooks$render[[1]]
  expect_null(hook$data$labels)
  ## the super-clusters
  clusters <- super_cluster(map, k = 3)
  hook <- som_girafe(clusters, link = flowers)$jsHooks$render[[1]]
  expect_identical(as.vector(hook$data$groups), as.character(clusters$cluster))
  ## no script without link
  expect_null(som_girafe(map)$jsHooks$render)
  ## errors
  expect_snapshot(error = TRUE, {
    som_girafe(map, link = flowers, ggplot = TRUE)
    som_girafe(map, link = iris)
    som_girafe(map, link = crosstalk::SharedData$new(iris[1:10, ]))
  })
  expect_error(
    som_girafe(clusters, link = flowers, ggplot = TRUE),
    class = "yasomi_error_unsupported"
  )
  expect_warning(
    som_girafe(map, type = "training", link = flowers),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("som_girafe() edits the groups of the units (#148)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("htmlwidgets")
  map <- plotly_map()
  grid <- map$model$grid
  size <- grid$size
  groups <- rep(c(2, 1, NA), length.out = size)
  editor_hook <- function(figure) {
    hooks <- figure$jsHooks$render
    found <- Filter(function(hook) grepl("yasomiEditor", hook$code), hooks)
    expect_length(found, 1)
    found[[1]]
  }
  ## the static borders of autoplot(), lines of linewidth 1 (2.13 pixels)
  ## without an index of side
  static_borders <- function(figure) {
    lines <- regmatches(
      figure$x$html, gregexpr("<line [^>]*>", figure$x$html)
    )[[1]]
    sum(grepl("stroke-width='2.13'", lines) & !grepl("yasomi_side", lines))
  }
  figure <- som_girafe(map, type = "u_matrix", borders = groups)
  expect_gt(static_borders(figure), 0)
  expect_null(figure$jsHooks$render)
  figure <- som_girafe(map,
    type = "u_matrix", borders = groups, edit_groups = TRUE
  )
  expect_identical(static_borders(figure), 0L)
  hook <- editor_hook(figure)
  ## the script includes the core of the editor of som_plotly()
  expect_no_match(hook$code, "(^|\n) *// @include ")
  expect_match(hook$code, "var copyState", fixed = TRUE)
  sides <- grid_borders(grid, seq_len(size))
  expect_identical(as.vector(hook$data$from), sides$from)
  expect_identical(as.vector(hook$data$to), sides$to)
  expect_identical(as.vector(hook$data$labels), format_values(groups))
  expect_identical(as.vector(hook$data$groups), c("1", "2"))
  expect_identical(as.vector(hook$data$colours), editor_palette()[1:2])
  expect_identical(as.vector(hook$data$palette), editor_palette())
  expect_true(hook$data$insert)
  ## the layers of the editor, in the SVG: every side, a marker and a ring
  ## at each unit
  count <- function(attribute) {
    lengths(regmatches(
      figure$x$html, gregexpr(paste0(" ", attribute, "='"), figure$x$html)
    ))
  }
  expect_identical(count("yasomi_side"), nrow(sides))
  expect_equal(count("yasomi_unit"), size)
  expect_equal(count("yasomi_ring"), size)
  ## without groups nor groups in the tooltips
  hook <- editor_hook(som_girafe(map,
    type = "components", tooltip = "observations", edit_groups = TRUE
  ))
  expect_true(all(is.na(hook$data$labels)))
  expect_length(hook$data$groups, 0)
  expect_false(hook$data$insert)
  ## the super-clusters, whose hits are not filled by super-cluster, after
  ## the script of the link, whose menu the editor changes
  clusters <- super_cluster(map, k = 3)
  expect_match(som_girafe(clusters)$x$html, "super-cluster", fixed = TRUE)
  skip_if_not_installed("crosstalk")
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  figure <- som_girafe(clusters, link = flowers, edit_groups = TRUE)
  expect_no_match(figure$x$html, "super-cluster", fixed = TRUE)
  expect_identical(
    as.vector(editor_hook(figure)$data$labels),
    as.character(clusters$cluster)
  )
  codes <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_lt(
    grep("yasomiLink = ", codes, fixed = TRUE),
    grep("yasomiEditor = ", codes, fixed = TRUE)
  )
  ## the outline of the smooth u-matrix of a sphere clips the sides
  sphere <- fit(som_model(som_sphere(2)), scale(iris[1:4]))
  hook <- editor_hook(som_girafe(sphere,
    type = "u_matrix", form = "smooth", edit_groups = TRUE
  ))
  all_sides <- grid_borders(sphere$model$grid, seq_len(42))
  expect_gt(length(hook$data$from), 0)
  expect_lte(length(hook$data$from), nrow(all_sides))
  ## displays off the grid, errors
  expect_warning(
    som_girafe(map, type = "projection", edit_groups = TRUE),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(error = TRUE, {
    som_girafe(map, edit_groups = TRUE, ggplot = TRUE)
    som_girafe(map, edit_groups = NA)
  })
  expect_error(
    som_girafe(clusters, edit_groups = TRUE, ggplot = TRUE),
    class = "yasomi_error_unsupported"
  )
})

test_that("glyph_svg() draws the glyphs of the script of the tooltips", {
  meta <- list(
    glyph = "stars", size = 100, mean = c(500, 500, 500),
    variables = c("a", "b", "a name longer than sixteen")
  )
  svg <- glyph_svg(list(c(1000, 0, 500)), meta)
  ## the axes, the names, the mean and the star
  expect_match(svg$svg, "^<svg width=\"[0-9.]+\" height=\"[0-9.]+\" viewBox=")
  expect_match(svg$svg, "<path d=\"M0 0L50 0M0 0L-25 -43.3M0 0L-25 43.3\"",
    fixed = TRUE
  )
  expect_match(svg$svg, ">a name longer t…</text>", fixed = TRUE)
  expect_match(svg$svg, "points=\"50,0 0,0 -12.5,21.7\"", fixed = TRUE)
  expect_gt(svg$width, 100)
  ## from the top, clockwise
  clock <- glyph_svg(list(c(1000, 0, 500)), c(meta, list(clock = TRUE)))
  expect_match(clock$svg, "points=\"0,-50 0,0 -21.7,12.5\"", fixed = TRUE)
  ## a variable highlighted: its axis, its name and its dot
  chosen <- glyph_svg(list(c(1000, 0, 500)), c(meta, list(highlight = 1L)))
  expect_match(chosen$svg,
    sprintf("<path d=\"M0 0L50 0\" stroke=\"%s\" stroke-width=\"2\"/>", highlight_colour()),
    fixed = TRUE
  )
  expect_match(chosen$svg, "<circle cx=\"50\" cy=\"0\" r=\"3\"", fixed = TRUE)
  ## a highlight out of range, no size, no names, several series
  plain <- glyph_svg(
    list(c(1000, 0, 500), c(0, 1000, 500)),
    list(glyph = "stars", mean = 1:2, highlight = NA)
  )
  expect_false(grepl("<text|<circle|dasharray", plain$svg))
  expect_match(plain$svg, "fill=\"none\" stroke=\"rgba(0,0,0,0.45)\"",
    fixed = TRUE
  )
  expect_identical(plain$width, 124)
  expect_identical(glyph_svg(list(numeric(0)), meta), list(svg = "", width = 0))
})

test_that("glyph_svg() draws a single variable as a dash or a ray", {
  lines <- glyph_svg(list(1000), list(glyph = "lines", size = 90))
  expect_match(lines$svg, "points=\"9,0 81,0\"", fixed = TRUE)
  stars <- glyph_svg(list(1000), list(glyph = "stars", size = 100))
  expect_match(stars$svg, "points=\"0,0 50,0\"", fixed = TRUE)
})

test_that("glyph_svg() draws profiles and bars", {
  meta <- list(
    glyph = "lines", size = 90, mean = c(500, 500, 500),
    variables = c("a", "b", "c"), highlight = 2L
  )
  lines <- glyph_svg(list(c(1000, 0, 500), c(0, 0, 0)), meta)
  ## the axes, the axis highlighted, the mean, two profiles and two dots
  expect_match(lines$svg, "<path d=\"M15 0V54M45 0V54M75 0V54\"", fixed = TRUE)
  expect_length(gregexpr("<polyline", lines$svg)[[1]], 3L)
  expect_match(lines$svg, "points=\"15,0 45,54 75,27\"", fixed = TRUE)
  expect_length(gregexpr("<circle", lines$svg)[[1]], 2L)
  expect_match(lines$svg, "rotate(-45 15 60)", fixed = TRUE)
  ## bars in the colours of the variables, the others dimmed
  bars <- glyph_svg(
    list(c(1000, 0, 500)),
    c(
      list(glyph = "bars", colours = c("#111111", "#222222", "#333333")),
      meta[c("size", "mean", "variables", "highlight")]
    )
  )
  expect_match(bars$svg,
    "<rect x=\"3\" y=\"0\" width=\"24\" height=\"54\" fill=\"#111111\" fill-opacity=\"0.3\"/>",
    fixed = TRUE
  )
  expect_match(bars$svg, "fill=\"#222222\"/>", fixed = TRUE)
  expect_match(bars$svg, "<path d=\"M0 27H30M30 27H60M60 27H90\"", fixed = TRUE)
  ## without colours, grey bars and the variable highlighted in colour
  grey <- glyph_svg(list(c(1000, 0, 500)), list(
    glyph = "bars", size = 90, highlight = 2L
  ))
  expect_match(grey$svg, "fill=\"#A6A6A6\"", fixed = TRUE)
  expect_match(grey$svg, sprintf("fill=\"%s\"", highlight_colour()), fixed = TRUE)
  expect_identical(svg_number(c(0.04, -0.04, 1.25, 3)), c("0", "0", "1.2", "3"))
})

test_that("som_girafe() draws the super-clusters on the map", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  clusters <- super_cluster(map, k = 3)
  plot <- som_girafe(clusters, ggplot = TRUE)
  ## the hits filled by super-cluster, the super-cluster as group, no value
  static <- ggplot2::autoplot(clusters)
  expect_length(plot$layers, length(static$layers) + 1L)
  tooltips <- unit_tooltips(hover_data(plot), size)
  tips <- unit_tips(map, tip_options(), "tooltip", clusters$cluster)
  expect_identical(
    sub("<svg.*", "", tooltips[4]),
    sub("<svg.*", "", girafe_tooltips(tips, 4L, tip_text(tips, 4L)))
  )
  expect_match(tooltips[4], paste0(", group ", clusters$cluster[4], "<"),
    fixed = TRUE
  )
  expect_false(grepl("super-cluster:", tooltips[4], fixed = TRUE))
  ## a fill given has its value in the tooltips
  plot <- som_girafe(clusters,
    fill = seq_len(size), tooltip = "value", ggplot = TRUE
  )
  tooltips <- unit_tooltips(hover_data(plot), size)
  expect_match(tooltips[4], "seq_len(size): 4", fixed = TRUE)
  ## the components without glyphs unless asked
  plot <- som_girafe(clusters, type = "components", ggplot = TRUE)
  expect_false(any(grepl("<svg", hover_data(plot)$tooltip)))
  plot <- som_girafe(clusters,
    type = "components", tooltip = "glyph", ggplot = TRUE
  )
  expect_true(all(grepl("<svg", hover_data(plot)$tooltip)))
  expect_s3_class(som_girafe(clusters, type = "u_matrix"), "girafe")
  ## the observations of the units given as values
  plot <- som_girafe(clusters,
    type = "data", values = iris$Species, ggplot = TRUE
  )
  expect_identical(plot$labels$fill, "Species")
  ## the borders are those of the super-clusters
  expect_error(
    som_girafe(clusters, borders = clusters$cluster),
    "borders are those of the super-clusters"
  )
  expect_error(som_girafe(super_cluster(map)), "is not cut")
  expect_error(som_girafe(clusters, tooltip = "data"), "should be one of")
})

test_that("som_girafe() draws the descriptions of the units", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  clusters <- super_cluster(map, k = 3)
  description <- describe_units(map, clusters = clusters)
  plot <- som_girafe(description,
    tooltip = c("values", "glyph"), ggplot = TRUE
  )
  static <- ggplot2::autoplot(description)
  expect_length(plot$layers, length(static$layers) + 1L)
  data <- hover_data(plot)
  ## the units of a super-cluster are outlined together
  expect_setequal(unique(data$data_id), paste("group", 1:3))
  cells <- grid_cells(map$model$grid)
  expect_identical(
    data$data_id, paste("group", clusters$cluster[cells$unit])
  )
  tips <- description_tips(description, c("values", "glyph"), 2, 120)
  first <- match(1L, cells$unit)
  expect_identical(
    data$tooltip[first], girafe_tooltips(tips, 1L, tips$text[1])
  )
  expect_match(data$tooltip[first], "<b>Group ", fixed = TRUE)
  expect_match(data$tooltip[first], "<rect", fixed = TRUE)
  ## the descriptions of the units: the units are outlined alone
  plot <- som_girafe(describe_units(map), tooltip = NULL, ggplot = TRUE)
  data <- hover_data(plot)
  expect_identical(as.integer(data$data_id), cells$unit)
  expect_false(any(grepl("<svg", data$tooltip, fixed = TRUE)))
  ## the heat map, whose tiles have their tooltips
  plot <- som_girafe(description, type = "heatmap", ggplot = TRUE)
  data <- hover_data(plot)
  tiles <- ggplot2::fortify(description, type = "heatmap")
  expect_identical(data$tooltip, heatmap_tips(tiles))
  expect_identical(anyDuplicated(data$data_id), 0L)
  expect_s3_class(som_girafe(description), "girafe")
  expect_error(
    som_girafe(description, glyph_size = -1),
    class = "rlang_error"
  )
  expect_error(som_girafe(description, tooltip = "glyhp"), "should be one of")
})

test_that("glyph_svg() draws the test values of a description", {
  meta <- list(
    glyph = "tests", size = 100, threshold = 0.25,
    variables = c("a", "b", "c")
  )
  svg <- glyph_svg(list(c(1000, -100, -500)), meta)
  ## a bar per value from the centre, pale within the threshold
  expect_match(svg$svg,
    "<rect x=\"50\" y=\"2\" width=\"50\" height=\"9\" fill=\"#B2182B\"/>",
    fixed = TRUE
  )
  expect_match(svg$svg,
    paste0(
      "<rect x=\"45\" y=\"15\" width=\"5\" height=\"9\" fill=\"#2166AC\"",
      " fill-opacity=\"0.35\"/>"
    ),
    fixed = TRUE
  )
  ## the names of the strong values in bold black, the threshold dashed
  expect_match(svg$svg,
    "fill=\"#000000\" font-weight=\"bold\" text-anchor=\"end\"",
    fixed = TRUE
  )
  expect_length(gregexpr("font-weight", svg$svg)[[1]], 2L)
  expect_match(svg$svg, "<path d=\"M37.5 0V39M62.5 0V39\"", fixed = TRUE)
  ## no threshold, no names
  plain <- glyph_svg(list(c(1000, -100)), list(glyph = "tests"))
  expect_false(grepl("<text|dasharray", plain$svg))
  expect_identical(plain$width, 124)
})
