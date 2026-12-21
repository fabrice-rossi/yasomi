## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## the buttons of the menu of the variables and the arguments of each
variable_menu <- function(data) {
  menus <- data$layout$updatemenus
  menu <- menus[[which(vapply(menus, `[[`, "", "name") == "yasomi-variables")]]
  list(
    menu = menu,
    labels = vapply(menu$buttons, `[[`, "", "label"),
    args = lapply(menu$buttons[-1], function(button) button$args[[1]])
  )
}

## the coordinates of a trace or of arguments, with NA for the gaps
coordinates <- function(x) {
  vapply(x, function(v) if (is.null(v)) NA_real_ else v, 0)
}

test_that("som_plotly() highlights a variable on the profiles of the prototypes", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  figure <- som_plotly(map, type = "prototypes", glyph = "lines")
  expect_true(any(grepl("yasomi-variables", figure$jsHooks$render[[1]]$code)))
  data <- plotly_built(figure)
  ## the menu: none, then the variables
  menu <- variable_menu(data)
  expect_identical(menu$labels, c("none", colnames(map$prototypes)))
  expect_identical(menu$menu$active, 0L)
  expect_null(menu$menu$buttons[[1]]$args[[1]])
  expect_identical(data$layout$annotations[[1]]$text, "Highlight")
  ## the title is hidden with the menu on touch screens (#147)
  expect_identical(data$layout$annotations[[1]]$name, menu$menu$name)
  ## the ranges of the cells, which the dots do not widen
  cells <- grid_cells(grid)
  expect_equal(unlist(data$layout$xaxis$range), range(cells$x))
  expect_equal(unlist(data$layout$yaxis$range), range(cells$y))
  ## kept by plotly, which narrows the domains instead (#179)
  expect_identical(data$layout$xaxis$constrain, "domain")
  expect_identical(data$layout$yaxis$constrain, "domain")
  ## the traces changed by the script
  traces <- highlight_traces(data)
  expect_named(traces, c("glyphs", "tips", "vertices"), ignore.order = TRUE)
  expect_identical(
    unlist(traces$glyphs[[1]]$meta$colours),
    c("rgba(0, 0, 0, 1)", "rgba(0, 0, 0, 0.3)")
  )
  vertices <- traces$vertices[[1]]
  expect_identical(vertices$mode, "lines+markers")
  expect_length(vertices$x, 0)
  expect_true(vertices$meta$segments)
  expect_equal(vertices$meta$size, 7)
  expect_identical(vertices$line$color, highlight_colour())
  expect_identical(vertices$hoverinfo, "skip")
  expect_equal(vertices$unselected$marker$opacity, 1)
  ## each variable: its value in the tooltip of each unit, and the
  ## segments from the bottom of the profiles to its vertices
  options <- list(glyph = "lines", global_scale = FALSE, clock = FALSE)
  display <- som_fit_display(map, "prototypes", options, character())$data
  third <- display[display$variable == "Petal.Length", ]
  args <- menu$args[[3]]
  expect_identical(args$variable, 3L)
  expect_identical(
    unlist(args$lines),
    paste0(
      "<b>Petal.Length: ", format_values(map$prototypes[, 3]), "</b>"
    )
  )
  bottom <- grid$pts[third$unit, 2] - 0.33
  ## the coordinates are named by the glyph
  expect_named(args$x, "lines")
  expect_equal(
    coordinates(args$x$lines),
    round(as.vector(rbind(third$x, third$x, NA)), 4)
  )
  expect_equal(
    coordinates(args$y$lines),
    round(as.vector(rbind(bottom, third$y, NA)), 4)
  )
})

test_that("som_plotly() highlights a variable on the stars and the bars", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  ## the segments of the stars start at the centres of the units
  data <- plotly_built(som_plotly(map, type = "prototypes", glyph = "stars"))
  options <- list(glyph = "stars", global_scale = FALSE, clock = FALSE)
  display <- som_fit_display(map, "prototypes", options, character())$data
  first <- display[display$variable == "Sepal.Length", ]
  args <- variable_menu(data)$args[[1]]
  expect_equal(
    coordinates(args$x$stars),
    round(as.vector(rbind(grid$pts[first$unit, 1], first$x, NA)), 4)
  )
  expect_equal(
    coordinates(args$y$stars),
    round(as.vector(rbind(grid$pts[first$unit, 2], first$y, NA)), 4)
  )
  ## the bars of each variable, dimmed by the script, without vertices
  data <- plotly_built(som_plotly(map, type = "prototypes", glyph = "bars"))
  traces <- highlight_traces(data)
  expect_named(traces, c("bars", "tips"), ignore.order = TRUE)
  expect_identical(
    vapply(traces$bars, function(trace) trace$meta$variable, 1L), 1:4
  )
  expect_identical(
    vapply(traces$bars, `[[`, "", "name"), colnames(map$prototypes)
  )
  args <- variable_menu(data)$args[[2]]
  expect_named(args, c("variable", "lines"))
  ## the counts of the levels of a factor are in the tooltips already
  data <- plotly_built(som_plotly(map,
    type = "data", values = iris$Species, glyph = "bars"
  ))
  menu <- variable_menu(data)
  expect_identical(menu$labels, c("none", levels(iris$Species)))
  expect_named(menu$args[[1]], "variable")
  expect_length(highlight_traces(data)$bars, 3)
  ## no value without "value" in the tooltips
  data <- plotly_built(som_plotly(map,
    type = "prototypes", tooltip = "glyph"
  ))
  expect_named(variable_menu(data)$args[[1]], c("variable", "x", "y"))
  ## the variables highlighted in the tooltips are drawn in the same colour
  script <- readLines(
    system.file("js", "plotly-tooltips.js", package = "yasomi")
  )
  expect_true(any(grepl(highlight_colour(), script, fixed = TRUE)))
})

test_that("som_plotly() highlights a variable on the glyphs of the data", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  hits <- tabulate(map$unit, grid$size)
  values <- as.matrix(iris[1:2])
  crowded <- which.max(hits)
  values[map$unit == crowded, 1] <- NA
  data <- plotly_built(som_plotly(map, type = "data", values = values))
  ## a dot at the vertex of each observation
  vertices <- highlight_traces(data)$vertices[[1]]
  expect_identical(vertices$mode, "markers")
  expect_false(vertices$meta$segments)
  expect_equal(vertices$meta$size, 5)
  expect_null(vertices$line)
  expect_identical(vertices$marker$color, "rgba(213, 94, 0, 0.6)")
  options <- list(
    glyph = "lines", global_scale = FALSE, clock = FALSE, values = values
  )
  display <- som_fit_display(map, "data", options, character())$data
  second <- display[display$variable == "Sepal.Width", ]
  args <- variable_menu(data)$args[[2]]
  expect_equal(coordinates(args$x$lines), round(second$x, 4))
  expect_equal(coordinates(args$y$lines), round(second$y, 4))
  ## the mean and the range of the observations of each unit, the value of
  ## a single one, nothing without any
  lines <- unlist(args$lines)
  k <- which(hits > 1 & seq_along(hits) != crowded)[1]
  width <- values[map$unit == k, 2]
  expect_identical(lines[k], paste0(
    "<b>Sepal.Width: mean ", format_values(mean(width)), "</b> (",
    format_values(min(width)), " to ", format_values(max(width)), ")"
  ))
  single <- which(hits == 1)[1]
  expect_identical(lines[single], paste0(
    "<b>Sepal.Width: ", format_values(values[map$unit == single, 2]), "</b>"
  ))
  expect_identical(lines[hits == 0], rep("", sum(hits == 0)))
  ## the missing values are left out, all missing give NA
  expect_identical(
    unlist(variable_menu(data)$args[[1]]$lines)[crowded],
    "<b>Sepal.Length: NA</b>"
  )
})

## the menu of the buttons of the glyphs
glyph_menu <- function(data) {
  menus <- data$layout$updatemenus
  names <- vapply(menus, function(menu) menu$name %||% "", "")
  if (!"yasomi-glyphs" %in% names) {
    return(NULL)
  }
  menu <- menus[[which(names == "yasomi-glyphs")]]
  list(
    menu = menu,
    labels = vapply(menu$buttons, `[[`, "", "label"),
    glyphs = vapply(menu$buttons, function(button) button$args[[1]], "")
  )
}

## the glyph and the visibility of the traces of the glyphs (`"TRUE"`,
## `"FALSE"` or `"legendonly"`)
glyph_states <- function(data) {
  traces <- highlight_traces(data)
  traces <- c(traces$glyphs, traces$bars)
  data.frame(
    glyph = vapply(traces, function(trace) trace$meta$glyph, ""),
    visible = vapply(traces, function(trace) {
      as.character(trace$visible %||% TRUE)
    }, "")
  )
}

test_that("som_plotly() switches the glyphs of the prototypes", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  figure <- som_plotly(map, type = "prototypes")
  scripts <- figure_scripts(figure)
  expect_true(any(grepl("yasomi-glyphs", scripts, fixed = TRUE)))
  data <- plotly_built(figure)
  ## buttons above the map, on the right, the lines first
  menu <- glyph_menu(data)
  expect_identical(menu$menu$type, "buttons")
  expect_identical(menu$menu$active, 0L)
  expect_identical(menu$menu$xanchor, "right")
  expect_identical(menu$labels, c("Lines", "Stars", "Bars"))
  expect_identical(menu$glyphs, c("lines", "stars", "bars"))
  ## the traces of each glyph, those of the lines only shown
  states <- glyph_states(data)
  expect_identical(states$glyph, c("lines", "stars", rep("bars", 4)))
  ## the legend of the bars below the map: on the right, it narrowed the
  ## plot and moved the buttons (#179)
  expect_identical(data$layout$legend$orientation, "h")
  expect_identical(data$layout$legend$yanchor, "top")
  ## the bars hidden keep their legend: shown and hidden with them, it
  ## changed the size of the map (#179)
  expect_identical(
    states$visible, c("TRUE", "FALSE", rep("legendonly", 4))
  )
  ## the same traces as with a single glyph
  single <- function(glyph) {
    plotly_built(som_plotly(map, type = "prototypes", glyph = glyph))
  }
  traces <- highlight_traces(data)
  for (glyph in c("lines", "stars", "bars")) {
    alone <- highlight_traces(single(glyph))
    role <- if (glyph == "bars") "bars" else "glyphs"
    drawn <- Filter(function(trace) trace$meta$glyph == glyph, traces[[role]])
    expect_identical(
      lapply(drawn, function(trace) trace[c("x", "y", "line", "fillcolor")]),
      lapply(alone[[role]], function(trace) {
        trace[c("x", "y", "line", "fillcolor")]
      })
    )
  }
  ## the tooltips draw the lines, and have the colours of the bars
  tips <- traces$tips[[1]]
  expect_identical(tips$meta$glyph, "lines")
  expect_identical(
    unlist(tips$meta$colours),
    vapply(traces$bars, `[[`, "", "fillcolor")
  )
  ## the legend of the bars, kept with every glyph
  expect_identical(data$layout$legend$title$text, "variable")
  ## the vertices of the lines and of the stars
  args <- variable_menu(data)$args[[2]]
  expect_named(args$x, c("lines", "stars"))
  stars <- variable_menu(single("stars"))$args[[2]]
  expect_identical(args$x$stars, stars$x$stars)
  expect_identical(args$y$stars, stars$y$stars)
  ## the glyphs chosen, in their order
  data <- plotly_built(som_plotly(map,
    type = "prototypes", glyph = c("st", "bars")
  ))
  expect_identical(glyph_menu(data)$labels, c("Stars", "Bars"))
  expect_identical(highlight_traces(data)$tips[[1]]$meta$glyph, "stars")
  expect_named(variable_menu(data)$args[[1]]$x, "stars")
  expect_identical(
    glyph_states(data)$visible, c("TRUE", rep("legendonly", 4))
  )
  ## a single glyph has no buttons, and no colours without bars
  data <- plotly_built(som_plotly(map, type = "prototypes", glyph = "stars"))
  expect_null(glyph_menu(data))
  expect_null(highlight_traces(data)$tips[[1]]$meta$colours)
  expect_length(figure_scripts(som_plotly(map,
    type = "prototypes", glyph = "stars"
  )), 2)
})

test_that("som_plotly() switches the glyphs of the data", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  ## no bars for numerical observations
  data <- plotly_built(som_plotly(map, type = "data"))
  expect_identical(glyph_menu(data)$glyphs, c("lines", "stars"))
  expect_identical(glyph_states(data)$glyph, c("lines", "stars"))
  expect_error(
    som_plotly(map, type = "data", glyph = c("lines", "bars")),
    class = "yasomi_error_unsupported"
  )
  ## the bars of the counts of the levels of a factor first
  data <- plotly_built(som_plotly(map, type = "data", values = iris$Species))
  expect_identical(glyph_menu(data)$glyphs, c("bars", "lines", "stars"))
  states <- glyph_states(data)
  expect_identical(states$glyph, c("lines", "stars", rep("bars", 3)))
  expect_identical(states$visible, c("FALSE", "FALSE", rep("TRUE", 3)))
  tips <- highlight_traces(data)$tips[[1]]
  expect_identical(tips$meta$glyph, "bars")
  expect_named(variable_menu(data)$args[[1]], c("variable", "x", "y"))
  ## the clock applies to the stars among the glyphs
  expect_no_warning(som_plotly(map, type = "data", clock = TRUE))
  expect_no_warning(som_plotly(map,
    type = "data", glyph = c("lines", "stars"), clock = TRUE
  ))
  expect_snapshot(figure <- som_plotly(map,
    type = "data", values = iris$Species, glyph = c("bars", "lines"),
    clock = TRUE
  ))
})
