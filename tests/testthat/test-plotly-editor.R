## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## the traces of the editor of the groups of a built figure, by their role
editor_traces <- function(data) {
  traces <- Filter(function(trace) !is.null(trace$meta$editor), data$data)
  names(traces) <- vapply(traces, function(trace) trace$meta$editor, "")
  traces
}

## traces without the classes AsIs of their arrays
plain_traces <- function(x) {
  if (is.list(x)) {
    x[] <- lapply(x, plain_traces)
  }
  if (inherits(x, "AsIs")) {
    class(x) <- setdiff(class(x), "AsIs")
  }
  x
}

## the code of the scripts attached to a figure, in order
render_hooks <- function(figure) {
  vapply(figure$jsHooks$render, `[[`, "", "code")
}

test_that("group_editor_traces() draws the groups and their borders", {
  map <- plotly_map()
  palette <- editor_palette()
  for (grid in list(map$model$grid, som_grid(6, 5, wrap = "both"))) {
    size <- grid$size
    groups <- rep(c("b", "a", NA, "b"), length.out = size)
    traces <- group_editor_traces(grid, groups, NULL, TRUE)
    expect_identical(
      vapply(traces, function(trace) trace$meta$editor, ""),
      c("borders", "groups", "units")
    )
    ## every side between neighbouring units, for the script
    borders <- traces[[1]]
    sides <- grid_borders(grid, seq_len(size))
    for (column in names(sides)) {
      expect_identical(unclass(borders$meta[[column]]), sides[[column]])
    }
    ## the borders between the groups and around the units of no group
    expected <- segments_trace(
      grid_borders(grid, ifelse(is.na(groups), "none", groups)), "#000000",
      width = 3
    )
    expect_identical(unclass(borders$x), expected$x)
    expect_identical(unclass(borders$y), expected$y)
    ## the colours of the groups, in the order of their names
    markers <- traces[[2]]
    colour <- c(a = palette[1], b = palette[2])[groups]
    expect_identical(
      unclass(markers$marker$color),
      unname(ifelse(is.na(groups), "rgba(0, 0, 0, 0)", colour))
    )
    expect_identical(
      unclass(markers$marker$line$color),
      ifelse(is.na(groups), "rgba(0, 0, 0, 0)", "#FFFFFF")
    )
    expect_identical(markers$unselected$marker$opacity, 1)
    units <- traces[[3]]
    expect_identical(units$x, unname(grid$pts[, 1]))
    expect_identical(units$unselected$marker$opacity, 0)
    expect_identical(units$selected$marker$opacity, 1)
    meta <- lapply(units$meta, unclass)
    expect_identical(meta$labels, groups)
    expect_identical(meta$groups, c("a", "b"))
    expect_identical(meta$colours, palette[1:2])
    expect_identical(meta$palette, palette)
    expect_true(meta$insert)
  }
  ## colours given, numbers as groups
  grid <- map$model$grid
  groups <- rep(c(2, 10), length.out = 35)
  traces <- group_editor_traces(grid, groups, c("#123456", "#ABCDEF"), FALSE)
  meta <- traces[[3]]$meta
  expect_identical(unclass(meta$labels), as.character(groups))
  expect_identical(unclass(meta$groups), c("2", "10"))
  expect_identical(unclass(meta$colours), c("#123456", "#ABCDEF"))
  expect_false(meta$insert)
  ## no group: no border
  traces <- group_editor_traces(grid, NULL, NULL, TRUE)
  expect_length(traces[[1]]$x, 0L)
  expect_true(all(is.na(traces[[3]]$meta$labels)))
  expect_length(traces[[3]]$meta$groups, 0L)
  expect_true(all(traces[[2]]$marker$color == "rgba(0, 0, 0, 0)"))
})

test_that("som_plotly() adds the editor of the groups", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("htmlwidgets")
  map <- plotly_map()
  grid <- map$model$grid
  groups <- rep(c("b", "a", NA), length.out = 35)
  for (type in c("hits", "u_matrix", "components", "prototypes", "labels")) {
    plain <- plotly_built(som_plotly(map, type = type, borders = groups))
    figure <- som_plotly(map, type = type, borders = groups, edit_groups = TRUE)
    data <- plotly_built(figure)
    editor <- editor_traces(data)
    expect_named(editor, c("borders", "groups", "units"))
    ## the build adds the axes and the frame of each trace
    built <- lapply(unname(editor), function(trace) {
      trace[setdiff(names(trace), c("xaxis", "yaxis", "frame"))]
    })
    expect_identical(
      built, plain_traces(group_editor_traces(grid, groups, NULL, TRUE))
    )
    ## the traces of the editor replace the borders
    others <- Filter(function(trace) is.null(trace$meta$editor), data$data)
    expect_identical(others, plain$data[-length(plain$data)])
    expect_identical(data$layout$margin$l, 200)
    expect_identical(data$layout$dragmode, "select")
    ## the script of the groups, before that of the editor
    hooks <- render_hooks(figure)
    expect_lt(
      match(group_script(), hooks), match(editor_script(), hooks)
    )
  }
  ## the tooltips without the part of the groups
  figure <- som_plotly(map, edit_groups = TRUE, tooltip = "observations")
  expect_false(editor_traces(plotly_built(figure))$units$meta$insert)
  ## no editor by default, and the displays off the grid ignore it
  data <- plotly_built(som_plotly(map, borders = groups))
  expect_length(editor_traces(data), 0L)
  expect_snapshot({
    figure <- som_plotly(map, type = "mds", edit_groups = TRUE)
    figure <- som_plotly(map, type = "surface", edit_groups = TRUE)
  })
  expect_snapshot(som_plotly(map, edit_groups = NA), error = TRUE)
  expect_match(editor_script(), "el.yasomiEditor = editor", fixed = TRUE)
  ## the core of the editor, shared with som_girafe(), is inlined
  expect_no_match(editor_script(), "(^|\n) *// @include ")
  expect_match(editor_script(), "var copyState", fixed = TRUE)
})

test_that("the editor of the groups follows the slider of super-clusters", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("htmlwidgets")
  map <- plotly_map()
  tree <- super_cluster(map, k = 3)
  figure <- som_plotly(tree, k = 2:5, edit_groups = TRUE)
  data <- plotly_built(figure)
  ## the editor starts from the partition shown, in its colours, and draws
  ## no partition
  clusters <- lapply(2:5, function(k) unname(stats::cutree(tree$tree, k = k)))
  colours <- partition_colours(tree, clusters)
  meta <- editor_traces(data)$units$meta
  expect_identical(meta$labels, as.character(clusters[[2]]))
  expect_identical(meta$colours, colours[[2]])
  expect_length(marked_traces(data)$traces, 0L)
  ## the steps of the slider give the colours of their partitions
  steps <- data$layout$sliders[[1]]$steps
  for (j in seq_along(steps)) {
    expect_identical(steps[[j]]$args[[1]]$colours, colours[[j]])
  }
  hooks <- render_hooks(figure)
  expect_true(all(c(group_script(), editor_script()) %in% hooks))
  expect_false(partition_script() %in% hooks)
  ## the slider shows the partitions without the editor
  hooks <- render_hooks(som_plotly(tree, k = 2:5))
  expect_true(all(c(group_script(), partition_script()) %in% hooks))
  ## super-clusters given by the user take the colours of the editor
  given <- super_cluster(map, clusters = rep(c("b", "a"), length.out = 35))
  data <- plotly_built(som_plotly(given, edit_groups = TRUE))
  meta <- editor_traces(data)$units$meta
  expect_identical(meta$groups, group_labels(given$cluster))
  expect_identical(meta$colours, editor_palette()[1:2])
})

test_that("the editor of the groups adds the menu of the groups", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  skip_if_not_installed("htmlwidgets")
  map <- plotly_map()
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  figure <- som_plotly(map, link = flowers, edit_groups = TRUE)
  data <- plotly_built(figure)
  ## the menu of the groups, without group yet
  menu <- Filter(
    function(menu) identical(menu$name, "yasomi-groups"), data$layout$updatemenus
  )
  expect_length(menu, 1L)
  expect_identical(
    vapply(menu[[1]]$buttons, `[[`, "", "label"), "no group"
  )
  linked <- Filter(function(trace) !is.null(trace$set), data$data)[[1]]
  expect_true(all(is.na(linked$meta$groups)))
  expect_identical(linked$meta$units, unname(map$unit))
  ## the groups of borders
  groups <- rep(c("b", "a", NA), length.out = 35)
  data <- plotly_built(
    som_plotly(map, borders = groups, link = flowers, edit_groups = TRUE)
  )
  linked <- Filter(function(trace) !is.null(trace$set), data$data)[[1]]
  expect_identical(linked$meta$groups, groups[map$unit])
  expect_identical(linked$meta$units, unname(map$unit))
  ## without the editor or the slider, the units serve the taps (#147)
  data <- plotly_built(som_plotly(map, borders = groups, link = flowers))
  linked <- Filter(function(trace) !is.null(trace$set), data$data)[[1]]
  expect_identical(linked$meta$units, unname(map$unit))
})
