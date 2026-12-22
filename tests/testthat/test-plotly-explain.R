## The plotly displays of the interpretation of a map: descriptions,
## projected graphs and importance of the variables (helpers in
## helper-plotly.R).

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## a map, its super-clusters and their description
explain_description <- function() {
  map <- plotly_map()
  clusters <- super_cluster(map, k = 3)
  list(
    map = map, groups = as.vector(clusters$cluster),
    description = describe_units(map, clusters = clusters)
  )
}

## the test values of a group, in the order of the variables of a map
group_tests <- function(description, group, variables) {
  rows <- description[description$group == group, ]
  rows$test_value[match(variables, rows$variable)]
}

test_that("som_plotly() draws the labels of a description", {
  skip_if_not_installed("plotly")
  case <- explain_description()
  map <- case$map
  description <- case$description
  groups <- attr(description, "unit_groups")
  variables <- colnames(map$prototypes)
  figure <- som_plotly(description, n = 3)
  expect_length(figure_scripts(figure), 1)
  data <- plotly_built(figure)$data
  ## outlines, borders, labels above and below the mean, units
  expect_length(data, 5)
  expect_identical(data[[2]]$line$color, "#9E9E9E")
  labels <- description_display(description, "labels", 3, 2)$data
  for (k in 3:4) {
    sign <- c("+", "-")[k - 2]
    rows <- labels$sign == sign
    expect_identical(
      data[[k]]$name, c("above the mean", "below the mean")[k - 2]
    )
    expect_identical(data[[k]]$textfont$color, c("#B2182B", "#2166AC")[k - 2])
    expect_equal(data[[k]]$x, labels$x[rows])
    expect_equal(data[[k]]$y, labels$y[rows])
    expect_identical(unlist(data[[k]]$text), labels$label[rows])
    ## the font sizes of ggplot2 in pixels
    expect_equal(
      unlist(data[[k]]$textfont$size),
      pmax(6, labels$size[rows] * 96 / 25.4)
    )
  }
  ## the tooltips of the units: their group
  hover <- data[[5]]
  text <- unlist(hover$hovertext)
  members <- which(groups == 2)
  expect_identical(text[members[1]], paste0(
    "<b>Group 2</b><br>", sum(map$unit %in% members), " observations in ",
    length(members), " units"
  ))
  expect_identical(unique(text[members]), text[members[1]])
  ## the test values of the group, in thousandths of the largest one
  limit <- max(abs(description$test_value))
  expect_equal(
    unlist(hover$customdata[[members[1]]]),
    round(1000 * group_tests(description, 2, variables) / limit)
  )
  expect_identical(hover$meta$glyph, "tests")
  expect_equal(hover$meta$threshold, round(2 / limit, 3))
  expect_identical(unlist(hover$meta$variables), variables)
  expect_equal(hover$meta$size, 120)
  expect_equal(
    plotly_built(som_plotly(description, glyph_size = 200))$data[[5]]$meta$size,
    200
  )
  ## no label above the threshold: outlines, borders and units
  data <- plotly_built(som_plotly(description, threshold = 100))$data
  expect_length(data, 3)
  expect_identical(data[[3]]$meta$glyph, "tests")
})

test_that("the glyphs of a description keep the largest test values of each group", {
  ## three groups of four variables: the largest test value of each group
  ## is that of v1 or v2, the two largest of each group make four labels
  description <- data.frame(
    group = rep(c("a", "b", "c"), each = 4),
    label = rep(c("v1", "v2", "v3", "v4"), 3),
    test_value = c(9, -8, 1, 0, 0, 7, -6, 1, 5, 0, 0, -4)
  )
  labels <- c("v4", "v3", "v2", "v1")
  expect_identical(glyph_labels(description, labels, 4L), labels)
  expect_identical(glyph_labels(description, labels, 3L), c("v2", "v1"))
  expect_identical(glyph_labels(description, labels, 2L), c("v2", "v1"))
  ## the largest of each group are too many: the largest overall
  expect_identical(glyph_labels(description, labels, 1L), "v1")
  skip_if_not_installed("plotly")
  map <- plotly_map()
  clusters <- super_cluster(map, k = 3)
  withr::local_seed(2)
  noise <- as.data.frame(matrix(stats::rnorm(150 * 40), 150))
  wide <- describe_units(map, cbind(iris[1:4], noise), clusters = clusters)
  hover <- plotly_built(som_plotly(wide))$data
  hover <- hover[[length(hover)]]
  variables <- unlist(hover$meta$variables)
  expect_lte(length(variables), 30)
  rows <- as.data.frame(wide)
  rows$label <- description_labels(rows)
  expect_identical(variables, glyph_labels(rows, description_order(rows), 30L))
  expect_length(unlist(hover$customdata[[1]]), length(variables))
  ## the largest test value of each group is drawn
  largest <- tapply(seq_len(nrow(wide)), wide$group, function(rows) {
    wide$variable[rows][which.max(abs(wide$test_value[rows]))]
  })
  expect_true(all(largest %in% variables))
})

test_that("som_plotly() lists the test values of a description", {
  skip_if_not_installed("plotly")
  case <- explain_description()
  description <- case$description
  groups <- attr(description, "unit_groups")
  figure <- som_plotly(description, tooltip = "values")
  expect_length(figure_scripts(figure), 0)
  hover <- plotly_built(figure)$data[[5]]
  ## the units of the points only, for the taps (#147)
  units <- seq_len(nrow(case$map$prototypes))
  expect_identical(hover$meta, list(unit_of = units))
  expect_identical(hover$hoverinfo, "text")
  ## the test values above the threshold, the largest first
  rows <- description[description$group == 2, ]
  rows <- rows[abs(rows$test_value) >= 2, ]
  rows <- rows[order(-abs(rows$test_value)), ]
  above <- rows$test_value > 0
  lines <- paste0(
    "<span style=\"color: ", ifelse(above, "#B2182B", "#2166AC"), "\">",
    ifelse(above, "+", "-"), rows$variable, "</span> ",
    signif(rows$test_value, 3)
  )
  text <- unlist(hover$hovertext)[which(groups == 2)[1]]
  expect_identical(
    sub("^.*? units", "", text), paste0("<br>", lines, collapse = "")
  )
  ## at most `max_values` of them
  first <- as.data.frame(description)[1:4, ]
  first$label <- first$variable
  expect_match(
    test_value_lines(first, 0, 2L), "^<br>.*<br>.*<br>and 2 more$"
  )
  expect_identical(test_value_lines(first, 100, 2L), "")
  ## nothing but the group
  hover <- plotly_built(som_plotly(description, tooltip = NULL))$data[[5]]
  expect_match(unlist(hover$hovertext), "^<b>Group [1-3]</b><br>[^<]*$")
})

test_that("som_plotly() draws the description of the units", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  description <- describe_units(map)
  data <- plotly_built(som_plotly(description, n = 1))$data
  ## no borders
  colours <- vapply(data, function(trace) {
    if (is.null(trace$line$color)) "" else trace$line$color
  }, "")
  expect_false("#9E9E9E" %in% colours)
  hover <- data[[length(data)]]
  hits <- tabulate(map$unit, grid$size)
  k <- which(hits > 1)[1]
  expect_identical(
    unlist(hover$hovertext)[k],
    paste0("<b>Unit ", k, "</b><br>", hits[k], " observations")
  )
  ## an empty unit has no test value
  empty <- which(hits == 0)[1]
  expect_identical(
    unlist(hover$hovertext)[empty],
    paste0("<b>Unit ", empty, "</b><br>no observation")
  )
  expect_length(hover$customdata[[empty]], 0)
  limit <- max(abs(description$test_value))
  expect_equal(
    unlist(hover$customdata[[k]]),
    round(1000 * group_tests(description, k, colnames(map$prototypes)) / limit)
  )
})

test_that("som_plotly() draws the heat map of a description", {
  skip_if_not_installed("plotly")
  case <- explain_description()
  description <- case$description
  variables <- colnames(case$map$prototypes)
  figure <- plotly_built(som_plotly(description, type = "heatmap"))
  expect_length(figure$data, 1)
  heat <- figure$data[[1]]
  expect_identical(heat$type, "heatmap")
  expect_identical(unlist(heat$x), c("1", "2", "3"))
  expect_identical(unlist(heat$y), rev(variables))
  limit <- max(abs(description$test_value))
  expect_equal(c(heat$zmin, heat$zmax), c(-limit, limit))
  for (group in 1:3) {
    expect_equal(
      heat$z[, group], rev(group_tests(description, group, variables))
    )
  }
  ## the tooltip of a tile
  row <- description[description$group == 2, ][1, ]
  i <- match(row$variable, rev(variables))
  expect_identical(heat$hovertext[i, 2], paste0(
    "<b>", row$variable, "</b><br>group 2, ", row$size, " observations",
    "<br>mean: ", signif(row$mean, 3), " (overall 0)",
    "<br>test value: ", signif(row$test_value, 3),
    "<br>p-value: ", signif(row$p_value, 3)
  ))
  expect_identical(figure$layout$xaxis$title$text, "group")
  ## the proportion of a level; a missing tile
  levels <- describe_units(case$map,
    data = iris["Species"], clusters = case$groups
  )
  levels <- levels[-1, ]
  heat <- plotly_built(som_plotly(levels, type = "heatmap"))$data[[1]]
  expect_true(anyNA(heat$z))
  expect_identical(heat$hovertext[is.na(heat$z)], "")
  expect_match(heat$hovertext[!is.na(heat$z)], "<br>proportion: ")
})

test_that("som_plotly() checks the arguments of the displays of a description", {
  skip_if_not_installed("plotly")
  description <- explain_description()$description
  expect_snapshot(error = TRUE, {
    som_plotly(description, tooltip = "prototype")
    som_plotly(description, tooltip = 1)
    som_plotly(description, glyph_size = -1)
    som_plotly(description, n = -1)
    som_plotly(description, other = 1)
  })
  ## the size of the glyphs is not checked without glyphs
  expect_no_error(som_plotly(description, tooltip = NULL, glyph_size = -1))
})

test_that("som_plotly() draws a projected graph", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  D <- as.matrix(dist(map$data))
  diag(D) <- Inf
  neighbours <- t(apply(D, 1, order))[, 1:2]
  graph <- project_graph(map, cbind(rep(1:150, 2), c(neighbours)))
  data <- plotly_built(som_plotly(graph))$data
  vertices <- data[[length(data)]]
  expect_equal(vertices$x, graph$vertices$x)
  expect_equal(vertices$y, graph$vertices$y)
  expect_equal(vertices$marker$size, graph$vertices$size)
  expect_identical(vertices$marker$sizemode, "area")
  ## the tooltip of a vertex: its edges
  edges <- graph$edges
  k <- which.max(tabulate(c(edges$from, edges$to)))
  vertex <- graph$vertices[match(k, graph$vertices$group), ]
  rows <- which(edges$from == k | edges$to == k)
  other <- ifelse(edges$from[rows] == k, edges$to[rows], edges$from[rows])
  weights <- edges$weight[rows]
  order <- utils::head(order(-weights), 4)
  links <- paste0(other[order], " (", weights[order], ")", collapse = ", ")
  if (length(rows) > 4) {
    links <- paste0(links, " and ", length(rows) - 4, " more")
  }
  expect_identical(
    unlist(vertices$hovertext)[match(k, graph$vertices$group)],
    paste0(
      "<b>Unit ", k, "</b><br>", vertex$size, " observations<br>",
      vertex$internal, " edges within<br>edges to ", links
    )
  )
  ## the tooltips of the edges, at their middle
  tips <- data[[length(data) - 1L]]
  expect_equal(tips$x, (edges$x + edges$xend) / 2)
  expect_identical(
    unlist(tips$hovertext)[1],
    paste0(
      "<b>Units ", edges$from[1], " and ", edges$to[1], "</b><br>",
      edges$weight[1], if (edges$weight[1] == 1) " edge" else " edges"
    )
  )
  ## the edges, wider as they are heavier
  lines <- data[2:(length(data) - 2L)]
  widths <- vapply(lines, function(trace) trace$line$width, numeric(1))
  expect_identical(widths, sort(widths))
  expect_equal(range(widths), c(0.5, 8.5))
  heaviest <- lines[[length(lines)]]
  expect_equal(
    sum(is.na(unlist(heaviest$x))), sum(edges$weight == max(edges$weight))
  )
})

test_that("som_plotly() draws a weighted graph projected onto super-clusters", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  groups <- as.vector(super_cluster(map, k = 3)$cluster)
  set.seed(1)
  edges <- cbind(sample(150, 60, TRUE), sample(150, 60, TRUE), runif(60))
  edges <- edges[edges[, 1] != edges[, 2], ]
  graph <- project_graph(map, edges, clusters = groups)
  data <- plotly_built(som_plotly(graph))$data
  ## outlines, borders, edges, their tooltips and the vertices
  expect_identical(data[[2]]$line$color, "#666666")
  vertices <- data[[length(data)]]
  expect_match(
    unlist(vertices$hovertext),
    "^<b>Group [1-3]</b><br>[0-9]+ observations<br>weight [0-9.]+ within"
  )
  tips <- data[[length(data) - 1L]]
  expect_match(
    unlist(tips$hovertext), "^<b>Groups [1-3] and [1-3]</b><br>weight "
  )
  ## edges of the same weight have the same width
  units <- map$unit
  pair <- c(1, which(units != units[1])[1])
  data <- plotly_built(som_plotly(project_graph(map, rbind(pair))))$data
  expect_length(data, 4)
  expect_equal(data[[2]]$line$width, 4.5)
  ## a graph without edges between the vertices
  lonely <- project_graph(map, edges, clusters = rep(1, 35))
  data <- plotly_built(som_plotly(lonely))$data
  expect_length(data, 2)
  expect_match(unlist(data[[2]]$hovertext), "within$")
})

test_that("som_plotly() draws the importance of the variables", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  set.seed(1)
  importance <- variable_importance(map, n_perm = 2)
  figure <- plotly_built(som_plotly(importance))
  bars <- figure$data[[1]]
  expect_identical(bars$orientation, "h")
  expect_equal(bars$x, importance$changed)
  expect_identical(unlist(bars$y), importance$variable)
  expect_equal(bars$error_x$array, importance$changed_sd)
  expect_identical(
    unlist(figure$layout$yaxis$categoryarray),
    importance$variable[order(importance$changed)]
  )
  expect_identical(unlist(bars$hovertext)[1], paste0(
    "<b>", importance$variable[1], "</b><br>",
    "observations assigned to another unit: ", signif(importance$changed[1], 3),
    " (sd ", signif(importance$changed_sd[1], 3), ")<br>",
    "relative increase of the quantisation error: ",
    signif(importance$error_increase[1], 3),
    " (sd ", signif(importance$error_increase_sd[1], 3), ")"
  ))
  figure <- plotly_built(som_plotly(importance, measure = "error"))
  expect_equal(figure$data[[1]]$x, importance$error_increase)
  expect_identical(
    figure$layout$xaxis$title$text,
    "relative increase of the quantisation error"
  )
  expect_snapshot(som_plotly(importance, other = 1), error = TRUE)
})
