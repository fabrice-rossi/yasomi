# The displays of the super-clusters of a GTM are its own (#222).

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

test_that("the super-clusters of a GTM have its displays (#222)", {
  skip_if_not_installed("ggplot2")
  map <- landscape_gtm()
  clusters <- super_cluster(map, k = 3)
  group <- factor(clusters$cluster[map$unit], levels = 1:3)
  means <- ggplot2::fortify(clusters)
  expect_identical(means$colour, group)
  expect_identical(
    means, ggplot2::fortify(map, colour = group)
  )
  plot <- ggplot2::autoplot(clusters)
  expect_identical(plot$labels$colour, "super-cluster")
  ## the borders of the super-clusters, over the magnification factors
  same <- ggplot2::autoplot(map, colour = group, borders = clusters$cluster)
  expect_identical(length(plot$layers), length(same$layers))
  for (k in seq_along(plot$layers)) {
    expect_equal(ggplot2::layer_data(plot, k), ggplot2::layer_data(same, k))
  }
  ## another colour, and new observations in their super-clusters
  named <- ggplot2::autoplot(clusters, colour = flower_groups())
  expect_identical(named$labels$colour, "flower_groups()")
  new <- gtm_data()[c(3, 20, 45), ]
  expect_identical(
    ggplot2::fortify(clusters, new_data = new)$colour, group[c(3, 20, 45)]
  )
  ## the other displays
  for (type in c("magnification", "mass", "prototypes")) {
    expect_identical(
      ggplot2::fortify(clusters, type = type),
      ggplot2::fortify(map, type = type)
    )
  }
  expect_identical(
    ggplot2::fortify(clusters, type = "responsibilities", observation = 2),
    ggplot2::fortify(map, type = "responsibilities", observation = 2)
  )
  planes <- ggplot2::fortify(clusters,
    type = "components", variables = c("Sepal.Length", "Petal.Width")
  )
  expect_setequal(unique(planes$variable), c("Sepal.Length", "Petal.Width"))
  expect_s3_class(ggplot2::autoplot(clusters, type = "dendrogram"), "ggplot")
  expect_named(ggplot2::fortify(clusters, type = "variance"), c(
    "k", "r_squared"
  ))
  expect_error(ggplot2::autoplot(clusters, type = "hits"), "means")
  expect_error(ggplot2::autoplot(super_cluster(map)), "not cut")
  expect_snapshot(ggplot2::autoplot(clusters, smoothing = 2), error = TRUE)
  ## those of a map stay as they are
  som <- fit(som_model(som_grid(4, 3)), gtm_data())
  expect_error(
    ggplot2::autoplot(super_cluster(som, k = 2), type = "means"), "hits"
  )
  skip_if_not_installed("vdiffr")
  skip_on_os("mac")
  vdiffr::expect_doppelganger("gtm-super-clusters", plot)
})

test_that("the interactive super-clusters of a GTM have its displays", {
  map <- landscape_gtm()
  tree <- super_cluster(map)
  clusters <- super_cluster(map, k = 3)
  group <- factor(clusters$cluster[map$unit], levels = 1:3)
  skip_if_not_installed("plotly")
  skip_if_not_installed("viridisLite")
  skip_if_not_installed("htmlwidgets")
  skip_if_not_installed("htmltools")
  borders <- clusters$cluster
  strip <- function(figure) {
    figure <- plotly_built(figure)
    figure[c("data", "layout")]
  }
  expected <- som_plotly(map, colour = group, borders = borders)
  expected <- strip(expected)
  figure <- strip(som_plotly(clusters))
  expect_equal(lapply(figure$data, `[[`, "x"), lapply(expected$data, `[[`, "x"))
  expect_equal(
    lapply(figure$data, `[[`, "marker"), lapply(expected$data, `[[`, "marker")
  )
  ## one number of super-clusters, given here or before
  expect_equal(strip(som_plotly(tree, k = 3)), figure)
  mass <- strip(som_plotly(clusters, type = "mass"))
  expect_identical(mass$data[[1]]$type, "heatmap")
  expect_error(som_plotly(tree), "not cut")
  expect_snapshot(error = TRUE, {
    som_plotly(tree, k = 2:4)
    som_plotly(clusters, edit_groups = TRUE)
  })
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  plot <- som_girafe(clusters, ggplot = TRUE)
  ## the tooltips give the super-cluster once
  same <- som_girafe(map, colour = group, ggplot = TRUE)
  expect_identical(
    sub("super-cluster: ", "group: ", hover_data(plot)$tooltip),
    hover_data(same)$tooltip
  )
  parts <- som_girafe(clusters, tooltip = c("group", "value"), ggplot = TRUE)
  expect_match(hover_data(parts)$tooltip, "group ([123])<br>super-cluster: \\1")
  expect_s3_class(som_girafe(clusters, type = "magnification"), "girafe")
  expect_error(som_girafe(clusters, type = "dendrogram"), "means")
})
