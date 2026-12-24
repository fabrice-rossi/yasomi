## The interactive charts of a k-means, of descriptions and of
## super-clusters (#224)
skip_on_cran()

#' A k-means of named flowers
#'
#' @returns A list with the data `X` and the k-means `km`.
#' @noRd
interactive_kmeans <- function() {
  X <- scale(as.matrix(iris[1:4]))
  rownames(X) <- paste0("flower<", 1:150, ">")
  list(X = X, km = fit(kmeans_model(3, init = X[c(1, 51, 101), ]), X))
}

#' The texts of the tooltips of a plotly figure
#'
#' @param figure a plotly figure.
#' @returns The texts of all its traces.
#' @noRd
figure_texts <- function(figure) {
  built <- plotly::plotly_build(figure)
  unlist(lapply(built$x$data, function(trace) trace$text))
}

test_that("the tooltips of the charts describe their elements (#224)", {
  skip_if_not_installed("ggplot2")
  d <- interactive_kmeans()
  km <- d$km
  bars <- kmeans_display(km, "bars", list(threshold = 2), character())
  tips <- chart_tips(bars, "bars")
  first <- bars$data[1, ]
  expect_identical(tips[1], paste0(
    "<b>", first$label, "</b><br>", first$panel, "<br>mean ",
    format(signif(first$mean, 3)), " (overall 0)<br>",
    sprintf("%+.2f", first$deviation), " standard deviations<br>test value ",
    sprintf("%.1f", first$test_value)
  ))
  profiles <- kmeans_display(km, "profiles", list(), character())
  tips <- chart_tips(profiles, "profiles")
  expect_identical(tips[2], paste0(
    "<b>flower&lt;2&gt;</b><br>", profiles$data$panel[2],
    "<br>Sepal.Length: ", sprintf("%+.2f", d$X[2, 1])
  ))
  sizes <- kmeans_display(km, "sizes", list(fill = iris$Species), "fill")
  expect_identical(
    chart_tips(sizes, "sizes")[1:2],
    paste0(
      "<b>cluster ", 1:2, "</b><br>setosa: ",
      table(km$cluster, iris$Species)[1:2, 1]
    )
  )
  plain <- kmeans_display(km, "sizes", list(), character())
  expect_identical(
    chart_tips(plain, "sizes")[3],
    paste0("<b>cluster 3</b><br>", sum(km$cluster == 3))
  )
  projection <- kmeans_display(km, "projection", list(), character())
  tips <- chart_tips(projection, "projection")
  expect_identical(
    tips[c(1, 151)],
    c(
      paste0("<b>flower&lt;1&gt;</b><br>cluster ", km$cluster[1]),
      "prototype of cluster 1"
    )
  )
  # observations without names are numbered
  unnamed <- fit(update(km$model, init = unname(km$prototypes)), unname(d$X))
  profiles <- kmeans_display(unnamed, "profiles", list(), character())
  expect_match(chart_tips(profiles, "profiles")[3], "^<b>observation 3</b>")
})

test_that("som_plotly() converts the charts of a k-means (#224)", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  d <- interactive_kmeans()
  km <- d$km
  for (type in c("bars", "profiles", "sizes", "projection")) {
    display <- kmeans_display(km, type, list(threshold = 2), character())
    figure <- expect_no_warning(som_plotly(km, type = type))
    expect_s3_class(figure, "plotly")
    texts <- expect_no_warning(figure_texts(figure))
    tips <- chart_tips(display, type)
    if (type == "projection") {
      tips <- tips[display$data$kind == "observation"]
    }
    expect_true(all(tips %in% texts))
    # the script of the touch screens, and no other
    expect_length(figure$jsHooks$render, 1L)
    expect_length(figure_scripts(figure), 0L)
  }
  expect_s3_class(som_plotly(km, type = "training"), "plotly")
  # the default display, and its arguments
  expect_true(any(grepl(
    "Species=setosa", figure_texts(som_plotly(km, data = iris["Species"]))
  )))
  filled <- som_plotly(km, type = "sizes", fill = iris$Species)
  expect_true(any(grepl("versicolor: ", figure_texts(filled))))
  expect_warning(
    som_plotly(km, type = "sizes", threshold = 3),
    class = "yasomi_warning_unused_argument"
  )
  expect_error(som_plotly(km, other = 1), class = "rlib_error_dots_nonempty")
})

test_that("som_girafe() adds interactive layers to the charts (#224)", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("ggplot2")
  d <- interactive_kmeans()
  km <- d$km
  # the bars: a row per variable and cluster, a variable outlined everywhere
  bars <- kmeans_display(km, "bars", list(threshold = 2), character())
  hover <- hover_data(som_girafe(km, ggplot = TRUE))
  expect_identical(nrow(hover), nrow(bars$data))
  expect_setequal(hover$tooltip, chart_tips(bars, "bars"))
  expect_setequal(hover$data_id, colnames(d$X))
  expect_identical(as.integer(table(hover$data_id)), rep(3L, 4))
  # the profiles: one tooltip per observation
  hover <- hover_data(som_girafe(km, type = "profiles", ggplot = TRUE))
  first <- hover[hover$data_id == 1, ]
  expect_identical(nrow(first), 4L)
  expect_identical(
    unique(first$tooltip),
    paste0(
      "<b>flower&lt;1&gt;</b><br>cluster ", km$cluster[1], " (",
      sum(km$cluster == km$cluster[1]), ")"
    )
  )
  single <- som_girafe(km, iris[1], type = "profiles", ggplot = TRUE)
  expect_identical(nrow(hover_data(single)), 150L)
  # the sizes and the projection
  hover <- hover_data(som_girafe(
    km,
    type = "sizes", fill = iris$Species, ggplot = TRUE
  ))
  expect_identical(nrow(hover), 9L)
  expect_true(all(grepl("^<b>cluster [123]</b><br>", hover$tooltip)))
  hover <- hover_data(som_girafe(km, type = "sizes", ggplot = TRUE))
  expect_identical(
    hover$tooltip, paste0("<b>cluster ", 1:3, "</b><br>", table(km$cluster))
  )
  hover <- hover_data(som_girafe(km, type = "projection", ggplot = TRUE))
  expect_identical(nrow(hover), 153L)
  expect_identical(sum(grepl("^prototype of cluster", hover$tooltip)), 3L)
  # the other displays have no tooltip
  expect_s3_class(som_girafe(km, type = "training"), "girafe")
  expect_s3_class(som_girafe(km), "girafe")
  expect_snapshot(som_girafe(km, ggplot = NA), error = TRUE)
})

test_that("descriptions and super-clusters have interactive charts (#224)", {
  skip_if_not_installed("ggplot2")
  X <- scale(as.matrix(iris[1:4]))
  map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  description <- describe_units(map, clusters = clusters)
  bars <- description_display(description, "bars", 2, 2)
  gtm <- without_coarse_warning(
    fit(gtm_model(som_grid(6, 5, topology = "hexagonal")), X)
  )
  gtm_clusters <- super_cluster(gtm, k = 2)
  if (rlang::is_installed("ggiraph")) {
    for (plot in list(
      som_girafe(description, type = "bars", ggplot = TRUE),
      som_girafe(clusters, type = "bars", ggplot = TRUE)
    )) {
      expect_setequal(hover_data(plot)$tooltip, chart_tips(bars, "bars"))
    }
    hover <- hover_data(som_girafe(clusters, type = "profiles", ggplot = TRUE))
    expect_match(hover$tooltip[1], "<br>super-cluster [123] \\(")
    expect_s3_class(som_girafe(gtm_clusters, type = "bars"), "girafe")
    expect_snapshot(som_girafe(clusters, type = "bars", fill = 1), error = TRUE)
  }
  if (rlang::is_installed("plotly")) {
    for (figure in list(
      som_plotly(description, type = "bars"),
      som_plotly(clusters, type = "bars", threshold = 2)
    )) {
      expect_true(all(chart_tips(bars, "bars") %in% figure_texts(figure)))
    }
    expect_s3_class(som_plotly(clusters, type = "profiles"), "plotly")
    expect_s3_class(som_plotly(gtm_clusters, type = "profiles"), "plotly")
    # one partition only
    expect_warning(
      som_plotly(clusters, type = "bars", k = 2:3),
      class = "yasomi_warning_unused_argument"
    )
  }
})
