## The displays of a k-means, and the charts shared with the super-clusters
## (#224)
skip_on_cran()

#' A k-means of the iris flowers, with weights
#'
#' @returns A list with the data `X`, the `weights` and the k-means `km`.
#' @noRd
kmeans_display_data <- function() {
  X <- as.matrix(iris[1:4])
  weights <- rep(c(1, 2, 0.5), length.out = 150)
  # the initial prototypes are in the space of the scaled data
  model <- kmeans_model(3,
    init = scale(X)[c(1, 51, 101), ], scaling = "unit_variance"
  )
  list(X = X, weights = weights, km = fit(model, X, weights = weights))
}

test_that("the bars of a k-means are those of its description (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  bars <- ggplot2::fortify(d$km)
  expect_identical(
    bars, ggplot2::fortify(describe_units(d$km), type = "bars")
  )
  expect_match(levels(bars$panel), "^cluster [123] \\(")
  # other variables, and another threshold
  species <- ggplot2::fortify(d$km, iris["Species"], threshold = 5)
  expect_identical(
    species,
    ggplot2::fortify(
      describe_units(d$km, iris["Species"]),
      type = "bars", threshold = 5
    )
  )
  # a k-means of dissimilarities has no training variables
  relational <- fit(
    kmeans_model(3, init = selection_matrix(c(1, 51, 101), 150)), dist(d$X)
  )
  expect_named(
    ggplot2::fortify(relational), c("cluster", "size")
  )
  expect_identical(
    ggplot2::fortify(relational, iris[1:2])$deviation,
    describe_units(relational, iris[1:2])$deviation
  )
  expect_error(
    ggplot2::fortify(relational, type = "bars"),
    class = "yasomi_error_unsupported"
  )
})

test_that("the profiles are the standardised observations (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  profiles <- ggplot2::fortify(d$km, type = "profiles")
  expect_named(profiles, c(
    "group", "panel", "observation", "variable", "value", "centre"
  ))
  expect_identical(levels(profiles$variable), rev(colnames(d$X)))
  w <- d$weights
  for (variable in colnames(d$X)) {
    x <- d$X[, variable]
    centre <- sum(w * x) / sum(w)
    z <- (x - centre) / sqrt(sum(w * (x - centre)^2) / sum(w))
    rows <- profiles[profiles$variable == variable, ]
    expect_identical(rows$observation, 1:150)
    expect_identical(rows$group, d$km$cluster)
    expect_equal(rows$value, unname(z))
    means <- tapply(w * z, d$km$cluster, sum) / tapply(w, d$km$cluster, sum)
    expect_equal(rows$centre, unname(c(means[d$km$cluster])))
  }
  sizes <- tapply(w, d$km$cluster, sum)
  expect_identical(
    levels(profiles$panel),
    sprintf(
      "cluster %d (%s)", 1:3, vapply(sizes, format, character(1), digits = 3)
    )
  )
  # the factors are left out, and a variable alone is drawn
  mixed <- ggplot2::fortify(d$km, iris[c(5, 1)], type = "profiles")
  expect_identical(levels(mixed$variable), "Sepal.Length")
  expect_s3_class(
    ggplot2::autoplot(d$km, data = iris[c(5, 1)], type = "profiles"), "ggplot"
  )
  expect_snapshot(
    ggplot2::autoplot(d$km, data = iris["Species"], type = "profiles"),
    error = TRUE
  )
  # a constant variable stays at zero
  constant <- ggplot2::fortify(
    d$km, cbind(d$X[, 1:2], one = 1),
    type = "profiles"
  )
  expect_identical(unique(constant$value[constant$variable == "one"]), 0)
  # missing values are skipped
  Y <- d$X
  Y[c(3, 60), 2] <- NA
  missing <- ggplot2::fortify(d$km, Y, type = "profiles")
  expect_identical(which(is.na(missing$value)), c(150L + 3L, 150L + 60L))
  expect_false(anyNA(missing$centre))
})

test_that("the sizes of the clusters are split by a factor (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  sizes <- ggplot2::fortify(d$km, type = "sizes")
  expect_equal(sizes$size, unname(c(tapply(d$weights, d$km$cluster, sum))))
  expect_identical(sizes$cluster, factor(1:3))
  by_species <- ggplot2::fortify(d$km, type = "sizes", fill = iris$Species)
  expect_named(by_species, c("cluster", "level", "size"))
  expected <- tapply(d$weights, list(d$km$cluster, iris$Species), sum)
  expected[is.na(expected)] <- 0
  expect_equal(by_species$size, c(expected))
  expect_identical(levels(by_species$level), levels(iris$Species))
  # a level for the missing values, and unweighted counts
  plain <- fit(d$km$model, d$X)
  wide <- ifelse(iris$Sepal.Width > 3, "wide", "narrow")
  wide[1:4] <- NA
  with_missing <- ggplot2::fortify(plain, type = "sizes", fill = wide)
  expect_identical(levels(with_missing$level), c("narrow", "wide", "NA"))
  expect_equal(sum(with_missing$size[with_missing$level == "NA"]), 4)
  expect_equal(sum(with_missing$size), 150)
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(d$km, type = "sizes", fill = iris$Sepal.Length)
    ggplot2::autoplot(d$km, type = "sizes", fill = c("a", "b"))
  })
  expect_error(
    ggplot2::autoplot(d$km, type = "sizes", fill = 1:150),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    ggplot2::autoplot(d$km, type = "sizes", fill = "a"),
    class = "yasomi_error_dimension"
  )
})

test_that("a k-means is projected on its principal axes (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  projected <- ggplot2::fortify(d$km, type = "projection")
  expect_named(projected, c("kind", "cluster", "x", "y"))
  expect_identical(table(projected$kind)[["prototype"]], 3L)
  observations <- projected[projected$kind == "observation", ]
  expect_identical(as.integer(observations$cluster), d$km$cluster)
  # the principal axes of the data, up to their signs
  # (the data kept by the k-means are scaled)
  pca <- stats::prcomp(d$km$data)
  expect_equal(abs(observations$x), abs(unname(pca$x[, 1])))
  expect_equal(abs(observations$y), abs(unname(pca$x[, 2])))
  # without the data, the prototypes alone
  lean <- fit(d$km$model, d$X, weights = d$weights, keep_data = FALSE)
  expect_identical(
    as.character(ggplot2::fortify(lean, type = "projection")$kind),
    rep("prototype", 3)
  )
  kernel <- fit(
    kmeans_model(3, init = selection_matrix(c(1, 51, 101), 150)),
    as_kernel_matrix(tcrossprod(scale(d$X)))
  )
  expect_error(
    ggplot2::autoplot(kernel, type = "projection"),
    class = "yasomi_error_unsupported"
  )
})

test_that("the training and the weights of a k-means are drawn (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  training <- ggplot2::fortify(d$km, type = "training")
  expect_identical(training$assignment, seq_len(nrow(d$km$trace)))
  expect_identical(training$error, d$km$trace$error)
  expect_snapshot(ggplot2::autoplot(d$km, type = "weights"), error = TRUE)
  adaptive <- fit(
    update(d$km$model, algorithm = som_batch(adaptive = TRUE)), d$X
  )
  history <- ggplot2::fortify(adaptive, type = "weights")
  expect_named(history, c("assignment", "view", "weight", "share"),
    ignore.order = TRUE
  )
  expect_identical(levels(history$view), colnames(d$X))
  last <- ggplot2::fortify(adaptive, type = "weights", form = "bars")
  expect_identical(nrow(last), 4L)
  expect_equal(sum(last$share), 1)
})

test_that("the displays of a k-means check their arguments (#224)", {
  skip_if_not_installed("ggplot2")
  d <- kmeans_display_data()
  expect_warning(
    ggplot2::autoplot(d$km, type = "sizes", threshold = 3),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    ggplot2::fortify(d$km, iris["Species"], type = "training"),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(d$km, threshold = "a")
    autoplot.kmeans_fit(kmeans_map(d$km))
  })
  # the displays of a map are not those of a k-means
  expect_error(ggplot2::autoplot(d$km, type = "hits"), "should be one of")
  expect_error(ggplot2::autoplot(d$km, type = "sizes", other = 3),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("super-clusters have the charts of a k-means (#224)", {
  skip_if_not_installed("ggplot2")
  X <- scale(as.matrix(iris[1:4]))
  map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
  clusters <- super_cluster(map, k = 3)
  expect_identical(
    ggplot2::fortify(clusters, type = "bars"),
    ggplot2::fortify(describe_units(map, clusters = clusters), type = "bars")
  )
  expect_identical(
    ggplot2::fortify(clusters, iris["Species"], type = "bars", threshold = 4),
    ggplot2::fortify(
      describe_units(map, iris["Species"], clusters),
      type = "bars", threshold = 4
    )
  )
  profiles <- ggplot2::fortify(clusters, type = "profiles")
  group <- clusters$cluster[map$unit]
  expect_identical(profiles$group[1:150], unname(group))
  expect_identical(
    levels(profiles$panel),
    sprintf("super-cluster %d (%d)", 1:3, tabulate(group, 3))
  )
  expect_equal(
    profiles$centre[profiles$variable == "Petal.Width"],
    unname(c(tapply(X[, 4], group, mean)[group])) /
      sqrt(mean(X[, 4]^2))
  )
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(clusters, type = "bars", fill = 1)
    ggplot2::autoplot(clusters, type = "profiles", threshold = 3)
    ggplot2::autoplot(super_cluster(map), type = "bars")
  })
  # the super-clusters of a GTM too
  gtm <- without_coarse_warning(
    fit(gtm_model(som_grid(6, 5, topology = "hexagonal")), X)
  )
  gtm_clusters <- super_cluster(gtm, k = 2)
  expect_match(
    levels(ggplot2::fortify(gtm_clusters, type = "profiles")$panel),
    "^super-cluster [12] \\("
  )
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "super-cluster bars", ggplot2::autoplot(clusters, type = "bars")
  )
  vdiffr::expect_doppelganger(
    "super-cluster profiles", ggplot2::autoplot(clusters, type = "profiles")
  )
})

test_that("the displays of a k-means are drawn (#224)", {
  skip_if_not_installed("vdiffr")
  d <- kmeans_display_data()
  vdiffr::expect_doppelganger("kmeans bars", ggplot2::autoplot(d$km))
  vdiffr::expect_doppelganger(
    "kmeans bars of a factor",
    ggplot2::autoplot(d$km, data = iris["Species"])
  )
  vdiffr::expect_doppelganger(
    "kmeans profiles", ggplot2::autoplot(d$km, type = "profiles")
  )
  vdiffr::expect_doppelganger(
    "kmeans sizes", ggplot2::autoplot(d$km, type = "sizes")
  )
  vdiffr::expect_doppelganger(
    "kmeans sizes by a factor",
    ggplot2::autoplot(d$km, type = "sizes", fill = iris$Species)
  )
  vdiffr::expect_doppelganger(
    "kmeans projection", ggplot2::autoplot(d$km, type = "projection")
  )
  vdiffr::expect_doppelganger(
    "kmeans training", ggplot2::autoplot(d$km, type = "training")
  )
  adaptive <- fit(
    update(d$km$model, algorithm = som_batch(adaptive = TRUE)), d$X
  )
  vdiffr::expect_doppelganger(
    "kmeans weights",
    ggplot2::autoplot(adaptive, type = "weights", form = "bars")
  )
})
