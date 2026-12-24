#' Cluster means of the columns of a data frame, computed naively
#'
#' @param data a data frame of numerical columns.
#' @param cluster the cluster of each row.
#' @param k the number of clusters.
#' @returns A matrix with one row per cluster and one column per column of
#'   `data`.
#' @noRd
naive_cluster_means <- function(data, cluster, k) {
  t(vapply(seq_len(k), function(j) {
    colMeans(data[cluster == j, , drop = FALSE])
  }, numeric(ncol(data))))
}

test_that("a k-means with factors is the k-means of its coded matrix", {
  data <- mixed_data()
  for (scaling in c("none", "centre", "unit_variance")) {
    set.seed(3)
    model <- kmeans_model(3, scaling = scaling)
    km <- fit(model, data)
    raw <- fit(kmeans_model(3, factors = "raw"), data)
    scaled <- sweep(sweep(raw$data, 2, km$scaling$centre), 2,
      km$scaling$scale,
      FUN = "/"
    )
    expect_equal(km$data, scaled)
    # the same clustering from the same initial prototypes
    set.seed(3)
    direct <- fit(kmeans_model(3), scaled)
    expect_equal(km$prototypes, direct$prototypes)
    expect_equal(km$cluster, direct$cluster)
    expect_equal(km$trace, direct$trace)
  }
  # the numerical variables are scaled, the indicators keep their weights
  expect_equal(
    unname(km$scaling$scale[1:2]),
    c(stats::sd(data$x), stats::sd(data$y))
  )
  expect_equal(km$scaling, fit(som_model(som_grid(2, 2),
    scaling = "unit_variance"
  ), data)$scaling)
  # the coded variables, as for a map
  expect_equal(km$coding, fit(som_model(som_grid(2, 2)), data)$coding)
  # the k-means of the coded matrix is that of Lloyd's algorithm
  initial <- scaled[c(1, 7, 20), ]
  km <- fit(kmeans_model(3, init = initial, scaling = "unit_variance"), data)
  expected <- reference_lloyd(scaled, initial)
  expect_equal(km$cluster, expected$cluster)
  expect_equal(km$prototypes, expected$centres, ignore_attr = TRUE)
})

test_that("a weighted k-means scales and codes with the weights", {
  data <- mixed_data()
  weights <- rep(c(1, 3, 0.5), length.out = nrow(data))
  model <- kmeans_model(3,
    init = som_init_given(diag(1, 3, 12)),
    scaling = "unit_variance"
  )
  km <- fit(model, data, weights = weights)
  map <- fit(som_model(som_grid(2, 2), scaling = "unit_variance"), data,
    weights = weights
  )
  expect_equal(km$scaling, map$scaling)
  expect_equal(km$weights, weights)
})

test_that("the k-means takes a formula", {
  data <- mixed_data()
  model <- kmeans_model(2,
    init = matrix(c(-1, 1, 1, 3, 1, 0, 0, 1, 0, 0), 2),
    ordered = "integer"
  )
  km <- fit(model, ~ log(2 + x) + size + colour, data = data)
  expect_equal(colnames(km$prototypes), c(
    "log(2 + x)", "size", "colour_red", "colour_blue", "colour_green"
  ))
  expect_equal(unname(km$data[, 1]), log(2 + data$x))
  expect_equal(unname(km$data[, 2]), as.double(as.integer(data$size)))
  # the formula can come first
  expect_equal(fit(model, ~ log(2 + x) + size + colour, data), km)
  expect_s3_class(km$coding$terms, "terms")
  expect_snapshot(
    fit(model, y ~ x, data),
    error = TRUE
  )
})

test_that("the k-means refuses scaled kernels", {
  data <- mixed_data()
  kernel <- as_kernel_matrix(tcrossprod(as.matrix(data[1:2])))
  expect_error(
    fit(kmeans_model(2, scaling = "centre"), kernel),
    class = "yasomi_error_unsupported"
  )
})

test_that("predict() assigns new data to the clusters", {
  data <- mixed_data()
  set.seed(5)
  km <- fit(kmeans_model(3, scaling = "unit_variance"), data)
  predicted <- predict(km, data)
  expect_named(predicted, c(".cluster", ".distance"))
  # the partition is stable: the prototypes keep their observations
  expect_true(km$trace$stable[nrow(km$trace)])
  expect_equal(predicted$.cluster, km$cluster)
  expect_equal(
    predicted$.distance,
    sqrt(rowSums((km$data - km$prototypes[km$cluster, ])^2))
  )
  # the variables are matched by name
  expect_equal(
    predict(km, data[c(6:1, 7:60), rev(names(data))])$.cluster[6:1],
    km$cluster[1:6]
  )
  # an unknown level is coded as a missing value, with a warning
  new_data <- data[1:3, ]
  new_data$shape <- c("square", "triangle", "circle")
  expect_warning(
    unknown <- predict(km, new_data),
    class = "yasomi_warning_novel_level"
  )
  missing <- new_data
  missing$shape[2] <- NA
  expect_equal(unknown, predict(km, missing))
  expect_error(predict(km, data, 1), class = "rlib_error_dots_nonempty")
})

test_that("the kernel k-means predicts from the kernel values", {
  X <- scale(as.matrix(iris[1:4]))
  set.seed(4)
  km <- fit(kmeans_model(3), X)
  set.seed(4)
  kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X)))
  expect_equal(kkm$cluster, km$cluster)
  new_data <- X[c(3, 60, 140), ] + 0.1
  expected <- predict(km, new_data)
  predicted <- predict(kkm, tcrossprod(X, new_data),
    new_data_norms = rowSums(new_data^2)
  )
  expect_equal(predicted, expected)
  expect_error(predict(kkm, tcrossprod(X, new_data)), "new_data_norms")
})

test_that("tidy() and augment() give the clusters in the units of the data", {
  data <- mixed_data()
  rownames(data) <- paste0("o", seq_len(nrow(data)))
  set.seed(6)
  km <- fit(kmeans_model(3, scaling = "unit_variance"),
    ~ log(2 + x) + y + colour + size,
    data = data
  )
  augmented <- augment(km)
  expect_named(augmented, c(
    "log(2 + x)", "y", "colour", "size", ".cluster", ".distance"
  ))
  expect_equal(augmented[["log(2 + x)"]], log(2 + data$x))
  expect_equal(augmented$colour, droplevels(data$colour))
  expect_equal(augmented$size, data$size)
  expect_equal(rownames(augmented), rownames(data))
  expect_equal(augmented$.cluster, km$cluster)
  expect_equal(augmented$.distance, predict(km, data)$.distance)
  # the prototypes are the means of the clusters, in the units of the data
  tidied <- tidy(km)
  expect_equal(tidied$cluster, 1:3)
  expect_equal(tidied$size, tabulate(km$cluster, 3))
  values <- data.frame(
    log(2 + data$x), data$y,
    naive_indicators(data$colour, c("red", "blue", "green")),
    naive_indicators(data$size, c("small", "medium", "large"))
  )
  expect_equal(
    as.matrix(tidied[colnames(km$prototypes)]),
    naive_cluster_means(values, km$cluster, 3),
    ignore_attr = TRUE
  )
  # given data
  expect_equal(augment(km, data[1:2])[1:2], data[1:2])
  expect_error(augment(km, data[1:5, ]), class = "yasomi_error_dimension")
  expect_error(augment(km, "a"), class = "yasomi_error_unsupported")
  expect_error(augment(km, data, 1), class = "rlib_error_dots_nonempty")
  expect_error(tidy(km, 1), class = "rlib_error_dots_nonempty")
  # without the data
  lean <- fit(kmeans_model(3), data[1:2], keep_data = FALSE)
  expect_error(augment(lean), class = "yasomi_error_missing_data")
  expect_named(tidy(lean), c("cluster", "size", "x", "y"))
  # unnamed variables
  unnamed <- fit(kmeans_model(2), unname(as.matrix(data[1:2])))
  expect_named(tidy(unnamed), c("cluster", "size", "V1", "V2"))
})

test_that("the tidiers describe the kernel k-means", {
  X <- scale(as.matrix(iris[1:4]))
  set.seed(4)
  kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X)))
  expect_error(augment(kkm), class = "yasomi_error_missing_data")
  augmented <- augment(kkm, iris)
  expect_equal(augmented$Species, iris$Species)
  set.seed(4)
  km <- fit(kmeans_model(3), X)
  expect_equal(augmented$.distance, augment(km)$.distance)
  expect_equal(tidy(kkm), tidy(km)[c("cluster", "size")])
  expect_error(
    augment(kkm, as_kernel_matrix(tcrossprod(X))),
    class = "yasomi_error_unsupported"
  )
})

test_that("glance() summarises the k-means", {
  set.seed(7)
  km <- fit(kmeans_model(3, scaling = "unit_variance"), iris)
  glanced <- glance(km)
  expect_equal(glanced, data.frame(
    clusters = 3L, observations = 150L,
    quantisation_error = quantisation_error(km),
    iterations = nrow(km$trace), stable = TRUE
  ))
  expect_error(glance(km, 1), class = "rlib_error_dots_nonempty")
})

test_that("the scaling and the coding of the k-means are described", {
  data <- mixed_data()
  model <- kmeans_model(2,
    init = som_init_given(diag(1, 2, 5)), scaling = "centre",
    ordered = "integer"
  )
  expect_snapshot({
    model
    kmeans_model(2, factors = "famd")
    fit(model, ~ x + colour + size, data = data)
  })
})

test_that("k-means++ draws spread observations", {
  X <- scale(iris[1:4])
  squared <- as.matrix(dist(X))^2
  grid <- som_grid(4, 3)
  weights <- rep(c(1, 0, 2), 50)
  for (candidates in c(1, 3)) {
    init <- som_init_random("kmeans++", candidates = candidates)
    seeds <- withr::with_seed(4, naive_plus_plus(squared, 12,
      candidates = candidates
    ))
    expect_identical(
      withr::with_seed(4, initial_prototypes(init, X, grid)),
      X[seeds, ]
    )
    weighted <- withr::with_seed(4, naive_plus_plus(squared, 12,
      weights = weights, candidates = candidates
    ))
    expect_identical(
      withr::with_seed(4, initial_prototypes(init, X, grid, weights)),
      X[weighted, ]
    )
    # the observations of zero weight are never drawn
    expect_true(all(weights[weighted] > 0))
    # dissimilarities and kernels give the same seeds, as coefficients
    one_hot <- diag(1, 150)[seeds, ]
    expect_identical(
      withr::with_seed(4, initial_prototypes(init, dist(X), grid)),
      one_hot
    )
    expect_identical(
      withr::with_seed(4, initial_prototypes(
        init, as_kernel_matrix(tcrossprod(X)), grid
      )),
      one_hot
    )
  }
  # capped distances, for the three types of data
  for (candidates in c(1, 2)) {
    init <- som_init_random("kmeans++", candidates = candidates, cap = 0.3)
    for (w in list(NULL, weights)) {
      seeds <- withr::with_seed(9, naive_plus_plus(squared, 12,
        weights = w, candidates = candidates, cap = 0.3
      ))
      expect_identical(
        withr::with_seed(9, initial_prototypes(init, X, grid, w)), X[seeds, ]
      )
      expect_identical(
        withr::with_seed(9, initial_prototypes(init, dist(X), grid, w)),
        diag(1, 150)[seeds, ]
      )
    }
  }
  # more seeds than distinct observations: they are drawn again
  few <- X[c(1, 51, 101, 1), ]
  seeds <- withr::with_seed(2, initial_prototypes(
    som_init_random("kmeans++"), few, som_grid(3, 2)
  ))
  expect_identical(nrow(unique(seeds)), 3L)
  expect_identical(nrow(seeds), 6L)
})

test_that("k-means++ is the default initialisation of the k-means", {
  X <- scale(iris[1:4])
  model <- kmeans_model(3, n_init = 1)
  expect_identical(model$init, som_init_random("kmeans++"))
  seeds <- withr::with_seed(8, naive_plus_plus(as.matrix(dist(X))^2, 3))
  expect_identical(
    withr::with_seed(8, fit(model, X))$cluster,
    fit(kmeans_model(3, init = X[seeds, ]), X)$cluster
  )
  K <- as_kernel_matrix(tcrossprod(X))
  kernel <- withr::with_seed(8, fit(model, K))
  expect_identical(kernel$cluster, withr::with_seed(8, fit(model, X))$cluster)
  # a map can start from it, and som_tune() restarts it
  map <- withr::with_seed(3, fit(
    som_model(som_grid(3, 2), init = som_init_random("kmeans++")), X
  ))
  expect_s3_class(map, "som_numeric")
  expect_true(random_fit(som_model(som_grid(3, 2),
    init = som_init_random("kmeans++")
  )))
  expect_snapshot({
    som_init_random("kmeans++")
    som_init_random("kmeans++", candidates = 3)
  })
  expect_snapshot(som_init_random("partition", candidates = 2), error = TRUE)
  expect_error(som_init_random("kmeans++", candidates = 0))
})

test_that("capped distances keep k-means++ away from the outliers (#234)", {
  X <- withr::with_seed(12, rbind(
    matrix(stats::rnorm(120), 60), matrix(stats::rnorm(120), 60) + 6,
    c(500, -500), c(-800, 300)
  ))
  outliers <- function(init) {
    withr::with_seed(13, mean(replicate(200, {
      seeds <- initial_prototypes(init, X, som_grid(3, 1))
      any(abs(seeds) > 100)
    })))
  }
  # k-means++ nearly always starts from an outlier, the capped version rarely
  expect_gt(outliers(som_init_random("kmeans++")), 0.95)
  capped <- outliers(som_init_random("kmeans++", cap = 0.2))
  expect_lt(capped, 0.15)
  # as often as uniform draws would, in order of magnitude: 2 of 122, 3 times
  expect_gt(capped, 0)
  expect_identical(weighted_quantile(c(5, 1, 3, 2), c(1, 0, 2, 1), 0.5), 3)
  expect_identical(weighted_quantile(c(5, 1, 3, 2), rep(1, 4), 0.5), 2)
  expect_snapshot({
    som_init_random("kmeans++", cap = 0.2)
    som_init_random("kmeans++", candidates = 3, cap = 0.25)
  })
  expect_snapshot(error = TRUE, {
    som_init_random("kmeans++", cap = 1)
    som_init_random("kmeans++", cap = -0.1)
    som_init_random("observations", cap = 0.2)
    som_init_random("uniform", candidates = 2, cap = 0.2)
  })
})

test_that("the quantisation error of a k-means takes data and weights (#221)", {
  X <- scale(as.matrix(iris[1:4]))
  train <- seq(1, 150, by = 2)
  weights <- rep(c(0.5, 1, 2), 25)
  km <- fit(kmeans_model(4, init = X[c(1, 51, 101, 141), ]), X[train, ])
  squared <- function(X, centres) {
    outer(rowSums(X^2), rowSums(centres^2), "+") - 2 * tcrossprod(X, centres)
  }
  seen <- squared(X[train, ], km$prototypes)
  unseen <- squared(X[-train, ], km$prototypes)
  expect_equal(
    quantisation_error(km, weights = weights),
    sum(weights * apply(seen, 1, min)) / sum(weights)
  )
  expect_equal(quantisation_error(km, X[-train, ]), mean(apply(unseen, 1, min)))
  expect_equal(
    quantisation_error(km, X[-train, ], weights = weights),
    sum(weights * apply(unseen, 1, min)) / sum(weights)
  )
  # as the kernel k-means with the linear kernel
  kkm <- fit(
    kmeans_model(4, init = diag(1, 75)[match(c(1, 51, 101, 141), train), ]),
    as_kernel_matrix(tcrossprod(X[train, ]))
  )
  expect_identical(kkm$cluster, km$cluster)
  expect_equal(
    quantisation_error(kkm, weights = weights),
    quantisation_error(km, weights = weights)
  )
  expect_equal(
    quantisation_error(kkm, tcrossprod(X[train, ], X[-train, ]),
      new_data_norms = rowSums(X[-train, ]^2)
    ),
    quantisation_error(km, X[-train, ])
  )
  expect_error(quantisation_error(km, weights = 1:3),
    class = "yasomi_error_dimension"
  )
  light <- fit(kmeans_model(4), X, keep_data = FALSE)
  expect_error(quantisation_error(light, weights = rep(1, 150)),
    class = "yasomi_error_missing_data"
  )
})

test_that("update() changes a k-means specification (#221)", {
  short <- som_batch(max_iter = 20)
  model <- kmeans_model(3, algorithm = short, scaling = "centre")
  expect_identical(update(model), model)
  expect_identical(
    update(model, k = 4, scaling = "unit_variance"),
    kmeans_model(4, algorithm = short, scaling = "unit_variance")
  )
  # NULL restores the default value, but k has none
  expect_identical(
    update(model, algorithm = NULL, k = NULL),
    kmeans_model(3, scaling = "centre")
  )
  expect_snapshot(error = TRUE, {
    update(model, 4)
    update(model, centers = 4)
    update(model, k = 0)
  })
})

test_that("a map or a k-means starts from a k-means (#221)", {
  X <- scale(as.matrix(iris[1:4]))
  km <- withr::with_seed(1, fit(kmeans_model(6), X))
  expect_identical(som_init_given(km)$prototypes, km$prototypes)
  model <- som_model(som_grid(3, 2), init = km)
  expect_identical(
    fit(model, X)$unit,
    fit(update(model, init = km$prototypes), X)$unit
  )
  # a stable partition is not changed
  expect_identical(fit(kmeans_model(6, init = km), X)$cluster, km$cluster)
  # the type of the data is checked
  kkm <- withr::with_seed(
    1, fit(kmeans_model(6), as_kernel_matrix(tcrossprod(X)))
  )
  expect_identical(som_init_given(kkm)$type, "kernel")
  expect_error(fit(update(model, init = kkm), X),
    class = "yasomi_error_unsupported"
  )
})

test_that("the k-means refuses a contingency table (#221)", {
  counts <- table(iris$Species, iris$Petal.Width > 1)
  expect_snapshot(fit(kmeans_model(2), counts), error = TRUE)
  # its counts can be given as vectors
  expect_length(fit(kmeans_model(2), unclass(counts))$cluster, 3)
})
