## The choice of the number of clusters of a k-means (#225): measures of a
## partition, som_tune() and som_reliability()

test_that("the silhouette of a k-means is that of its partition (#225)", {
  skip_if_not_installed("cluster")
  X <- scale(as.matrix(iris[1:4]))
  rows <- c(1, 51, 101, 120)
  model <- kmeans_model(4, init = X[rows, ])
  km <- fit(model, X)
  reference <- function(cluster, distances) {
    mean(cluster::silhouette(cluster, distances)[, 3])
  }
  expected <- reference(km$cluster, dist(X))
  expect_equal(average_silhouette(km), expected)
  # by blocks of any size
  expect_equal(average_silhouette(km, block = 7L), expected)
  expect_equal(negative_silhouette(km), -expected)
  # dissimilarities and kernels
  coefficients <- selection_matrix(rows, 150)
  relational <- fit(update(model, init = coefficients), dist(X))
  kernel <- fit(
    update(model, init = coefficients), as_kernel_matrix(tcrossprod(X))
  )
  expect_equal(average_silhouette(relational), expected)
  expect_equal(average_silhouette(kernel), expected)
  # (dissimilarities that are not Euclidean give a warning)
  manhattan <- dist(X, method = "manhattan")
  other <- suppressWarnings(fit(update(model, init = coefficients), manhattan))
  expect_equal(average_silhouette(other), reference(other$cluster, manhattan))
  # the weights are replication counts
  weights <- rep(c(1, 2, 0, 3), length.out = 150)
  weighted <- fit(model, X, weights = weights)
  copies <- rep(1:150, weights)
  expect_equal(
    average_silhouette(weighted),
    reference(weighted$cluster[copies], dist(X[copies, ]))
  )
  # other weights leave observations out
  kept <- rep(c(TRUE, FALSE, TRUE), 50)
  expect_equal(
    average_silhouette(km, weights = as.numeric(kept)),
    reference(
      match(km$cluster[kept], unique(km$cluster[kept])), dist(X[kept, ])
    )
  )
})

test_that("the silhouette handles small clusters (#225)", {
  X <- cbind(c(0, 0.1, 0.2, 5, 5.2, 20), 0)
  km <- fit(kmeans_model(3, init = X[c(1, 4, 6), ]), X)
  expect_identical(km$cluster, c(1L, 1L, 1L, 2L, 2L, 3L))
  distances <- as.matrix(dist(X))
  widths <- vapply(1:5, function(i) {
    own <- setdiff(which(km$cluster == km$cluster[i]), i)
    inside <- mean(distances[i, own])
    outside <- min(vapply(setdiff(1:3, km$cluster[i]), function(g) {
      mean(distances[i, km$cluster == g])
    }, 1))
    (outside - inside) / max(inside, outside)
  }, 1)
  # the observation alone in its cluster counts for 0
  expect_equal(average_silhouette(km), sum(widths) / 6)
  # one cluster has no silhouette, nor identical observations a ratio
  expect_identical(
    average_silhouette(fit(kmeans_model(1, init = X[1, , drop = FALSE]), X)),
    NA_real_
  )
  same <- matrix(1, 4, 2)
  flat <- suppressWarnings(fit(kmeans_model(2, init = same[1:2, ]), same))
  expect_identical(flat$cluster, rep(1L, 4))
  expect_identical(average_silhouette(flat), NA_real_)
  twins <- rbind(same, same + 3)
  two <- fit(kmeans_model(2, init = twins[c(1, 5), ]), twins)
  expect_equal(average_silhouette(two), 1)
  expect_error(
    average_silhouette(fit(km$model, X, keep_data = FALSE)),
    class = "yasomi_error_missing_data"
  )
})

test_that("the sums of squares compare numbers of clusters (#225)", {
  X <- scale(as.matrix(iris[1:4]))
  km <- fit(kmeans_model(3, init = X[c(1, 51, 101), ]), X)
  described <- summary(km)
  expect_equal(clusters_r_squared(km), described$r_squared)
  expect_equal(pseudo_f(km), described$pseudo_f)
  expect_error(
    pseudo_f(fit(km$model, X, keep_data = FALSE)),
    class = "yasomi_error_missing_data"
  )
})

test_that("som_tune() chooses the number of clusters (#225)", {
  X <- scale(as.matrix(iris[1:4]))
  measures <- c("silhouette", "explained_variance", "pseudo_f", "size")
  tuning <- withr::with_seed(1, som_tune(
    kmeans_model(2), X,
    k = 2:5, measures = measures
  ))
  results <- tuning$results
  expect_identical(results$k, 2:5)
  expect_identical(tuning$criterion, "negative_silhouette")
  expect_equal(results$criterion, -results$silhouette)
  expect_identical(tuning$best_index, which.max(results$silhouette))
  expect_s3_class(tuning$best, "kmeans_fit")
  expect_identical(nrow(tuning$best$prototypes), results$k[tuning$best_index])
  expect_equal(results$size, as.numeric(2:5))
  # more clusters explain more, with a smaller error
  expect_false(is.unsorted(results$explained_variance))
  expect_false(is.unsorted(rev(results$quantisation_error)))
  for (i in 1:4) {
    km <- tuning$front_maps[[match(i, which(results$pareto))]]
    expect_equal(results$explained_variance[i], clusters_r_squared(km))
    expect_equal(results$pseudo_f[i], pseudo_f(km))
  }
  described <- format(tuning)
  expect_match(described, "Tuning of a k-means", all = FALSE)
  expect_match(described, "Best setting: `k = 2`", all = FALSE, fixed = TRUE)
  expect_match(described, "Best clustering:", all = FALSE)
  expect_match(described, "number of clusters", all = FALSE)
  # other arguments, another criterion
  robust <- withr::with_seed(1, som_tune(
    kmeans_model(3), X,
    algorithm = list(som_batch(), som_batch(robust = TRUE)),
    criterion = quantisation_error
  ))
  expect_identical(nrow(robust$results), 2L)
  expect_identical(robust$best_index, 1L)
  expect_snapshot(error = TRUE, {
    som_tune(kmeans_model(2), X, k = 2:3, measures = "topographic_error")
    som_tune(kmeans_model(2), X, max_radius = 2:3)
    som_tune(kmeans_model(2), X, k = c(2, 0))
  })
})

test_that("the criterion of a k-means is cross-validated (#225)", {
  X <- scale(as.matrix(iris[1:4]))
  fold <- rep(1:3, 50)
  model <- kmeans_model(3, init = X[c(1, 51, 101), ])
  tuning <- som_tune(model, X,
    algorithm = list(som_batch(), som_batch(robust = TRUE)), folds = fold
  )
  held_out <- vapply(1:3, function(f) {
    km <- fit(model, X, weights = as.numeric(fold != f))
    negative_silhouette(km, weights = as.numeric(fold == f))
  }, 1)
  expect_equal(tuning$results$criterion[1], mean(held_out))
  expect_match(format(tuning), "(held out)", all = FALSE, fixed = TRUE)
})

test_that("som_reliability() measures the stability of the clusters (#225)", {
  X <- scale(as.matrix(iris[1:4]))
  rownames(X) <- paste0("flower", 1:150)
  model <- kmeans_model(3, init = X[c(1, 51, 101), ])
  reliability <- withr::with_seed(3, som_reliability(model, X, n_boot = 6))
  expect_s3_class(
    reliability, c("kmeans_reliability", "som_reliability"),
    exact = TRUE
  )
  reference <- fit(model, X)
  expect_identical(reliability$reference$cluster, reference$cluster)
  expect_s3_class(reliability$reference, "kmeans_fit")
  # the same samples, clustered one by one
  n <- 150L
  naive <- withr::with_seed(3, lapply(1:6, function(b) {
    times <- tabulate(sample.int(n, n, replace = TRUE), n)
    km <- fit(model, X, weights = times)
    kept <- times > 0
    jaccard <- vapply(1:3, function(group) {
      mine <- reference$cluster[kept] == group
      max(vapply(1:3, function(other) {
        theirs <- km$cluster[kept] == other
        sum(mine & theirs) / sum(mine | theirs)
      }, 1))
    }, 1)
    list(
      together = outer(km$cluster, km$cluster, "=="), jaccard = jaccard,
      in_bag = quantisation_error(km),
      out = quantisation_error(km, weights = as.numeric(!kept))
    )
  }))
  frequency <- Reduce(`+`, lapply(naive, `[[`, "together")) / 6
  expect_equal(reliability$frequency, frequency)
  expect_equal(reliability$jaccard, t(vapply(naive, `[[`, numeric(3), "jaccard")))
  expect_equal(reliability$errors$in_bag, vapply(naive, `[[`, 1, "in_bag"))
  expect_equal(reliability$errors$out_of_bag, vapply(naive, `[[`, 1, "out"))
  expect_identical(unique(reliability$errors$measure), "quantisation_error")
  # an observation is stable when it stays with those of its cluster
  same <- outer(reference$cluster, reference$cluster, "==")
  diag(same) <- FALSE
  expect_equal(
    reliability$observations$stability,
    rowSums(frequency * same) / rowSums(same)
  )
  expect_named(
    reliability$observations, c("observation", "cluster", "stability")
  )
  expect_identical(rownames(reliability$observations), rownames(X))
  expect_identical(reliability$observations$cluster, reference$cluster)
  expect_named(reliability$clusters, c("cluster", "jaccard", "dissolved"))
  expect_equal(reliability$clusters$jaccard, colMeans(reliability$jaccard))
  glanced <- glance(reliability)
  expect_equal(glanced$radius, 0)
  expect_equal(glanced$jaccard, mean(reliability$clusters$jaccard))
  expect_equal(glanced$quantisation_error, quantisation_error(reference))
  expect_true(is.na(glanced$topographic_error))
  expect_snapshot(reliability)
  # the clusters can be grouped, and some arguments do not apply
  grouped <- withr::with_seed(3, som_reliability(model, X,
    n_boot = 3, clusters = function(map) c(1, 2, 2)
  ))
  expect_identical(nrow(grouped$clusters), 2L)
  expect_warning(
    som_reliability(model, X, n_boot = 2, radius = 1),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(
    som_reliability(kmeans_model(2), table(iris$Species, iris[[1]] > 5)),
    error = TRUE
  )
  # random starts, dissimilarities
  relational <- withr::with_seed(4, som_reliability(
    kmeans_model(3, n_init = 2), dist(X),
    n_boot = 3
  ))
  expect_s3_class(relational$reference, "kmeans_relational")
})

test_that("the reliability of a k-means is drawn (#225)", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  X <- scale(as.matrix(iris[1:4]))
  model <- kmeans_model(3, init = X[c(1, 51, 101), ])
  reliability <- withr::with_seed(3, som_reliability(model, X, n_boot = 6))
  stability <- ggplot2::fortify(reliability)
  expect_named(stability, c("observation", "cluster", "stability"))
  expect_identical(levels(stability$cluster), c("1", "2", "3"))
  jaccard <- ggplot2::fortify(reliability, type = "clusters")
  expect_named(jaccard, c("boot", "cluster", "jaccard"))
  expect_equal(jaccard$jaccard, c(reliability$jaccard))
  errors <- ggplot2::fortify(reliability, type = "errors")
  expect_identical(levels(errors$measure), "quantisation error")
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "kmeans reliability stability", ggplot2::autoplot(reliability)
  )
  vdiffr::expect_doppelganger(
    "kmeans reliability clusters",
    ggplot2::autoplot(reliability, type = "clusters")
  )
})
