## The functions that describe a map by its units, applied to a k-means (#224)

test_that("a k-means is described as a map (#224)", {
  X <- scale(as.matrix(iris[1:4]))
  km <- withr::with_seed(1, fit(kmeans_model(4), X))
  description <- describe_units(km)
  expect_identical(attr(description, "group_name"), "cluster")
  sizes <- unique(description[c("group", "size")])
  expect_equal(sizes$size[order(sizes$group)], tabulate(km$cluster, 4))
  rows <- description[description$variable == "Petal.Width", ]
  rows <- rows[order(rows$group), ]
  means <- unname(c(tapply(X[, 4], km$cluster, mean)))
  expect_equal(rows$mean, means)
  # the prototypes of a standard k-means are the means of its clusters
  expect_equal(rows$mean, unname(km$prototypes[, 4]))
  expect_equal(
    rows$deviation,
    (means - mean(X[, 4])) / sqrt(mean((X[, 4] - mean(X[, 4]))^2))
  )
  # other variables, and the association with the clusters
  species <- describe_units(km, iris["Species"])
  expect_identical(sort(unique(species$level)), levels(iris$Species))
  association <- withr::with_seed(2, som_association(
    km, data.frame(length = iris$Sepal.Length, species = iris$Species),
    n_perm = 19
  ))
  between <- sum(tabulate(km$cluster, 4) * (
    tapply(iris$Sepal.Length, km$cluster, mean) - mean(iris$Sepal.Length)
  )^2)
  expect_equal(
    association$association[association$variable == "length"],
    between / sum((iris$Sepal.Length - mean(iris$Sepal.Length))^2)
  )
  # the groups of clusters
  grouped <- describe_units(km, clusters = c(1, 1, 2, 2))
  expect_identical(attr(grouped, "group_name"), "group")
  expect_equal(
    unique(grouped[c("group", "size")])$size,
    c(sum(km$cluster <= 2), sum(km$cluster > 2))
  )
  expect_error(describe_units(km, clusters = 1:3))
  expect_error(describe_units(unclass(km)), "fitted map")
})

test_that("the importance of the variables of a k-means is measured (#224)", {
  X <- scale(as.matrix(iris[1:4]))
  noisy <- cbind(X, noise = withr::with_seed(3, stats::rnorm(150)))
  # the noise is given a small weight: it does not decide the clusters
  noisy[, "noise"] <- noisy[, "noise"] / 10
  km <- withr::with_seed(1, fit(kmeans_model(3), noisy))
  importance <- withr::with_seed(4, variable_importance(km, n_perm = 5))
  expect_setequal(importance$variable, colnames(noisy))
  expect_true(all(importance$changed >= 0 & importance$changed <= 1))
  expect_identical(importance$variable[which.min(importance$changed)], "noise")
  # one permutation, computed naively
  first <- withr::with_seed(4, {
    permuted <- noisy
    permuted[, 1] <- permuted[sample.int(150), 1]
    mean(predict(km, permuted)$.cluster != km$cluster)
  })
  single <- withr::with_seed(4, variable_importance(km, n_perm = 1))
  expect_equal(single$changed[single$variable == colnames(noisy)[1]], first)
  kernel <- withr::with_seed(1, fit(
    kmeans_model(3), as_kernel_matrix(tcrossprod(X))
  ))
  expect_error(variable_importance(kernel), class = "yasomi_error_unsupported")
})

test_that("the prototypes of a k-means are compared and grouped (#224)", {
  X <- scale(as.matrix(iris[1:4]))
  km <- withr::with_seed(1, fit(kmeans_model(5), X))
  distances <- prototype_distances(km)
  expect_equal(c(distances), c(dist(km$prototypes)))
  for (data in list(dist(X), as_kernel_matrix(tcrossprod(X)))) {
    other <- withr::with_seed(1, fit(kmeans_model(5), data))
    expect_identical(other$cluster, km$cluster)
    expect_equal(c(prototype_distances(other)), c(distances))
  }
  clusters <- super_cluster(km, k = 2)
  expect_identical(
    unname(clusters$cluster),
    unname(stats::cutree(stats::hclust(dist(km$prototypes), "ward.D2"), 2))
  )
  # fewer groups explain less
  expect_lt(summary(clusters)$r_squared, summary(km)$r_squared)
  expect_equal(summary(clusters)$r_squared_units, summary(km)$r_squared)
  expect_identical(
    predict(clusters, X)$.super_cluster,
    unname(clusters$cluster[km$cluster])
  )
  expect_error(
    super_cluster(km, k = 2, contiguous = TRUE),
    class = "yasomi_error_unsupported"
  )
  expect_snapshot(super_cluster(km, k = 2, contiguous = TRUE), error = TRUE)
})

test_that("a k-means imputes the missing values (#224)", {
  X <- as.matrix(iris[1:4])
  missing <- cbind(c(3, 60, 120), c(2, 4, 1))
  Y <- X
  Y[missing] <- NA
  model <- kmeans_model(3,
    init = X[c(1, 51, 101), ], scaling = "unit_variance"
  )
  km <- fit(model, Y)
  imputed <- som_impute(km)
  expect_false(anyNA(imputed))
  expect_equal(as.matrix(imputed)[!is.na(Y)], Y[!is.na(Y)])
  prototypes <- as.matrix(tidy(km)[colnames(X)])
  expect_equal(
    as.matrix(imputed)[missing],
    prototypes[cbind(km$cluster[missing[, 1]], missing[, 2])]
  )
  # new data
  new_data <- X[c(10, 80), ]
  new_data[1, 3] <- NA
  filled <- som_impute(km, new_data)
  expect_equal(
    filled[1, 3], prototypes[predict(km, new_data)$.cluster[1], 3],
    ignore_attr = TRUE
  )
})

test_that("a graph is projected onto the clusters of a k-means (#224)", {
  X <- scale(as.matrix(iris[1:4]))
  km <- withr::with_seed(1, fit(kmeans_model(3), X))
  edges <- cbind(1:149, 2:150)
  projected <- project_graph(km, edges)
  expect_equal(projected$vertices$size, tabulate(km$cluster, 3))
  within <- km$cluster[edges[, 1]] == km$cluster[edges[, 2]]
  expect_equal(sum(projected$vertices$internal), sum(within))
  expect_equal(sum(projected$edges$weight), sum(!within))
})

test_that("summary() measures the separation of the clusters (#224)", {
  X <- scale(as.matrix(iris[1:4]))
  weights <- rep(c(1, 2, 0, 0.5), length.out = 150)
  model <- kmeans_model(3, init = X[c(1, 51, 101), ])
  km <- fit(model, X, weights = weights)
  described <- summary(km)
  expect_s3_class(described, "summary_kmeans_fit")
  positive <- weights > 0
  squared <- rowSums((X - km$prototypes[km$cluster, ])^2)
  expect_equal(described$clusters, data.frame(
    cluster = 1:3,
    observations = tabulate(km$cluster[positive], 3),
    weight = c(tapply(weights, km$cluster, sum)),
    dispersion = c(tapply(weights * squared, km$cluster, sum)) /
      c(tapply(weights, km$cluster, sum))
  ), ignore_attr = TRUE)
  centre <- colSums(weights * X) / sum(weights)
  total <- sum(weights * rowSums(sweep(X, 2, centre)^2))
  means <- rowsum(weights * X, km$cluster) / c(rowsum(weights, km$cluster))
  within <- sum(weights * rowSums((X - means[km$cluster, ])^2))
  expect_equal(described$r_squared, 1 - within / total)
  n <- sum(positive)
  expect_equal(
    described$pseudo_f, ((total - within) / 2) / (within / (n - 3))
  )
  expect_identical(described$anova$variable, colnames(X))
  expect_equal(described$quantisation_error, quantisation_error(km))
  expect_identical(described$iterations, glance(km)$iterations)
  expect_true(described$stable)
  expect_identical(described$starts, 1L)
  # dissimilarities give the same sums of squares, without the variables
  relational <- fit(
    update(model, init = selection_matrix(c(1, 51, 101), 150)), dist(X),
    weights = weights
  )
  expect_identical(relational$cluster, km$cluster)
  expect_equal(summary(relational)$r_squared, described$r_squared)
  expect_null(summary(relational)$anova)
  expect_snapshot({
    described
    summary(relational)
  })
  # an empty cluster has no dispersion
  far <- fit(kmeans_model(2, init = rbind(X[1, ], 100)), X)
  expect_identical(is.na(summary(far)$clusters$dispersion), c(FALSE, TRUE))
  expect_error(
    summary(fit(model, X, keep_data = FALSE)),
    class = "yasomi_error_missing_data"
  )
  expect_error(summary(km, 1), class = "rlib_error_dots_nonempty")
  # a clustering stopped early
  short <- suppressWarnings(fit(
    update(model, algorithm = som_batch(max_iter = 1)), X
  ))
  expect_match(format(summary(short)), "(not stable)",
    all = FALSE, fixed = TRUE
  )
  # several starts
  several <- withr::with_seed(1, fit(kmeans_model(3, n_init = 4), X))
  expect_match(format(summary(several)), "best of 4 starts", all = FALSE)
})
