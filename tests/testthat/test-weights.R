# Integer data weights must give the same results as replicating the data
# points.

for (mode in c("continuous", "stepwise")) {
  test_that(paste("weights in fit() act as replications:", mode), {
    withr::local_seed(10)
    d <- equivalence_data()
    rows <- sample(nrow(d$X), d$grid$size)
    model <- equivalence_model(d, mode, d$X[rows, ])
    som <- fit(model, d$X, weights = d$weights)
    som_rep <- fit(model, replicate_rows(d$X, d$weights))
    expect_equal(quantisation_error(som), quantisation_error(som_rep))
    expect_equal(kaski_lagus_error(som), kaski_lagus_error(som_rep))
    expect_equal(som$trace$error, som_rep$trace$error)
    expect_equal(som$unit[rep(seq_along(d$weights), d$weights)], som_rep$unit)
    expect_equal(som$prototypes, som_rep$prototypes)
  })
}

test_that("weights in the k-means act as replications", {
  withr::local_seed(11)
  d <- equivalence_data()
  ncenters <- 4
  rows <- sample(nrow(d$X), ncenters)
  model <- kmeans_model(ncenters, init = d$X[rows, ])
  km <- fit(model, d$X, weights = d$weights)
  km_rep <- fit(model, replicate_rows(d$X, d$weights))
  expect_equal(km$prototypes, km_rep$prototypes)
  expect_equal(km$trace$error, km_rep$trace$error)
  expect_equal(quantisation_error(km), quantisation_error(km_rep))
  expect_identical(km$cluster[rep(seq_along(d$weights), d$weights)], km_rep$cluster)
})

# The weights in the PCA initialisations and in the quality measures (#13).

test_that("som_init_pca() uses the weights as replications (#13)", {
  withr::local_seed(12)
  d <- equivalence_data()
  expect_equal(
    initial_prototypes(som_init_pca(), d$X, d$grid, d$weights),
    initial_prototypes(som_init_pca(), replicate_rows(d$X, d$weights), d$grid)
  )
  # unit weights give the unweighted initialisation, and only the
  # proportions of the weights matter
  expect_equal(
    initial_prototypes(som_init_pca(), d$X, d$grid, rep(1, nrow(d$X))),
    initial_prototypes(som_init_pca(), d$X, d$grid)
  )
  expect_equal(
    initial_prototypes(som_init_pca(), d$D, d$grid, 3 * d$weights),
    initial_prototypes(som_init_pca(), d$D, d$grid, d$weights)
  )
})

test_that("the PCA initialisations agree on the three data types with weights (#13)", {
  withr::local_seed(13)
  d <- equivalence_data()
  numeric_init <- initial_prototypes(som_init_pca(), d$X, d$grid, d$weights)
  p <- d$weights / sum(d$weights)
  center <- colSums(d$X * p)
  axes <- eigen(crossprod(sweep(d$X, 2, center) * sqrt(p)))$vectors
  for (data in list(d$D, d$K)) {
    coefs <- initial_prototypes(som_init_pca(), data, d$grid, d$weights)
    expect_equal(rowSums(coefs), rep(1, d$grid$size))
    expect_same_grid(coefs %*% d$X, numeric_init, center, axes)
  }
})

test_that("the principal axes do not depend on the linear algebra library", {
  X <- as.matrix(iris[1:40, 1:4])
  weights <- c(0, rep(1:3, length.out = 39))
  for (w in list(NULL, weights)) {
    pca <- weighted_pca(X, w)
    centred <- sweep(X, 2, pca$center)
    kept <- if (is.null(w)) seq_len(nrow(X)) else which(w > 0)
    scores <- centred[kept, ] %*% pca$rotation
    # the largest absolute score along each axis is positive
    for (axis in 1:4) {
      expect_gt(scores[which.max(abs(scores[, axis])), axis], 0)
    }
    # whatever the signs returned by eigen()
    flipped <- sweep(pca$rotation, 2, c(-1, 1, -1, 1), "*")
    expect_equal(
      orient_axes(flipped, centred[kept, ] %*% flipped), pca$rotation
    )
    # the axes of the Gram matrix are the same
    gram <- gram_pca(tcrossprod(centred), w)
    expect_equal(
      unname(crossprod(centred, gram$axes[, 1:4])), pca$rotation
    )
  }
  # an axis whose scores are equal up to rounding errors in absolute value
  # is oriented by the first of them
  tied <- cbind(c(1, -1 + 1e-12, 0.5))
  expect_equal(orient_axes(tied, tied), tied)
  expect_equal(orient_axes(-tied, -tied), tied)
})

test_that("the quality measures of new data accept weights (#13)", {
  withr::local_seed(14)
  d <- equivalence_data()
  som <- fit(som_model(d$grid), d$X)
  expect_equal(
    quantisation_error(som, d$X, weights = d$weights),
    quantisation_error(som, replicate_rows(d$X, d$weights))
  )
  expect_equal(
    kaski_lagus_error(som, d$X, weights = d$weights),
    kaski_lagus_error(som, replicate_rows(d$X, d$weights))
  )
  rsom <- fit(som_model(d$grid), d$D)
  D <- as.matrix(d$D)
  expect_equal(
    quantisation_error(rsom, D, weights = d$weights),
    quantisation_error(rsom, D[, rep(seq_along(d$weights), d$weights)])
  )
  expect_snapshot(kaski_lagus_error(som, d$X, weights = 1:3), error = TRUE)
  km <- fit(kmeans_model(3), d$X)
  expect_equal(
    quantisation_error(km, weights = d$weights),
    quantisation_error(km, replicate_rows(d$X, d$weights))
  )
})

test_that("weights without new data replace those of the training data", {
  withr::local_seed(16)
  d <- equivalence_data()
  weights <- d$weights
  weights[1:5] <- 0
  maps <- list(
    numeric = fit(som_model(d$grid), d$X),
    relational = fit(som_model(d$grid), d$D),
    kernel = fit(som_model(d$grid), as_kernel_matrix(tcrossprod(d$X)))
  )
  for (map in maps) {
    ## the weights of the training data by default
    expect_equal(quantisation_error(map, weights = rep(1, nrow(d$X))), quantisation_error(map))
    for (measure in list(kaski_lagus_error, topographic_error, som_energy)) {
      expect_equal(measure(map, weights = rep(1, nrow(d$X))), measure(map))
    }
    expect_equal(
      connectivity(map, weights = rep(1, nrow(d$X))),
      connectivity(map)
    )
  }
  ## the same measures as on the training data given as new data
  numeric <- maps$numeric
  for (measure in list(
    quantisation_error, kaski_lagus_error, topographic_error, som_energy
  )) {
    expect_equal(
      measure(numeric, weights = weights),
      measure(numeric, d$X, weights = weights)
    )
  }
  expect_equal(
    topographic_function(numeric, weights = weights),
    topographic_function(numeric, d$X, weights = weights)
  )
  relational <- maps$relational
  expect_equal(
    quantisation_error(relational, weights = weights),
    quantisation_error(relational, as.matrix(d$D), weights = weights)
  )
  expect_snapshot(quantisation_error(numeric, weights = 1:3), error = TRUE)
  no_data <- fit(som_model(d$grid), d$X, keep_data = FALSE)
  expect_snapshot(quantisation_error(no_data, weights = weights), error = TRUE)
})

test_that("colour_code() accepts weights (#13)", {
  withr::local_seed(15)
  d <- equivalence_data()
  expect_equal(
    colour_code(d$X, 5, weights = d$weights)[rep(seq_along(d$weights), d$weights)],
    colour_code(replicate_rows(d$X, d$weights), 5)
  )
})
