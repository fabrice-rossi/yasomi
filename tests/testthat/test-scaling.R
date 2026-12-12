test_that("data_scaling() estimates weighted centres and scales (#19)", {
  X <- as.matrix(iris[1:4])
  unweighted <- data_scaling(X, NULL, "unit_variance")
  expect_equal(unweighted$centre, attr(scale(X), "scaled:center"))
  expect_equal(unweighted$scale, attr(scale(X), "scaled:scale"))
  expect_equal(apply_scaling(X, unweighted), scale(X), ignore_attr = TRUE)
  # integer weights replicate observations, up to the correction
  weights <- rep(1:3, 50)
  weighted <- data_scaling(X, weights, "unit_variance")
  replicated <- X[rep(seq_len(nrow(X)), weights), ]
  expect_equal(weighted$centre, colMeans(replicated))
  moments <- stats::cov.wt(X, weights / sum(weights))
  expect_equal(weighted$scale, sqrt(diag(moments$cov)))
  # zero weights remove observations
  kept <- rep(c(TRUE, FALSE), 75)
  expect_equal(
    data_scaling(X, as.numeric(kept), "unit_variance"),
    data_scaling(X[kept, ], NULL, "unit_variance")
  )
  centred <- data_scaling(X, NULL, "centre")
  expect_equal(unname(centred$scale), rep(1, 4))
  expect_null(data_scaling(X, NULL, "none"))
  expect_identical(apply_scaling(X, NULL), X)
})

test_that("data_scaling() handles constant variables and missing values", {
  X <- cbind(a = c(1, 2, 3, NA), b = c(2, 2, 2, 2), c = c(NA, 1, 1, 4))
  scaling <- data_scaling(X, NULL, "unit_variance")
  expect_equal(scaling$centre, c(a = 2, b = 2, c = 2))
  expect_equal(scaling$scale, c(a = 1, b = 1, c = sqrt(3)))
  expect_equal(
    data_scaling(X[2, , drop = FALSE], NULL, "unit_variance")$scale,
    c(a = 1, b = 1, c = 1)
  )
})

test_that("a scaled map is the map of the scaled data (#19)", {
  X <- as.matrix(iris[1:4])
  model <- som_model(som_grid(5, 4), scaling = "unit_variance")
  map <- fit(model, X)
  reference <- fit(update(model, scaling = "none"), scale(X))
  expect_equal(map$prototypes, reference$prototypes, ignore_attr = TRUE)
  expect_identical(map$unit, reference$unit)
  expect_equal(map$data, scale(X), ignore_attr = TRUE)
  expect_equal(map$scaling$scale, attr(scale(X), "scaled:scale"))
  # new data are scaled as the training data
  new_data <- X[c(1, 51, 101), ] + 0.1
  expect_equal(
    predict(map, new_data),
    predict(reference, scale(new_data,
      center = attr(scale(X), "scaled:center"),
      scale = attr(scale(X), "scaled:scale")
    ))
  )
  expect_equal(
    quantisation_error(map, new_data = X),
    quantisation_error(map)
  )
  # the measures on the kept data, which are already scaled
  for (measure in list(kaski_lagus_error, topographic_error, som_energy)) {
    expect_equal(measure(map), measure(reference))
    expect_equal(measure(map, new_data = X), measure(map))
  }
  # weighted scaling
  weights <- rep(1:3, 50)
  weighted <- fit(model, X, weights = weights)
  expect_equal(
    weighted$scaling,
    data_scaling(X, weights, "unit_variance")
  )
  # the online algorithm scales the data too
  online <- update(model, algorithm = som_online(iterations = 500))
  withr::local_seed(3)
  first <- fit(online, X)
  withr::local_seed(3)
  second <- fit(update(online, scaling = "none"), scale(X))
  expect_equal(first$prototypes, second$prototypes, ignore_attr = TRUE)
  expect_null(reference$scaling)
})

test_that("only vector data can be scaled", {
  model <- som_model(som_grid(3, 2), scaling = "centre")
  expect_snapshot(fit(model, eurodist), error = TRUE)
  expect_snapshot(
    som_reliability(model, as_kernel_matrix(eurodist), n_boot = 2),
    error = TRUE
  )
  expect_snapshot(model)
  expect_snapshot(som_model(som_grid(3, 2), scaling = "unit_variance"))
  expect_snapshot(som_model(som_grid(3, 2), scaling = "unknown"),
    error = TRUE
  )
})
