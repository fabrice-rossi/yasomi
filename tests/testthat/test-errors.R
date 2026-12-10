test_that("som_model() and som_batch() check their arguments", {
  grid <- reference_grids()$hex
  expect_snapshot(error = TRUE, {
    som_model(list(size = 12))
    som_model(grid, max_radius = 0)
    som_model(grid, min_radius = 3, max_radius = 2)
    som_model(grid, min_radius = -1)
    som_model(grid, steps = 2.5)
    som_model(grid, normalised = NA)
    som_model(grid, neighbourhood = "zeroone")
    som_model(grid, algorithm = "batch")
    som_model(grid, init = "pca")
    som_model(grid, init = matrix(0, 5, 4))
    som_batch(max_iter = 0)
    som_batch(cut = -1)
    som_init_random("cluster")
    som_init_given(list())
    som_init_given(matrix(NA_real_, 12, 4))
  })
})

test_that("update() changes only arguments of som_model()", {
  model <- som_model(reference_grids()$hex)
  expect_snapshot(error = TRUE, {
    update(model, kernel = "linear")
    update(model, "linear")
  })
})

test_that("fit() checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  expect_snapshot(error = TRUE, {
    fit(model, data$train, weights = 1:3)
    fit(model, data$train, weights = -data$weights)
    fit(model, data$train, weights = 0 * data$weights)
    fit(model, data$train, weights = letters)
    fit(model, data$train, verbose = "yes")
    fit(model, data$train, keep_data = 1)
    fit(model, data$train, 2)
    fit(update(model, init = data$train[1:12, 1:2]), data$train)
    fit(model, letters)
    fit(model, datasets::iris)
    fit(model, rbind(data$train, NA))
  })
  expect_error(fit(model, datasets::iris), class = "yasomi_error_unsupported")
})

test_that("the relational and kernel SOMs reject Heskes' rule", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, assignment = "heskes")
  expect_snapshot(error = TRUE, {
    fit(model, reference_typed_data("relational", data))
    fit(model, reference_typed_data("kernel", data))
  })
  expect_error(
    fit(model, reference_typed_data("kernel", data)),
    class = "yasomi_error_unsupported"
  )
})

test_that("fit() checks the given prototypes of relational and kernel SOMs", {
  data <- reference_data()
  grid <- reference_grids()$hex
  n <- nrow(data$train)
  numeric_map <- fit(som_model(grid), data$train)
  expect_snapshot(error = TRUE, {
    fit(
      som_model(grid, init = selection_matrix(1:12, n - 1)),
      reference_typed_data("relational", data)
    )
    fit(
      som_model(grid, init = numeric_map),
      reference_typed_data("kernel", data)
    )
  })
  expect_error(
    fit(
      som_model(grid, init = numeric_map),
      reference_typed_data("kernel", data)
    ),
    class = "yasomi_error_unsupported"
  )
})

test_that("batchkmeans() checks its arguments", {
  data <- reference_data()
  expect_snapshot(error = TRUE, {
    batchkmeans(data$train, 0)
    batchkmeans(data$train, 3, max.iter = -1)
    batchkmeans(data$train, 3, prototypes = data$train[1:2, ])
    batchkmeans(data$train, 3, weights = 1)
    batchkmeans(data$train, 3, verbose = NULL)
  })
})

test_that("the quality measures report missing data and norms", {
  data <- reference_data()
  nfit <- fit(som_model(reference_grids()$hex), data$train, keep_data = FALSE)
  kfit <- fit_reference_map("kernel")
  km <- batchkmeans(data$train, 3, prototypes = data$train[1:3, ])
  expect_snapshot(error = TRUE, {
    error.kaskilagus(nfit)
    error.quantisation(kfit, tcrossprod(data$train, data$test))
    error.quantisation(nfit, data$test[, 1:2])
    error.quantisation(km, data$test)
    plot(nfit, mode = "data")
  })
  expect_error(error.kaskilagus(nfit), class = "yasomi_error_missing_data")
})

test_that("negative squared dissimilarities give a warning", {
  # non Euclidean dissimilarities
  d <- as.dist(matrix(c(
    0, 1, 1, 3,
    1, 0, 1, 1,
    1, 1, 0, 1,
    3, 1, 1, 0
  ), 4))
  expect_snapshot(relational.keeppositive(c(-1, 0, 2)))
  expect_warning(
    relational.keeppositive(c(-1, 0, 2)),
    class = "yasomi_warning_negative"
  )
  expect_silent(relational.keeppositive(c(-1, 0, 2), with.warning = FALSE))
  K <- as.kernelmatrix(d)
  expect_snapshot(init <- initial_prototypes(som_init_pca(), K, som_grid(2, 2)))
  expect_warning(
    initial_prototypes(som_init_pca(), K, som_grid(2, 2)),
    class = "yasomi_warning_negative"
  )
  expect_snapshot(error = TRUE, abort_negative_distance(-0.5, 1, 2))
})
