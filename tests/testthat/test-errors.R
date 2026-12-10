test_that("batchsom() checks its arguments", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_snapshot(error = TRUE, {
    batchsom(data$train, list(size = 12))
    batchsom(data$train, grid, weights = 1:3)
    batchsom(data$train, grid, weights = -data$weights)
    batchsom(data$train, grid, weights = 0 * data$weights)
    batchsom(data$train, grid, weights = letters)
    batchsom(data$train, grid, max.radius = 0)
    batchsom(data$train, grid, prototypes = data$train[1:12, 1:2])
    batchsom(data$train, grid, prototypes = data$train[1:5, ])
    batchsom(data$train, grid, min.radius = 3, max.radius = 2)
    batchsom(data$train, grid, min.radius = -1)
    batchsom(data$train, grid, steps = 2.5)
    batchsom(data$train, grid, max.iter = 0)
    batchsom(data$train, grid, normalised = NA)
    batchsom(data$train, grid, cut = -1)
    batchsom(data$train, grid, verbose = "yes")
    batchsom(data$train, grid, keepdata = 1)
  })
})

test_that("the relational and kernel SOMs reject Heskes' rule", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_snapshot(error = TRUE, {
    batchsom(reference_typed_data("relational", data), grid,
      assignment = "heskes"
    )
    batchsom(reference_typed_data("kernel", data), grid, assignment = "heskes")
  })
  expect_error(
    batchsom(reference_typed_data("kernel", data), grid, assignment = "heskes"),
    class = "yasomi_error_unsupported"
  )
})

test_that("batchsom() checks the prototypes of relational and kernel SOMs", {
  data <- reference_data()
  grid <- reference_grids()$hex
  n <- nrow(data$train)
  expect_snapshot(error = TRUE, {
    batchsom(reference_typed_data("relational", data), grid,
      prototypes = selection_matrix(1:12, n - 1)
    )
    batchsom(reference_typed_data("kernel", data), grid,
      prototypes = selection_matrix(1:11, n)
    )
  })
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
  nfit <- batchsom(data$train, reference_grids()$hex, keepdata = FALSE)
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
  expect_snapshot(init <- sominit.pca(K, som_grid(2, 2)))
  expect_warning(sominit.pca(K, som_grid(2, 2)), class = "yasomi_warning_negative")
  expect_snapshot(error = TRUE, abort_negative_distance(-0.5, 1, 2))
})
