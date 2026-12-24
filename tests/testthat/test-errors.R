test_that("som_model() and som_batch() check their arguments", {
  grid <- reference_grids()$hex
  expect_snapshot(error = TRUE, {
    som_model(list(size = 12))
    som_model(grid, max_radius = 0)
    som_model(grid, min_radius = 3, max_radius = 2)
    som_model(grid, min_radius = 3, max_radius = 3.5)
    update(som_model(grid), max_radius = 3.01, min_radius = 3)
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

test_that("the power schedule needs min_radius <= max_radius - 1 (#51)", {
  grid <- reference_grids()$hex
  expect_error(som_model(grid, min_radius = 3, max_radius = 3.5), "at most")
  # the radii are then constant, which is valid
  constant <- som_model(grid, min_radius = 3, max_radius = 4, steps = 5)
  expect_equal(constant$radii, rep(3, 5))
  # the linear schedule starts at max_radius
  linear <- som_model(grid,
    min_radius = 3, max_radius = 3.5, steps = 2, decrease = "linear"
  )
  expect_equal(linear$radii, c(3.5, 3))
  expect_no_error(fit(linear, reference_data()$train))
})

test_that("Letrémy's schedule checks its radii (#76)", {
  grid <- reference_grids()$hex
  expect_snapshot(error = TRUE, {
    som_model(grid, decrease = "letremy", min_radius = 1)
    som_model(grid, decrease = "letremy", max_radius = 0.5)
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
    fit(model, data$train, NULL, 2)
    fit(update(model, init = data$train[1:12, 1:2]), data$train)
    fit(model, letters)
    fit(model, data.frame(x = 1:3, day = as.Date("2026-12-20") + 1:3))
    fit(model, rbind(data$train, NA))
  })
  expect_error(
    fit(model, data.frame(x = 1:3, day = as.Date("2026-12-20") + 1:3)),
    class = "yasomi_error_unsupported"
  )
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

test_that("kmeans_model() and its fit() check their arguments", {
  data <- reference_data()
  model <- kmeans_model(3)
  expect_snapshot(error = TRUE, {
    kmeans_model(0)
    kmeans_model(3, n_init = 0)
    kmeans_model(3, algorithm = "batch")
    kmeans_model(3, algorithm = som_online())
    kmeans_model(3, algorithm = som_median())
    kmeans_model(3, algorithm = som_batch(adaptive = som_adaptive(
      sparse = TRUE
    )))
    kmeans_model(3, algorithm = som_batch(cut = 0.1))
    kmeans_model(3, init = data$train[1:2, ])
    kmeans_model(3, init = som_init_pca())
    kmeans_model(3, init = "random")
    fit(kmeans_model(3, init = data$train[1:3, 1:2]), data$train)
    fit(
      kmeans_model(3, init = data$train[1:3, ]),
      reference_typed_data("kernel", data)
    )
    fit(model, data$train, weights = 1)
    fit(model, data$train, verbose = NULL)
    fit(model, data$train, 3)
    fit(update(model, scaling = "centre"), stats::dist(data$train))
    fit.kmeans_model(som_model(reference_grids()$hex), data$train)
  })
  expect_error(kmeans_model(3, init = som_init_pca()),
    class = "yasomi_error_unsupported"
  )
  for (algorithm in list(som_online(), som_median(), som_batch(cut = 1))) {
    expect_error(kmeans_model(3, algorithm = algorithm),
      class = "yasomi_error_unsupported"
    )
  }
})

test_that("predict() and prototype_distances() check their arguments", {
  data <- reference_data()
  nfit <- fit_reference_map("numeric")
  rfit <- fit_reference_map("relational")
  kfit <- fit_reference_map("kernel")
  expect_snapshot(error = TRUE, {
    predict(nfit, data$test[, 1:2])
    predict(nfit, stats::dist(data$test))
    predict(rfit, stats::dist(data$train))
    predict(rfit, as.matrix(stats::dist(data$test)))
    predict(kfit, tcrossprod(data$train, data$test))
    predict(kfit, tcrossprod(data$train, data$test), 1:3)
    prototype_distances(unclass(nfit))
    u_matrix(unclass(nfit))
  })
})

test_that("the quality measures report missing data and norms", {
  data <- reference_data()
  nfit <- fit(som_model(reference_grids()$hex), data$train, keep_data = FALSE)
  kfit <- fit_reference_map("kernel")
  km <- fit(kmeans_model(3, init = data$train[1:3, ]), data$train)
  expect_snapshot(error = TRUE, {
    kaski_lagus_error(nfit)
    quantisation_error(kfit, tcrossprod(data$train, data$test))
    quantisation_error(nfit, data$test[, 1:2])
    quantisation_error(km, data$test[, 1:2])
  })
  expect_error(kaski_lagus_error(nfit), class = "yasomi_error_missing_data")
})

test_that("negative squared dissimilarities give a warning", {
  # non Euclidean dissimilarities
  d <- as.dist(matrix(c(
    0, 1, 1, 3,
    1, 0, 1, 1,
    1, 1, 0, 1,
    3, 1, 1, 0
  ), 4))
  expect_snapshot(relational_keep_positive(c(-1, 0, 2)))
  expect_warning(
    relational_keep_positive(c(-1, 0, 2)),
    class = "yasomi_warning_negative"
  )
  expect_silent(relational_keep_positive(c(-1, 0, 2), with.warning = FALSE))
  K <- as_kernel_matrix(d)
  expect_snapshot(init <- initial_prototypes(som_init_pca(), K, som_grid(2, 2)))
  expect_warning(
    initial_prototypes(som_init_pca(), K, som_grid(2, 2)),
    class = "yasomi_warning_negative"
  )
})

test_that("the training of a relational map warns once about negative values", {
  # road distances are not Euclidean: the relational formula gives negative
  # squared dissimilarities at most epochs
  grid <- som_grid(4, 3, topology = "hexagonal")
  for (annealing in c("continuous", "stepwise")) {
    model <- som_model(grid, algorithm = som_batch(annealing))
    warnings <- list()
    map <- withCallingHandlers(fit(model, eurodist), warning = function(cnd) {
      warnings[[length(warnings) + 1]] <<- cnd
      invokeRestart("muffleWarning")
    })
    expect_length(warnings, 1)
    expect_s3_class(warnings[[1]], "yasomi_warning_negative")
    expect_lt(warnings[[1]]$value, -sqrt(.Machine$double.eps))
    expect_match(conditionMessage(warnings[[1]]), "during the training")
    expect_equal(rlang::call_name(conditionCall(warnings[[1]])), "fit")
  }
  # the value is the smallest of those met during the training
  values <- double()
  withCallingHandlers(
    with_negative_summary(
      for (v in c(-1, -3, -2)) relational_keep_positive(v),
      call = NULL
    ),
    yasomi_warning_negative = function(cnd) {
      values[length(values) + 1] <<- cnd$value
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(values, -3)
  expect_silent(with_negative_summary(relational_keep_positive(1), call = NULL))
})

test_that("the k-means needs prototypes fitted to the same type of data", {
  data <- reference_data()
  relational_map <- fit(
    som_model(reference_grids()$hex), stats::dist(data$train)
  )
  model <- kmeans_model(12, init = relational_map)
  expect_snapshot(error = TRUE, fit(model, data$train))
  expect_error(fit(model, data$train), class = "yasomi_error_unsupported")
})

test_that("kernel matrices must be numeric", {
  expect_snapshot(error = TRUE, {
    as_kernel_matrix(matrix("a", 2, 2))
  })
  # a zero centred kernel matrix puts every prototype at the centre (#42)
  init <- initial_prototypes(
    som_init_pca(), as_kernel_matrix(matrix(1, 6, 6)), som_grid(3, 2)
  )
  expect_equal(init, matrix(1 / 6, 6, 6))
})

test_that("the compiled training loop needs a radius", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_error(
    cpp_batch_som(
      reference_prototypes("numeric", grid, data), data$train,
      rep(1, nrow(data$train)), 0L, grid$dist, numeric(0), 1L, 0L, FALSE, 0,
      FALSE, FALSE
    ),
    "no radius"
  )
})

test_that("the compiled entry points check the shapes of their arguments", {
  X <- matrix(as.double(1:12), 6, 2)
  grid <- som_grid(2, 1)
  prototypes <- X[1:2, ]
  weights <- rep(1, 6)
  batch <- function(prototypes = X[1:2, ], data = X, weights = rep(1, 6),
                    grid_dist = grid$dist) {
    cpp_batch_som(
      prototypes, data, weights, 0L, grid_dist, 1, 1L, 0L, FALSE, 0,
      TRUE, FALSE
    )
  }
  expect_error(batch(prototypes = matrix(0, 2, 1)), "numbers of columns")
  expect_error(batch(grid_dist = matrix(0, 3, 3)), "grid distances")
  expect_error(batch(weights = 1), "one weight per observation")
  expect_error(cpp_bmu(matrix(0, 2, 1), X, weights), "numbers of columns")
  expect_error(cpp_bmu(prototypes, X, 1), "one weight per observation")
  expect_error(
    cpp_bmu_heskes(matrix(0, 2, 1), diag(2), X, weights),
    "numbers of columns"
  )
  expect_error(
    cpp_bmu_heskes(prototypes, diag(3), X, weights), "influences"
  )
  expect_error(
    cpp_bmu_heskes(prototypes, diag(2), X, 1), "one weight per observation"
  )
  expect_error(cpp_second_bmu(matrix(0, 2, 1), X), "numbers of columns")
  expect_error(
    cpp_online_som(
      matrix(0, 2, 1), X, 0L, 0.1, 0L, grid$dist, 1, 0L,
      FALSE, 0
    ),
    "numbers of columns"
  )
  expect_error(
    cpp_online_som(prototypes, X, 0L, 0.1, 0L, diag(3), 1, 0L, FALSE, 0),
    "grid distances"
  )
  squared <- as.matrix(stats::dist(X))^2
  coefficients <- diag(6)[, 1:2]
  products <- squared %*% coefficients
  norms <- colSums(coefficients * products)
  online <- function(m_alpha = products, q = norms, m = squared,
                     diag = double(6), grid_dist = grid$dist) {
    cpp_online_relational(
      coefficients, m_alpha, q, m, diag, 1, -0.5, 0L, 0.1, grid_dist, 1,
      0L, 0
    )
  }
  expect_equal(dim(online()$coefficients), c(6L, 2L))
  expect_error(online(m_alpha = products[, 1, drop = FALSE]), "products")
  expect_error(online(q = 1), "products")
  expect_error(online(m = squared[1:5, 1:5]), "data matrix")
  expect_error(online(diag = 0), "data matrix")
  expect_error(online(grid_dist = diag(3)), "grid distances")
  expect_error(
    cpp_partial_sums(rep(1L, 6), 2L, squared[1:5, 1:5], numeric()),
    "do not match the clusters"
  )
  expect_error(
    cpp_partial_sums(rep(1L, 6), 2L, squared, 1),
    "one weight per observation"
  )
  expect_error(
    cpp_partial_sums(c(rep(1L, 5), 0L), 2L, squared, numeric()),
    "out of range"
  )
})
