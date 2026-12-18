predict_training <- function(fit, type, ...) {
  data <- reference_data()
  switch(type,
    numeric = predict(fit, data$train, ...),
    relational = predict(fit, as.matrix(stats::dist(data$train)), ...),
    kernel = predict(fit, tcrossprod(data$train), rowSums(data$train^2), ...)
  )
}

for (type in c("numeric", "relational", "kernel")) {
  test_that(paste("predict() on the training data gives the fitted map:", type), {
    fit <- fit_reference_map(type)
    pred <- predict_training(fit, type)
    expect_s3_class(pred, "data.frame")
    expect_named(pred, c(".unit", ".distance"))
    expect_type(pred$.unit, "integer")
    expect_identical(pred$.unit, fit$unit)
    expect_equal(mean(pred$.distance^2), quantisation_error(fit))
    expect_equal(pred$.distance, augment(fit, reference_data()$train)$.distance)
  })
}

test_that("predict() gives the second best matching units", {
  fits <- lapply(
    c(numeric = "numeric", relational = "relational", kernel = "kernel"),
    fit_reference_map
  )
  preds <- mapply(predict_training, fits, names(fits),
    MoreArgs = list(second_unit = TRUE), SIMPLIFY = FALSE
  )
  expect_named(preds$numeric, c(".unit", ".distance", ".second_unit"))
  expect_type(preds$numeric$.second_unit, "integer")
  expect_true(all(preds$numeric$.unit != preds$numeric$.second_unit))
  expect_equal(preds$relational, preds$numeric)
  expect_equal(preds$kernel, preds$numeric)
})

test_that("the units of a map are the best matching units of its prototypes (#55)", {
  data <- reference_data()
  grid <- reference_grids()$hex
  # with 6 radii, the last continuous epoch of these maps leaves the
  # partition unchanged: the training still ends with an assignment
  for (type in c("numeric", "relational", "kernel")) {
    for (mode in c("continuous", "stepwise")) {
      model <- som_model(grid,
        steps = 6, algorithm = som_batch(mode),
        init = reference_prototypes(type, grid, data)
      )
      map <- fit(model, reference_typed_data(type, data))
      expect_equal(predict_training(map, type)$.unit, map$unit)
      expect_equal(
        quantisation_error(map),
        mean(predict_training(map, type)$.distance^2)
      )
    }
  }
})

test_that("maps with a single unit have no second unit (#54)", {
  data <- reference_data()
  model <- som_model(som_grid(1, 1))
  errors <- c()
  for (type in c("numeric", "relational", "kernel")) {
    map <- fit(model, reference_typed_data(type, data), weights = data$weights)
    pred <- predict_training(map, type, second_unit = TRUE)
    expect_true(all(pred$.unit == 1))
    expect_identical(pred$.second_unit, rep(NA_integer_, nrow(data$train)))
    errors[type] <- quantisation_error(map)
  }
  # the prototype is the weighted mean of the observations
  centred <- sweep(data$train, 2, colSums(data$weights * data$train) /
    sum(data$weights))
  expected <- sum(data$weights * rowSums(centred^2)) / sum(data$weights)
  expect_equal(unname(errors), rep(expected, 3))
})

test_that("predict() selects the variables by name", {
  data <- reference_data()
  train <- data.frame(a = data$train[, 1], b = data$train[, 2])
  fit <- fit(som_model(som_grid(3, 2)), train)
  test <- data.frame(b = data$test[, 2], extra = "x", a = data$test[, 1])
  expect_identical(predict(fit, test), predict(fit, test[c("a", "b")]))
  expect_error(predict(fit, test[c("b", "extra")]),
    class = "yasomi_error_unsupported"
  )
})

test_that("predict() takes the variables in order when names are ambiguous (#112)", {
  data <- reference_data()
  model <- som_model(som_grid(3, 2))
  for (names in list(c("a", ""), c("a", "a"), c("a", NA))) {
    train <- data$train[, 1:2]
    colnames(train) <- names
    map <- fit(model, train)
    expect_identical(predict(map, train)$.unit, map$unit)
    expect_equal(quantisation_error(map, new_data = train), quantisation_error(map))
    frame <- as.data.frame(train, optional = TRUE)
    expect_identical(predict(map, frame)$.unit, map$unit)
  }
  # a variable named by several columns of the new data
  train <- data.frame(a = data$train[, 1], b = data$train[, 2])
  map <- fit(model, train)
  test <- cbind(train, a = 0)
  expect_error(predict(map, test), class = "yasomi_error_dimension")
  expect_identical(predict(map, test[1:2])$.unit, map$unit)
})

test_that("the quantisation error is the last training error", {
  for (type in c("numeric", "relational", "kernel")) {
    fit <- fit_reference_map(type)
    expect_equal(quantisation_error(fit), fit$trace$error[nrow(fit$trace)])
  }
})

test_that("the quality measures of the variants agree on new data", {
  data <- reference_data()
  fits <- lapply(
    c(numeric = "numeric", relational = "relational", kernel = "kernel"),
    fit_reference_map
  )
  new <- lapply(names(fits), reference_newdata)
  names(new) <- names(fits)
  quant <- mapply(function(fit, nd) {
    do.call(quantisation_error, c(list(fit), nd))
  }, fits, new)
  kl <- mapply(function(fit, nd) {
    do.call(kaski_lagus_error, c(list(fit), nd))
  }, fits, new)
  expect_equal(quant[["relational"]], quant[["numeric"]])
  expect_equal(quant[["kernel"]], quant[["numeric"]])
  expect_equal(kl[["relational"]], kl[["numeric"]])
  expect_equal(kl[["kernel"]], kl[["numeric"]])
})

test_that("predict() and the quality measures check their arguments", {
  data <- reference_data()
  fit <- fit_reference_map("relational")
  expect_error(predict(fit, stats::dist(data$train)),
    class = "yasomi_error_unsupported"
  )
  expect_error(predict(fit, as.matrix(stats::dist(data$test))),
    class = "yasomi_error_dimension"
  )
  kfit <- fit_reference_map("kernel")
  expect_error(
    predict(kfit, tcrossprod(data$train, data$test), 1:3),
    class = "yasomi_error_dimension"
  )
  nfit <- fit_reference_map("numeric")
  expect_error(predict(nfit, data$test[, 1:2]), class = "yasomi_error_dimension")
  expect_error(predict(nfit, stats::dist(data$test)),
    class = "yasomi_error_unsupported"
  )
  expect_error(predict(nfit, data$test, 3))
  expect_error(quantisation_error(unclass(nfit)))
  expect_error(quantisation_error(nfit, data$test, 3))
})

test_that("prototype distances agree between the variants", {
  fits <- lapply(
    c(numeric = "numeric", relational = "relational", kernel = "kernel"),
    fit_reference_map
  )
  pd <- lapply(fits, prototype_distances)
  expect_s3_class(pd$numeric, c("som_prototype_dist", "dist"))
  expect_equal(c(pd$numeric), c(stats::dist(fits$numeric$prototypes)))
  full <- lapply(pd, as.matrix)
  expect_equal(full$relational, full$numeric)
  expect_equal(full$kernel, full$numeric)
  # in particular, the diagonal of the kernel distances is zero (#29)
  expect_equal(diag(full$kernel), rep(0, nrow(full$kernel)), ignore_attr = TRUE)
  paths <- lapply(pd, as.matrix, path = TRUE)
  expect_equal(paths$relational, paths$numeric)
  expect_equal(paths$kernel, paths$numeric)
})

test_that("the prototype distances along the grid are shortest path lengths", {
  # a path 1 - 2 - 3 with a shortcut 1 - 3 longer than the path, and an
  # isolated node 4
  paths <- cpp_graph_paths(c(1L, 2L, 1L), c(2L, 3L, 3L), c(1, 2, 5), 4L, 1:4)
  expected <- matrix(c(0, 1, 3, NA, 1, 0, 2, NA, 3, 2, 0, NA, NA, NA, NA, 0), 4)
  expect_identical(paths, expected)
  # from some sources only, an edge of length NaN left out
  expect_identical(
    cpp_graph_paths(c(1L, 2L, 1L), c(2L, 3L, 3L), c(1, 2, NaN), 4L, c(3L, 1L)),
    expected[c(3, 1), ]
  )
  expect_error(
    cpp_graph_paths(1L, 2:3, 1, 3L, 1L), "must have the same length"
  )
  expect_error(cpp_graph_paths(1L, 4L, 1, 3L, 1L), "must be nodes")
  expect_error(cpp_graph_paths(1L, 2L, -1, 3L, 1L), "non-negative")
  expect_error(cpp_graph_paths(1L, 2L, 1, 3L, 0L), "sources must be nodes")
  expect_error(cpp_graph_paths(integer(), integer(), double(), -1L, integer()))
  # Floyd and Warshall's algorithm, naively, on random graphs with edges of
  # length 0, repeated edges and several components
  naive_paths <- function(from, to, lengths, n) {
    d <- matrix(Inf, n, n)
    diag(d) <- 0
    for (e in seq_along(from)) {
      a <- from[e]
      b <- to[e]
      d[a, b] <- d[b, a] <- min(d[a, b], lengths[e])
    }
    for (k in seq_len(n)) {
      d <- pmin(d, outer(d[, k], d[k, ], "+"))
    }
    d[is.infinite(d)] <- NA
    d
  }
  withr::with_seed(3, {
    for (n in c(1, 5, 30)) {
      m <- 2 * n
      from <- sample.int(n, m, replace = TRUE)
      to <- sample.int(n, m, replace = TRUE)
      lengths <- sample(c(0, runif(m - 1)))
      expect_equal(
        cpp_graph_paths(from, to, lengths, as.integer(n), seq_len(n)),
        naive_paths(from, to, lengths, n)
      )
    }
  })

  for (grid in reference_grids()) {
    fit <- fit(som_model(grid), reference_data()$train)
    pd <- prototype_distances(fit)
    direct <- as.matrix(pd)
    for (diagonals in c(FALSE, TRUE)) {
      path <- as.matrix(pd, path = TRUE, diagonals = diagonals)
      expect_false(anyNA(path))
      expect_equal(path, t(path))
      # paths are at least as long as the direct distances (triangle
      # inequality in the data space), and equal to them between neighbours
      expect_true(all(path >= direct - 1e-12))
      neighbours <- abs(grid$dist - 1) < 1e-8
      if (diagonals && grid$topology == "rectangular") {
        # the diagonal units are neighbours too (#114)
        neighbours <- neighbours | abs(grid$dist - sqrt(2)) < 1e-8
      }
      expect_equal(path[neighbours], direct[neighbours])
      # triangle inequality
      n <- nrow(path)
      for (k in seq_len(n)) {
        expect_true(all(path <= outer(path[, k], path[k, ], "+") + 1e-12))
      }
    }
    # the diagonals shorten the paths of a rectangular grid only
    shortened <- any(as.matrix(pd, path = TRUE, diagonals = TRUE) <
      as.matrix(pd, path = TRUE) - 1e-12)
    expect_identical(shortened, grid$topology == "rectangular")
  }
  expect_error(as.matrix(pd, path = NA))
  expect_error(as.matrix(pd, path = TRUE, diagonals = NA))
  expect_error(prototype_distances(unclass(fit)), "must be a fitted map")
  expect_error(prototype_distances(fit, 2))
})
