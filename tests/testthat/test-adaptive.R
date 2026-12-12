# Naive batch SOM with adaptive weights of the variables (continuous
# annealing): assignment with the weighted distances, update of the
# prototypes, then of the weights (de Carvalho et al., 2016)
naive_adaptive <- function(model, X, weights = NULL, groups = NULL) {
  n <- nrow(X)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  prototypes <- unname(model$init$prototypes)
  lambda <- rep(1, ncol(X))
  assign <- function(prototypes, lambda) {
    distances <- t(apply(X, 1, function(x) {
      colSums(lambda * (t(prototypes) - x)^2)
    }))
    unit <- apply(distances, 1, which.min)
    list(
      unit = unit,
      error = sum(weights * distances[cbind(seq_len(n), unit)]) / sum(weights)
    )
  }
  errors <- double(0)
  for (radius in model$radii) {
    a <- assign(prototypes, lambda)
    errors <- c(errors, a$error)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    influence <- h[, a$unit] * rep(weights, each = nrow(h))
    norms <- rowSums(influence)
    keep <- norms > model$algorithm$cut
    prototypes[keep, ] <- ((influence %*% X) / norms)[keep, ]
    dispersion <- vapply(seq_len(ncol(X)), function(j) {
      sum(influence * outer(prototypes[, j], X[, j], "-")^2)
    }, numeric(1))
    if (is.null(groups)) {
      lambda <- prod(dispersion)^(1 / ncol(X)) / dispersion
    } else {
      total <- as.vector(tapply(dispersion, groups, sum))
      lambda <- (prod(total)^(1 / length(total)) / total)[groups]
    }
  }
  final <- assign(prototypes, lambda)
  list(
    prototypes = prototypes, lambda = lambda, unit = final$unit,
    errors = c(errors, final$error)
  )
}

adaptive_data <- function() {
  withr::with_seed(91, {
    X <- cbind(scale(as.matrix(iris[1:4])),
      noise = stats::rnorm(150)
    )
    list(
      X = X, init = X[sample(150, 20), ],
      weights = stats::runif(150, 0.5, 2)
    )
  })
}

test_that("the batch SOM adapts the weights of the variables (#64)", {
  d <- adaptive_data()
  model <- som_model(som_grid(5, 4),
    init = d$init, algorithm = som_batch(adaptive = TRUE)
  )
  for (weights in list(NULL, d$weights)) {
    map <- fit(model, d$X, weights = weights)
    naive <- naive_adaptive(model, d$X, weights)
    expect_equal(map$variable_weights, naive$lambda, ignore_attr = TRUE)
    expect_equal(map$unit, naive$unit)
    expect_equal(map$trace$error, naive$errors)
    root <- sqrt(naive$lambda)
    expect_equal(map$prototypes, sweep(naive$prototypes, 2, root, "*"),
      ignore_attr = TRUE
    )
    expect_equal(prod(map$variable_weights), 1)
    expect_named(map$variable_weights, colnames(d$X))
  }
  # the noise has the lowest weight
  expect_identical(names(which.min(map$variable_weights)), "noise")
})

test_that("groups of variables share their adaptive weights (#64)", {
  d <- adaptive_data()
  groups <- c("sepal", "sepal", "petal", "petal", "noise")
  model <- som_model(som_grid(5, 4),
    init = d$init, algorithm = som_batch(adaptive = groups)
  )
  for (weights in list(NULL, d$weights)) {
    map <- fit(model, d$X, weights = weights)
    naive <- naive_adaptive(model, d$X, weights, as.integer(factor(groups)))
    expect_equal(map$variable_weights, naive$lambda, ignore_attr = TRUE)
    expect_identical(map$unit, naive$unit)
    expect_equal(map$trace$error, naive$errors)
  }
  lambda <- map$variable_weights
  expect_identical(lambda[["Sepal.Length"]], lambda[["Sepal.Width"]])
  expect_equal(prod(unique(lambda)), 1)
  # one group per variable is one weight per variable
  expect_equal(
    fit(update(model, algorithm = som_batch(adaptive = 1:5)), d$X)$unit,
    fit(update(model, algorithm = som_batch(adaptive = TRUE)), d$X)$unit
  )
  expect_snapshot(
    {
      som_batch(adaptive = groups)
      som_batch(adaptive = NA)
    },
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, algorithm = som_batch(adaptive = 1:3)), d$X),
    error = TRUE
  )
  expect_equal(adaptive_weights(c(1, 3, 4), c(1, 1, 1), c(1, 1, 2)), c(1, 1, 1))
})

test_that("a map with adaptive weights uses the weighted distances", {
  d <- adaptive_data()
  model <- som_model(som_grid(5, 4),
    algorithm = som_batch("stepwise", adaptive = TRUE),
    scaling = "unit_variance"
  )
  raw <- as.matrix(iris[1:4])
  map <- fit(model, raw, keep_history = TRUE)
  lambda <- map$variable_weights
  plain <- data_scaling(raw, NULL, "unit_variance")
  expect_equal(map$scaling$scale, plain$scale / sqrt(lambda))
  expect_equal(map$data, sweep(scale(raw), 2, sqrt(lambda), "*"),
    ignore_attr = TRUE
  )
  # predict() on new data in the original units
  expect_identical(predict(map, raw)$.unit, map$unit)
  expect_equal(quantisation_error(map, new_data = raw), quantisation_error(map))
  # the history is in the same space as the final prototypes
  last <- dim(map$history)[3]
  expect_equal(map$history[, , last], map$prototypes, ignore_attr = TRUE)
  expect_s3_class(training_quality(map), "data.frame")
})

test_that("the adaptive weights are described and checked", {
  expect_snapshot({
    som_batch(adaptive = TRUE)
    som_model(som_grid(3, 2), algorithm = som_batch(adaptive = TRUE))
  })
  expect_identical(
    tune_label(som_batch(adaptive = TRUE)),
    "batch (continuous, adaptive)"
  )
  expect_snapshot(som_batch(robust = "huber", adaptive = TRUE), error = TRUE)
  model <- som_model(som_grid(3, 2), algorithm = som_batch(adaptive = TRUE))
  expect_snapshot(fit(model, dist(iris[1:10, 1:4])), error = TRUE)
  expect_snapshot(fit(model, as_kernel_matrix(dist(iris[1:10, 1:4]))),
    error = TRUE
  )
  incomplete <- as.matrix(iris[1:20, 1:4])
  incomplete[1, 1] <- NA
  expect_snapshot(fit(model, incomplete), error = TRUE)
  expect_snapshot(
    fit(update(model, assignment = "heskes"), iris[1:20, 1:4]),
    error = TRUE
  )
})

test_that("null dispersions keep the weights", {
  expect_identical(adaptive_weights(c(0, 0), c(2, 0.5)), c(2, 0.5))
  expect_equal(adaptive_weights(c(1, 4), c(1, 1)), c(2, 0.5))
  expect_equal(adaptive_weights(c(0, 1), c(1, 1)), c(1e5, 1e-5))
})
