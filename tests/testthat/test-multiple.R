# The starting weights of the dissimilarities: inversely proportional to
# their total dispersions (half their weighted mean), with a product of 1
naive_start <- function(squared, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(squared[[1]]))
  }
  total <- vapply(squared, function(D) {
    sum(outer(weights, weights) * D) / (2 * sum(weights)^2)
  }, numeric(1))
  prod(total)^(1 / length(squared)) / total
}

# Naive multiple relational SOM with adaptive weights (continuous
# annealing): relational assignment with the combined squared
# dissimilarities, update of the coefficients, then of the weights, from
# the starting weights of naive_start()
naive_multiple <- function(model, squared, coefficients, weights = NULL) {
  n <- nrow(squared[[1]])
  alpha <- naive_start(squared, weights)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  combined <- function(alpha) Reduce(`+`, Map(`*`, alpha, squared))
  assign <- function(coefficients, alpha) {
    D <- combined(alpha)
    distances <- matrix(0, n, nrow(coefficients))
    for (u in seq_len(nrow(coefficients))) {
      b <- coefficients[u, ]
      distances[, u] <- D %*% b - 0.5 * c(b %*% D %*% b)
    }
    unit <- apply(distances, 1, which.min)
    list(
      unit = unit,
      error = sum(weights * distances[cbind(seq_len(n), unit)]) / sum(weights)
    )
  }
  errors <- double(0)
  for (radius in model$radii) {
    a <- assign(coefficients, alpha)
    errors <- c(errors, a$error)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    influence <- h[, a$unit] * rep(weights, each = nrow(h))
    coefficients <- influence / rowSums(influence)
    dispersion <- vapply(squared, function(D) {
      total <- 0
      for (u in seq_len(nrow(coefficients))) {
        b <- coefficients[u, ]
        total <- total + sum(influence[u, ]) * 0.5 * c(b %*% D %*% b)
      }
      total
    }, numeric(1))
    alpha <- prod(dispersion)^(1 / length(squared)) / dispersion
  }
  final <- assign(coefficients, alpha)
  list(
    coefficients = coefficients, alpha = alpha, unit = final$unit,
    errors = c(errors, final$error)
  )
}

multiple_data <- function() {
  withr::with_seed(17, {
    X <- matrix(stats::runif(60 * 5), 60)
    list(
      X = X,
      blocks = list(
        first = stats::dist(X[, 1:3]),
        second = stats::dist(X[, 4:5])
      ),
      weights = sample(4, 60, replace = TRUE)
    )
  })
}

test_that("several dissimilarities are combined (#16)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3))
  map <- fit(model, d$blocks, keep_data = TRUE)
  reference <- fit(model, stats::dist(d$X), keep_data = TRUE)
  expect_s3_class(map, "som_relational")
  expect_equal(map$prototypes, reference$prototypes, ignore_attr = TRUE)
  expect_identical(map$unit, reference$unit)
  expect_equal(map$trace, reference$trace)
  expect_equal(map$dissimilarity_weights, c(first = 1, second = 1))
  expect_equal(c(map$data), c(stats::dist(d$X)))
  # any algorithm applies to the combination
  median <- fit(update(model, algorithm = som_median()), d$blocks)
  expect_identical(
    median$medians,
    fit(update(model, algorithm = som_median()), stats::dist(d$X))$medians
  )
  # unnamed dissimilarities
  map <- fit(model, unname(d$blocks))
  expect_named(
    map$dissimilarity_weights,
    c("dissimilarity_1", "dissimilarity_2")
  )
  map <- fit(model, list(a = d$blocks[[1]], d$blocks[[2]]))
  expect_named(map$dissimilarity_weights, c("a", "dissimilarity_2"))
})

test_that("a single dissimilarity gives the relational SOM (#16)", {
  d <- multiple_data()
  for (algorithm in list(som_batch(), som_batch("stepwise"))) {
    for (weights in list(NULL, d$weights)) {
      model <- som_model(som_grid(4, 3), algorithm = algorithm)
      adaptive <- update(model,
        algorithm = som_batch(algorithm$annealing, adaptive = TRUE)
      )
      map <- fit(adaptive, list(d$blocks$first), weights = weights)
      reference <- fit(model, d$blocks$first, weights = weights)
      expect_equal(map$prototypes, reference$prototypes, ignore_attr = TRUE)
      expect_identical(map$unit, reference$unit)
      expect_equal(map$trace, reference$trace)
      expect_equal(map$cache, reference$cache, ignore_attr = TRUE)
      expect_equal(map$dissimilarity_weights, c(dissimilarity_1 = 1))
    }
  }
  # an oscillating training moves to the next radius
  D <- withr::with_seed(8, stats::dist(matrix(stats::rnorm(80), 40)))
  model <- som_model(som_grid(5, 5),
    algorithm = som_batch("stepwise", max_iter = 30)
  )
  reference <- fit(model, D)
  expect_true(any(reference$trace$oscillating & !reference$trace$stable))
  map <- fit(
    update(model, algorithm = som_batch("stepwise", 30, adaptive = TRUE)),
    list(D)
  )
  expect_equal(map$trace, reference$trace)
  expect_identical(map$unit, reference$unit)
  # given coefficients are completed as for a single dissimilarity
  coefficients <- withr::with_seed(9, matrix(stats::runif(25 * 40), 25))
  given <- update(model, init = som_init_given(coefficients))
  reference <- fit(given, D)
  adaptive <- update(given,
    algorithm = som_batch("stepwise", 30, adaptive = TRUE)
  )
  expect_message(
    expect_message(
      map <- fit(adaptive, list(D), verbose = TRUE),
      "do not sum to one"
    ),
    class = "yasomi_message_training"
  )
  expect_equal(map$prototypes, reference$prototypes, ignore_attr = TRUE)
  expect_identical(map$unit, reference$unit)
})

test_that("the weights of several dissimilarities are adapted (#16)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE))
  squared <- lapply(d$blocks, function(D) as.matrix(D)^2)
  for (weights in list(NULL, d$weights)) {
    start <- naive_start(squared, weights)
    initial <- complete_coefficients(
      compute_init(model$init, combine_dissimilarities(d$blocks, start),
        model$grid, weights,
        call = NULL
      )$prototypes,
      rep(1, 60)
    )
    map <- fit(model, d$blocks, weights = weights, keep_data = TRUE)
    naive <- naive_multiple(model, squared, initial, weights)
    expect_equal(map$dissimilarity_weights, naive$alpha, ignore_attr = TRUE)
    expect_identical(map$unit, naive$unit)
    expect_equal(map$trace$error, naive$errors)
    expect_equal(map$prototypes, naive$coefficients, ignore_attr = TRUE)
    expect_equal(prod(map$dissimilarity_weights), 1)
    combined <- sqrt(Reduce(`+`, Map(`*`, naive$alpha, squared)))
    expect_equal(as.matrix(map$data), combined, ignore_attr = TRUE)
  }
})

test_that("the maps of several dissimilarities do not depend on their units (#215)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE))
  map <- fit(model, d$blocks, weights = d$weights)
  rescaled <- list(first = d$blocks$first * 10, second = d$blocks$second)
  other <- fit(model, rescaled, weights = d$weights)
  expect_identical(other$unit, map$unit)
  expect_equal(other$prototypes, map$prototypes)
  ratio <- other$dissimilarity_weights * c(100, 1) / map$dissimilarity_weights
  expect_equal(ratio[[1]], ratio[[2]])
  # the total dispersion of a Euclidean distance is that of its variables
  expect_equal(
    total_dissimilarity(as.matrix(d$blocks$first)^2, d$weights),
    sum(total_dispersions(d$X[, 1:3], d$weights))
  )
})

test_that("Euclidean distances give the vector map with groups (#16, #215)", {
  d <- multiple_data()
  groups <- c(1, 1, 1, 2, 2)
  for (weights in list(NULL, d$weights)) {
    map <- fit(
      som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE)),
      d$blocks,
      weights = weights
    )
    vector <- fit(
      som_model(som_grid(4, 3),
        algorithm = som_batch(adaptive = som_adaptive(groups = groups), cut = 0)
      ),
      d$X,
      weights = weights
    )
    expect_identical(map$unit, vector$unit)
    expect_equal(unname(map$dissimilarity_weights),
      unname(vector$variable_weights[c(1, 4)]),
      tolerance = 1e-6
    )
    expect_equal(map$trace$error, vector$trace$error, tolerance = 1e-6)
  }
})

test_that("groups of dissimilarities share their weights (#16)", {
  d <- multiple_data()
  blocks <- c(d$blocks, list(third = stats::dist(d$X[, 1])))
  model <- som_model(som_grid(4, 3),
    algorithm = som_batch(adaptive = som_adaptive(groups = c(1, 2, 1)))
  )
  map <- fit(model, blocks)
  alpha <- map$dissimilarity_weights
  expect_identical(alpha[["first"]], alpha[["third"]])
  expect_equal(alpha[["first"]] * alpha[["second"]], 1)
  expect_snapshot(
    fit(update(model, algorithm = grouped_batch(1:2)), blocks),
    error = TRUE
  )
})

test_that("maps fitted to several dissimilarities predict new data (#16)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE))
  map <- fit(model, d$blocks)
  new_data <- lapply(d$blocks, as.matrix)
  expect_identical(predict(map, new_data)$.unit, map$unit)
  expect_identical(predict(map, rev(new_data))$.unit, map$unit)
  expect_equal(
    quantisation_error(map, new_data = new_data),
    quantisation_error(map)
  )
  expect_snapshot(predict(map, new_data[[1]]), error = TRUE)
  expect_snapshot(predict(map, new_data[1]), error = TRUE)
  expect_snapshot(
    predict(map, list(new_data[[1]], new_data[[2]][1:5, ])),
    error = TRUE
  )
  # the reliability of the map
  reliability <- withr::with_seed(
    2,
    som_reliability(model, d$blocks, n_boot = 3)
  )
  expect_s3_class(reliability, "som_reliability")
})

test_that("duplicated names of dissimilarities are taken in order (#112)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE))
  blocks <- stats::setNames(d$blocks, c("same", "same"))
  map <- fit(model, blocks)
  new_data <- lapply(blocks, as.matrix)
  expect_identical(predict(map, new_data)$.unit, map$unit)
  expect_equal(
    quantisation_error(map, new_data = new_data),
    quantisation_error(map)
  )
})

test_that("several dissimilarities are checked (#16)", {
  d <- multiple_data()
  model <- som_model(som_grid(4, 3), algorithm = som_batch(adaptive = TRUE))
  expect_snapshot(
    fit(model, list(d$blocks$first, stats::dist(d$X[1:10, ]))),
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, assignment = "heskes"), d$blocks),
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, scaling = "centre"), d$blocks),
    error = TRUE
  )
  expect_snapshot(fit(model, d$blocks$first), error = TRUE)
})
