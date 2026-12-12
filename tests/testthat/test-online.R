## A naive version of the online SOM for vector data: the same presentations
## (drawn with the same seed) and the same learning rates, the updates and
## the assignments written directly.
naive_online <- function(model, X, weights = NULL) {
  grid <- model$grid
  algorithm <- model$algorithm
  n <- nrow(X)
  prototypes <- unname(model$init$prototypes)
  iterations <- algorithm$iterations
  observations <- if (is.null(weights)) {
    sample.int(n, iterations, replace = TRUE)
  } else {
    sample.int(n, iterations, replace = TRUE, prob = weights)
  }
  t <- seq_len(iterations) - 1
  rates <- if (algorithm$decay == "inverse") {
    half_life <- algorithm$half_life
    if (is.null(half_life)) {
      half_life <- iterations / 10
    }
    algorithm$learning_rate / (1 + t / half_life)
  } else {
    algorithm$learning_rate * (1 - t / iterations)
  }
  steps <- length(model$radii)
  bounds <- round(seq(0, iterations, length.out = steps + 1))
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  kernel <- switch(model$neighbourhood,
    gaussian = kernel_gaussian,
    linear = kernel_linear,
    zero_one = kernel_zero_one
  )
  errors <- double(steps)
  for (k in seq_len(steps)) {
    h <- neighborhood(grid, model$radii[k], kernel, normalised = FALSE)
    heskes <- neighborhood(grid, model$radii[k], kernel,
      normalised = model$normalised
    )
    for (s in seq_len(bounds[k + 1] - bounds[k])) {
      p <- bounds[k] + s
      x <- X[observations[p], ]
      distances <- colSums((t(prototypes) - x)^2)
      winner <- if (model$assignment == "heskes") {
        which.min(heskes %*% distances)
      } else {
        which.min(distances)
      }
      for (v in seq_len(grid$size)) {
        if (h[winner, v] >= algorithm$cut) {
          prototypes[v, ] <- prototypes[v, ] +
            rates[p] * h[winner, v] * (x - prototypes[v, ])
        }
      }
    }
    squared <- t(apply(X, 1, function(x) colSums((t(prototypes) - x)^2)))
    units <- if (model$assignment == "heskes") {
      apply(squared %*% t(heskes), 1, which.min)
    } else {
      apply(squared, 1, which.min)
    }
    errors[k] <- sum(weights * squared[cbind(seq_len(n), units)]) / sum(weights)
  }
  list(prototypes = prototypes, unit = units, errors = errors)
}

online_data <- function() {
  data <- reference_data()
  grid <- reference_grids()$hex
  init <- withr::with_seed(31, data$train[sample(nrow(data$train), grid$size), ])
  list(X = data$train, grid = grid, init = init, weights = data$weights)
}

test_that("the online SOM matches a naive version", {
  d <- online_data()
  for (assignment in c("single", "heskes")) {
    for (decay in c("inverse", "linear")) {
      model <- som_model(d$grid,
        assignment = assignment, init = som_init_given(d$init),
        algorithm = som_online(iterations = 400, decay = decay)
      )
      withr::local_seed(32)
      expected <- naive_online(model, d$X)
      withr::local_seed(32)
      map <- fit(model, d$X)
      expect_s3_class(map, "som_numeric")
      expect_equal(unname(map$prototypes), expected$prototypes)
      expect_equal(as.integer(map$unit), as.integer(expected$unit))
      expect_equal(map$trace$error, expected$errors)
    }
  }
  ## weights and a given half-life
  model <- som_model(d$grid,
    init = som_init_given(d$init),
    algorithm = som_online(iterations = 300, half_life = 20)
  )
  withr::local_seed(33)
  expected <- naive_online(model, d$X, d$weights)
  withr::local_seed(33)
  map <- fit(model, d$X, weights = d$weights)
  expect_equal(unname(map$prototypes), expected$prototypes)
  expect_equal(map$trace$error, expected$errors)
})

test_that("Letrémy's online algorithm matches a naive version (#76)", {
  d <- online_data()
  # Letrémy's distance, neighbourhood, schedule and learning rate
  grid <- som_grid(4, 3, distance = "letremy")
  model <- som_model(grid,
    neighbourhood = "zero_one", decrease = "letremy",
    init = som_init_given(d$init),
    algorithm = som_online(iterations = 5 * nrow(d$X), half_life = 5 * 12)
  )
  withr::local_seed(34)
  expected <- naive_online(model, d$X)
  withr::local_seed(34)
  map <- fit(model, d$X)
  expect_equal(unname(map$prototypes), expected$prototypes)
  expect_equal(map$trace$error, expected$errors)
  expect_equal(map$trace$radius, model$radii)
})

test_that("the online relational and kernel SOMs match the numerical one", {
  d <- online_data()
  n <- nrow(d$X)
  withr::local_seed(34)
  coefficients <- matrix(stats::runif(d$grid$size * n), d$grid$size)
  coefficients <- coefficients / rowSums(coefficients)
  algorithm <- som_online(iterations = 500)
  numeric <- som_model(d$grid,
    algorithm = algorithm, init = som_init_given(coefficients %*% d$X)
  )
  model <- update(numeric, init = som_init_given(coefficients))
  for (weights in list(NULL, d$weights)) {
    withr::local_seed(35)
    reference <- fit(numeric, d$X, weights = weights)
    withr::local_seed(35)
    relational <- fit(model, stats::dist(d$X), weights = weights)
    withr::local_seed(35)
    kernel <- fit(model, as_kernel_matrix(tcrossprod(d$X)), weights = weights)
    for (map in list(relational, kernel)) {
      expect_equal(map$prototypes %*% d$X, reference$prototypes,
        ignore_attr = TRUE
      )
      expect_equal(as.integer(map$unit), as.integer(reference$unit))
      expect_equal(map$trace$error, reference$trace$error)
    }
    expect_s3_class(relational, "som_relational")
    expect_s3_class(kernel, "som_kernel")
    expect_equal(rowSums(relational$prototypes), rep(1, d$grid$size))
    ## the cache gives the distances to the training data
    expect_equal(
      quantisation_error(relational, weights = weights),
      quantisation_error(reference, weights = weights)
    )
    expect_equal(
      quantisation_error(kernel, weights = weights),
      quantisation_error(reference, weights = weights)
    )
    expect_equal(
      predict(relational, as.matrix(stats::dist(d$X)))$.unit,
      predict(reference, d$X)$.unit
    )
  }
})

test_that("the online SOM is reproducible and keeps its history", {
  d <- online_data()
  model <- som_model(d$grid, algorithm = som_online(iterations = 250))
  withr::local_seed(36)
  first <- fit(model, d$X, keep_history = TRUE)
  withr::local_seed(36)
  second <- fit(model, d$X)
  expect_equal(first$prototypes, second$prototypes)
  trace <- first$trace
  expect_equal(trace$step, seq_along(model$radii))
  expect_equal(trace$radius, model$radii)
  expect_equal(trace$iteration[nrow(trace)], 250)
  expect_false(is.unsorted(trace$iteration))
  expect_equal(dim(first$history), c(d$grid$size, ncol(d$X), nrow(trace)))
  expect_equal(first$history[, , nrow(trace)], unname(first$prototypes))
  ## the last row of the trace is the final assignment
  expect_equal(
    quantisation_error(first, d$X),
    trace$error[nrow(trace)]
  )
  expect_equal(as.integer(first$unit), predict(first, d$X)$.unit)
  quality <- training_quality(first)
  expect_equal(nrow(quality), nrow(trace))
  ## fewer presentations than radii: some radii have none
  short <- update(model, algorithm = som_online(iterations = 5))
  withr::local_seed(37)
  map <- fit(short, d$X)
  expect_equal(nrow(map$trace), length(model$radii))
})

test_that("the online relational SOM keeps its history", {
  d <- online_data()
  model <- som_model(d$grid, algorithm = som_online(iterations = 100))
  withr::local_seed(38)
  map <- fit(model, stats::dist(d$X), keep_history = TRUE)
  expect_equal(
    dim(map$history),
    c(d$grid$size, nrow(d$X), length(model$radii))
  )
  expect_equal(map$history[, , length(model$radii)], map$prototypes)
  expect_snapshot(
    fit(update(model, assignment = "heskes"), stats::dist(d$X)),
    error = TRUE
  )
})

test_that("the online relational SOM warns once about negative values", {
  grid <- som_grid(4, 3, topology = "hexagonal")
  model <- som_model(grid, algorithm = som_online(iterations = 500))
  warnings <- list()
  withr::local_seed(41)
  map <- withCallingHandlers(fit(model, eurodist), warning = function(cnd) {
    warnings[[length(warnings) + 1]] <<- cnd
    invokeRestart("muffleWarning")
  })
  expect_length(warnings, 1)
  expect_s3_class(warnings[[1]], "yasomi_warning_negative")
  ## the cosine preprocessing gives a kernel map
  d <- online_data()
  withr::local_seed(41)
  kernel <- fit(model, as_kernel_matrix(stats::dist(d$X), cosine = TRUE))
  expect_s3_class(kernel, "som_kernel")
})

test_that("som_online() checks its arguments and is described", {
  expect_snapshot(som_online())
  expect_snapshot(som_online(iterations = 1000, learning_rate = 0.5))
  expect_snapshot(som_online(learning_rate = 2), error = TRUE)
  expect_snapshot(som_online(iterations = 0), error = TRUE)
  expect_snapshot(som_online(half_life = -1), error = TRUE)
  expect_snapshot(som_online(decay = "exponential"), error = TRUE)
  grid <- som_grid(5, 4)
  model <- som_model(grid, algorithm = som_online())
  expect_equal(model$steps, som_model(grid)$steps)
  expect_snapshot(print(model))
  d <- online_data()
  withr::local_seed(39)
  expect_snapshot(map <- fit(update(model, steps = 3), d$X, verbose = TRUE))
  expect_snapshot(print(map))
})

test_that("som_tune() describes the online algorithm", {
  d <- online_data()
  withr::local_seed(40)
  tuning <- som_tune(som_model(d$grid), d$X,
    algorithm = list(som_batch(), som_online(iterations = 200))
  )
  expect_equal(tuning$results$algorithm, c("batch (continuous)", "online"))
})

test_that("the compiled online loops check their indices", {
  grid <- som_grid(2, 1)
  X <- matrix(1:6, 3)
  prototypes <- X[1:2, ]
  expect_error(
    cpp_online_som(
      prototypes, X, 0L, c(0.1, 0.2), 0L, grid$dist, 1, 0L,
      FALSE, 0
    ),
    "one learning rate"
  )
  expect_error(
    cpp_online_som(prototypes, X, 3L, 0.1, 0L, grid$dist, 1, 0L, FALSE, 0),
    "out of range"
  )
  m <- as.matrix(stats::dist(X))^2
  coefficients <- diag(3)[, 1:2]
  m_alpha <- m %*% coefficients
  q <- colSums(coefficients * m_alpha)
  expect_error(
    cpp_online_relational(
      coefficients, m_alpha, q, m, double(3), 1, -0.5,
      0L, c(0.1, 0.2), grid$dist, 1, 0L, 0
    ),
    "one learning rate"
  )
  expect_error(
    cpp_online_relational(
      coefficients, m_alpha, q, m, double(3), 1, -0.5,
      -1L, 0.1, grid$dist, 1, 0L, 0
    ),
    "out of range"
  )
})
