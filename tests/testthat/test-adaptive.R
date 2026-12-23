# Naive batch SOM with adaptive weights of the variables (continuous
# annealing): assignment with the weighted distances, update of the
# prototypes, then of the weights (de Carvalho et al., 2016). The weights
# start inversely proportional to the total dispersions of the variables
# (or groups), with a product of 1.
naive_adaptive <- function(model, X, weights = NULL, groups = NULL) {
  n <- nrow(X)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  closed_form <- function(dispersion) {
    if (is.null(groups)) {
      prod(dispersion)^(1 / ncol(X)) / dispersion
    } else {
      total <- as.vector(tapply(dispersion, groups, sum))
      (prod(total)^(1 / length(total)) / total)[groups]
    }
  }
  prototypes <- unname(model$init$prototypes)
  centre <- colSums(weights * X) / sum(weights)
  lambda <- closed_form(colSums(weights * sweep(X, 2, centre)^2))
  history <- lambda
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
    lambda <- closed_form(dispersion)
    history <- rbind(history, lambda)
  }
  final <- assign(prototypes, lambda)
  list(
    prototypes = prototypes, lambda = lambda, unit = final$unit,
    errors = c(errors, final$error), history = unname(history)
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
    init = d$init,
    algorithm = som_batch(adaptive = som_adaptive(groups = groups))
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
    fit(update(model, algorithm = grouped_batch(1:5)), d$X)$unit,
    fit(update(model, algorithm = som_batch(adaptive = TRUE)), d$X)$unit
  )
  expect_identical(som_batch(adaptive = TRUE)$adaptive, som_adaptive())
  expect_null(som_batch()$adaptive)
  expect_snapshot(
    {
      som_adaptive()
      som_adaptive(groups = groups)
      som_batch(adaptive = som_adaptive(groups = groups))
      som_adaptive(groups = NA)
    },
    error = TRUE
  )
  expect_snapshot(som_batch(adaptive = groups), error = TRUE)
  expect_snapshot(som_adaptive(groups = list(1, 2)), error = TRUE)
  expect_snapshot(
    fit(update(model, algorithm = grouped_batch(1:3)), d$X),
    error = TRUE
  )
  expect_equal(adaptive_weights(c(1, 3, 4), c(1, 1, 1), c(1, 1, 2)), c(1, 1, 1))
})

test_that("the adaptive maps do not depend on the units of the variables (#215)", {
  d <- adaptive_data()
  inits <- list(som_init_pca(), som_init_random("kmeans++"))
  # a view (a variable or a group) multiplied as a whole by a constant
  cases <- list(
    list(adaptive = TRUE, factors = c(1, 10, 1, 0.25, 7)),
    list(
      adaptive = som_adaptive(groups = c(1, 1, 2, 2, 3)),
      factors = c(10, 10, 0.25, 0.25, 7)
    )
  )
  for (case in cases) {
    adaptive <- case$adaptive
    factors <- case$factors
    rescaled <- sweep(d$X, 2, factors, "*")
    for (init in inits) {
      model <- som_model(som_grid(5, 4),
        init = init, algorithm = som_batch(adaptive = adaptive)
      )
      map <- withr::with_seed(3, fit(model, d$X, weights = d$weights))
      other <- withr::with_seed(3, fit(model, rescaled, weights = d$weights))
      expect_identical(other$unit, map$unit)
      # the weights compensate the units, up to a common factor that keeps
      # their product at 1, and so do the prototypes of the weighted space
      ratio <- other$variable_weights * factors^2 / map$variable_weights
      expect_equal(ratio, rep(ratio[[1]], 5), ignore_attr = TRUE)
      expect_equal(other$prototypes, map$prototypes * sqrt(ratio[[1]]),
        ignore_attr = TRUE
      )
    }
  }
})

test_that("the adaptive weights start from those of a map of a single unit (#215)", {
  d <- adaptive_data()
  X <- sweep(d$X, 2, c(1, 10, 0.1, 3, 1), "*")
  centre <- colSums(d$weights * X) / sum(d$weights)
  total <- colSums(d$weights * sweep(X, 2, centre)^2) / sum(d$weights)
  single <- som_model(som_grid(1, 1), algorithm = som_batch(adaptive = TRUE))
  map <- fit(single, X, weights = d$weights)
  # inversely proportional to the total dispersions, of product 1
  expect_equal(map$variable_weights, prod(total)^(1 / 5) / total,
    ignore_attr = TRUE
  )
  expect_equal(total_dispersions(X, d$weights), total)
  expect_equal(initial_weights(total), map$variable_weights,
    ignore_attr = TRUE
  )
  groups <- c(1, 1, 2, 2, 3)
  grouped <- fit(update(single, algorithm = grouped_batch(groups)), X,
    weights = d$weights
  )
  sums <- as.vector(tapply(total, groups, sum))
  expect_equal(grouped$variable_weights,
    (prod(sums)^(1 / 3) / sums)[groups],
    ignore_attr = TRUE
  )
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
  expect_snapshot(som_batch(robust = TRUE, adaptive = TRUE), error = TRUE)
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

test_that("the adaptive weights are recorded along the training (#218)", {
  d <- adaptive_data()
  model <- som_model(som_grid(5, 4),
    init = d$init, algorithm = som_batch(adaptive = TRUE)
  )
  map <- fit(model, d$X, weights = d$weights)
  naive <- naive_adaptive(model, d$X, d$weights)
  history <- map$weight_history
  expect_identical(colnames(history), colnames(d$X))
  expect_equal(unname(history), naive$history)
  # one update after each assignment but the final one
  expect_identical(nrow(history), nrow(map$trace))
  expect_identical(history[nrow(history), ], map$variable_weights)
  # the stepwise annealing updates after the assignments that change
  stepwise <- fit(update(model, algorithm = som_batch("stepwise",
    adaptive = TRUE
  )), d$X)
  history <- stepwise$weight_history
  expect_lte(nrow(history), nrow(stepwise$trace))
  expect_identical(history[nrow(history), ], stepwise$variable_weights)
  expect_equal(history[1, ], initial_weights(total_dispersions(d$X, NULL)),
    ignore_attr = TRUE
  )
  # the maps without adaptive weights have no history
  expect_null(fit(som_model(som_grid(5, 4), init = d$init), d$X)$weight_history)
})

test_that("the shares of the views are those of the weighted dispersion (#218)", {
  d <- adaptive_data()
  X <- sweep(d$X, 2, c(1, 10, 1, 0.25, 7), "*")
  model <- som_model(som_grid(5, 4), algorithm = som_batch(adaptive = TRUE))
  map <- fit(model, X, weights = d$weights)
  shares <- weight_shares(map)
  expect_named(shares, c("assignment", "view", "weight", "share"))
  expect_identical(levels(shares$view), colnames(X))
  expect_identical(
    shares$assignment,
    rep(seq_len(nrow(map$weight_history)) - 1L, 5)
  )
  expect_equal(
    as.vector(tapply(shares$share, shares$assignment, sum)),
    rep(1, nrow(map$weight_history))
  )
  total <- total_dispersions(X, d$weights)
  contributions <- sweep(map$weight_history, 2, total, "*")
  expect_equal(shares$share, as.vector(contributions / rowSums(contributions)))
  expect_equal(shares$share[shares$assignment == 0], rep(0.2, 5))
  # groups of variables and groups of dissimilarities
  groups <- c("sepal", "sepal", "petal", "petal", "noise")
  grouped <- fit(update(model, algorithm = grouped_batch(groups)), d$X)
  shares <- weight_shares(grouped)
  expect_identical(levels(shares$view), c("noise", "petal", "sepal"))
  sums <- vapply(split(total_dispersions(d$X, NULL), groups), sum, 1)
  final <- shares[shares$assignment == max(shares$assignment), ]
  lambda <- grouped$variable_weights[c(5, 3, 1)]
  expect_equal(final$share, lambda * sums / sum(lambda * sums),
    ignore_attr = TRUE
  )
  blocks <- list(
    sepal = dist(d$X[, 1:2]), petal = dist(d$X[, 3:4]),
    noise = dist(d$X[, 5])
  )
  views <- fit(update(model, algorithm = grouped_batch(c("a", "b", "c"))), blocks)
  expect_identical(levels(weight_shares(views)$view), c("a", "b", "c"))
  single <- fit(model, blocks)
  expect_identical(levels(weight_shares(single)$view), names(blocks))
  # the variables of a data frame with a factor
  frame <- data.frame(d$X[, 1:2], species = iris$Species)
  coded <- fit(model, frame)
  expect_identical(
    levels(weight_shares(coded)$view),
    c("Sepal.Length", "Sepal.Width", "species")
  )
})

test_that("the adaptive weights are drawn (#218)", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  d <- adaptive_data()
  model <- som_model(som_grid(5, 4),
    init = d$init, algorithm = som_batch(adaptive = TRUE)
  )
  map <- fit(model, d$X)
  history <- ggplot2::fortify(map, type = "weights")
  expect_identical(history, weight_shares(map))
  bars <- ggplot2::fortify(map, type = "weights", form = "bars")
  expect_identical(nrow(bars), 5L)
  last <- history$assignment == max(history$assignment)
  expect_identical(bars$share, history$share[last])
  expect_snapshot(
    ggplot2::autoplot(fit(som_model(som_grid(3, 2)), d$X), type = "weights"),
    error = TRUE
  )
  expect_warning(
    ggplot2::autoplot(map, type = "weights", fill = 1),
    class = "yasomi_warning_unused_argument"
  )
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "adaptive weights history",
    ggplot2::autoplot(map, type = "weights")
  )
  vdiffr::expect_doppelganger(
    "adaptive weights bars",
    ggplot2::autoplot(map, type = "weights", form = "bars")
  )
})
