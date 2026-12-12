# Naive version of the batch SOM with missing values (continuous annealing,
# Gaussian kernel): distances on the observed variables, prototypes updated
# variable by variable from the observed values (Cottrell and Letremy, 2005)
naive_missing_batch <- function(model, X, weights = NULL) {
  grid <- model$grid
  n <- nrow(X)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  prototypes <- unname(model$init$prototypes)
  observed <- !is.na(X)
  values <- X
  values[!observed] <- 0
  cut <- model_control(model)$cut
  partial <- function(prototypes) {
    t(apply(X, 1, function(x) {
      colSums((t(prototypes) - x)^2, na.rm = TRUE)
    }))
  }
  errors <- double(length(model$radii) + 1)
  for (k in seq_along(model$radii)) {
    h <- neighborhood(grid, model$radii[k], kernel_gaussian,
      normalised = model$normalised
    )
    distances <- partial(prototypes)
    unit <- if (model$assignment == "heskes") {
      apply(distances %*% t(h), 1, which.min)
    } else {
      apply(distances, 1, which.min)
    }
    errors[k] <- sum(weights * distances[cbind(seq_len(n), unit)]) /
      sum(weights)
    sums <- counts <- matrix(0, grid$size, ncol(X))
    for (i in seq_len(n)) {
      sums[unit[i], ] <- sums[unit[i], ] + weights[i] * values[i, ]
      counts[unit[i], ] <- counts[unit[i], ] + weights[i] * observed[i, ]
    }
    norms <- h %*% counts
    updated <- (h %*% sums) / norms
    prototypes[norms > cut] <- updated[norms > cut]
  }
  distances <- partial(prototypes)
  unit <- apply(distances, 1, which.min)
  errors[length(errors)] <- sum(weights * distances[cbind(seq_len(n), unit)]) /
    sum(weights)
  list(prototypes = prototypes, unit = unit, errors = errors)
}

missing_data <- function(seed = 61, rate = 0.15) {
  withr::with_seed(seed, {
    X <- scale(as.matrix(iris[1:4]))
    missing <- matrix(stats::runif(length(X)) < rate, nrow(X))
    # every observation keeps an observed value
    missing[rowSums(!missing) == 0, 1] <- FALSE
    incomplete <- X
    incomplete[missing] <- NA
    list(
      X = X, incomplete = incomplete, missing = missing,
      init = X[sample(nrow(X), 20), ],
      weights = stats::runif(nrow(X), 0.5, 2)
    )
  })
}

test_that("the batch SOM skips the missing values (#18)", {
  d <- missing_data()
  grid <- som_grid(5, 4)
  for (assignment in c("single", "heskes")) {
    model <- som_model(grid, assignment = assignment, init = d$init)
    for (weights in list(NULL, d$weights)) {
      map <- fit(model, d$incomplete, weights = weights)
      naive <- naive_missing_batch(model, d$incomplete, weights)
      expect_equal(map$prototypes, naive$prototypes, ignore_attr = TRUE)
      expect_equal(map$unit, naive$unit)
      expect_equal(map$trace$error, naive$errors)
    }
  }
})

test_that("the online SOM skips the missing values (#18)", {
  d <- missing_data()
  grid <- som_grid(5, 4)
  model <- som_model(grid,
    init = d$init, algorithm = som_online(iterations = 400)
  )
  withr::local_seed(62)
  map <- fit(model, d$incomplete)
  withr::local_seed(62)
  observations <- sample.int(nrow(d$X), 400, replace = TRUE)
  prototypes <- unname(d$init)
  schedule <- online_schedule(
    model$algorithm, nrow(d$X), grid$size,
    length(model$radii)
  )
  bounds <- c(0, cumsum(tabulate(schedule$block, length(model$radii))))
  for (k in seq_along(model$radii)) {
    h <- neighborhood(grid, model$radii[k], kernel_gaussian,
      normalised = FALSE
    )
    for (p in (bounds[k] + 1):bounds[k + 1]) {
      x <- d$incomplete[observations[p], ]
      winner <- which.min(colSums((t(prototypes) - x)^2, na.rm = TRUE))
      observed <- !is.na(x)
      for (v in seq_len(grid$size)) {
        if (h[winner, v] >= model$algorithm$cut) {
          step <- schedule$rates[p] * h[winner, v]
          prototypes[v, observed] <- prototypes[v, observed] +
            step * (x[observed] - prototypes[v, observed])
        }
      }
    }
  }
  expect_equal(map$prototypes, prototypes, ignore_attr = TRUE)
})

test_that("the initialisations replace the missing values by the means", {
  d <- missing_data()
  means <- colMeans(d$incomplete, na.rm = TRUE)
  completed <- d$incomplete
  completed[d$missing] <- means[col(completed)[d$missing]]
  grid <- som_grid(5, 4)
  expect_equal(
    initial_prototypes(som_init_pca(), d$incomplete, grid),
    initial_prototypes(som_init_pca(), completed, grid)
  )
  withr::local_seed(63)
  random <- initial_prototypes(som_init_random(), d$incomplete, grid)
  withr::local_seed(63)
  expect_equal(random, initial_prototypes(som_init_random(), completed, grid))
  # the PCA initialisation of a map
  map <- fit(som_model(grid, steps = 1, max_radius = 2), d$incomplete,
    keep_history = TRUE
  )
  expect_equal(map$history[, , 1],
    initial_prototypes(som_init_pca(), completed, grid),
    ignore_attr = TRUE
  )
})

test_that("predictions and measures use the observed values (#18)", {
  d <- missing_data()
  map <- fit(som_model(som_grid(5, 4)), d$incomplete)
  pred <- predict(map, d$incomplete, second_unit = TRUE)
  distances <- t(apply(d$incomplete, 1, function(x) {
    colSums((t(map$prototypes) - x)^2, na.rm = TRUE)
  }))
  expect_equal(pred$.unit, apply(distances, 1, which.min))
  expect_equal(pred$.second_unit, apply(distances, 1, function(x) order(x)[2]))
  expect_equal(pred$.distance, sqrt(apply(distances, 1, min)))
  expect_equal(pred$.unit, map$unit)
  expect_equal(
    quantisation_error(map),
    mean(distances[cbind(seq_len(nrow(distances)), map$unit)])
  )
  expect_equal(
    quantisation_error(map, new_data = d$incomplete),
    quantisation_error(map)
  )
  expect_equal(som_energy(map), som_energy(map, new_data = d$incomplete))
  expect_equal(
    topographic_error(map),
    topographic_error(map, new_data = d$incomplete)
  )
  expect_equal(augment(map)$.distance, pred$.distance)
  # the threads do not change the results
  withr::with_options(list(yasomi.threads = 2), {
    expect_identical(fit(som_model(som_grid(5, 4)), d$incomplete), map)
    expect_identical(predict(map, d$incomplete, second_unit = TRUE), pred)
  })
})

test_that("som_impute() fills the missing values from the prototypes (#18)", {
  d <- missing_data()
  map <- fit(som_model(som_grid(5, 4)), d$incomplete)
  imputed <- som_impute(map)
  expect_equal(imputed[!d$missing], d$incomplete[!d$missing])
  units <- map$unit[row(imputed)[d$missing]]
  expect_equal(
    imputed[d$missing],
    map$prototypes[cbind(units, col(imputed)[d$missing])]
  )
  expect_identical(colnames(imputed), colnames(d$X))
  # better than the means on iris
  means <- colMeans(d$incomplete, na.rm = TRUE)[col(d$X)[d$missing]]
  expect_lt(
    mean(abs(imputed[d$missing] - d$X[d$missing])),
    mean(abs(means - d$X[d$missing]))
  )
  # new data, as a data frame, are imputed from their best matching units
  new_data <- as.data.frame(d$incomplete[1:10, ])
  imputed_new <- som_impute(map, new_data)
  expect_s3_class(imputed_new, "data.frame")
  expect_equal(as.matrix(imputed_new), imputed[1:10, ])
  # in the original units of scaled data
  raw <- as.matrix(iris[1:4])
  raw[d$missing] <- NA
  scaled <- fit(som_model(som_grid(5, 4), scaling = "unit_variance"), raw)
  completed <- som_impute(scaled)
  expect_equal(completed[!d$missing], raw[!d$missing])
  expect_equal(som_impute(scaled, raw), completed)
  expect_equal(
    apply_scaling(completed, scaled$scaling),
    completed_data(scaled),
    ignore_attr = TRUE
  )
})

test_that("the measures on the observations use the completed data", {
  d <- missing_data()
  map <- fit(som_model(som_grid(5, 4)), d$incomplete)
  completed <- completed_data(map)
  expect_false(anyNA(completed))
  reference <- map
  reference$data <- completed
  clusters <- super_cluster(map, k = 3)
  expect_equal(
    summary(clusters),
    summary(super_cluster(reference, k = 3))
  )
  expect_equal(trustworthiness(map, k = 5), trustworthiness(reference, k = 5))
})

test_that("missing values are checked", {
  X <- as.matrix(iris[1:5, 1:4])
  X[2, ] <- NA
  expect_snapshot(fit(som_model(som_grid(2, 2)), X), error = TRUE)
  Y <- as.matrix(iris[1:5, 1:4])
  Y[, 3] <- NA
  expect_snapshot(fit(som_model(som_grid(2, 2)), Y), error = TRUE)
  map <- fit(som_model(som_grid(2, 2)), iris[1:20, 1:4])
  expect_snapshot(predict(map, X), error = TRUE)
  # a variable may be missing in new data
  expect_identical(nrow(predict(map, Y)), 5L)
  expect_snapshot(
    fit(kmeans_model(2), Y),
    error = TRUE
  )
  relational <- fit(som_model(som_grid(2, 2)), dist(iris[1:10, 1:4]))
  expect_snapshot(som_impute(relational), error = TRUE)
  expect_snapshot(fit(som_model(som_grid(2, 2)), unname(Y)), error = TRUE)
  expect_snapshot(
    som_impute(fit(som_model(som_grid(2, 2)), Y[, -3], keep_data = FALSE)),
    error = TRUE
  )
})
