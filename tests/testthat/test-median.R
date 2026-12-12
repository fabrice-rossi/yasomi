# Naive median SOM: the generalised medians computed by brute force, without
# the partial sums over the units
naive_median <- function(model, d, weights = NULL, medians) {
  d <- as.matrix(d)
  n <- nrow(d)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  radii <- model$radii
  continuous <- model$algorithm$annealing == "continuous"
  assign <- function(medians) {
    unname(apply(d[, medians, drop = FALSE], 1, which.min))
  }
  update <- function(medians, unit, radius) {
    h <- neighborhood(model$grid, radius, kernel_gaussian,
      normalised = model$normalised
    )
    for (u in seq_along(medians)) {
      influence <- weights * h[u, unit]
      if (sum(influence) > model$algorithm$cut) {
        medians[u] <- which.min(colSums(influence * d))
      }
    }
    medians
  }
  unit <- rep(1L, n)
  errors <- double(0)
  if (continuous) {
    for (r in seq_along(radii)) {
      unit <- assign(medians)
      errors <- c(errors, sum(weights * d[cbind(1:n, medians[unit])]^2))
      medians <- update(medians, unit, radii[r])
    }
    unit <- assign(medians)
  } else {
    for (r in seq_along(radii)) {
      for (iteration in seq_len(model$algorithm$max_iter)) {
        new_unit <- assign(medians)
        changed <- !identical(new_unit, unit)
        unit <- new_unit
        errors <- c(errors, sum(weights * d[cbind(1:n, medians[unit])]^2))
        last <- !changed || iteration == model$algorithm$max_iter
        if (last && r == length(radii)) break
        radius <- if (last) radii[r + 1] else radii[r]
        medians <- update(medians, unit, radius)
        if (!changed) break
      }
    }
    if (changed) unit <- assign(medians)
  }
  list(medians = medians, unit = unit, errors = errors / sum(weights))
}

test_that("the median SOM computes the generalised medians (#65)", {
  X <- scale(as.matrix(iris[1:4]))
  d <- dist(X, method = "manhattan")
  grid <- som_grid(4, 3)
  start <- withr::with_seed(71, sample(nrow(X), grid$size))
  coefficients <- matrix(0, grid$size, nrow(X))
  coefficients[cbind(seq_len(grid$size), start)] <- 1
  weights <- withr::with_seed(72, stats::runif(nrow(X), 0.5, 2))
  for (annealing in c("continuous", "stepwise")) {
    model <- som_model(grid,
      algorithm = som_median(annealing), init = coefficients
    )
    for (w in list(NULL, weights)) {
      map <- fit(model, d, weights = w)
      naive <- naive_median(model, d, w, start)
      expect_identical(map$medians, naive$medians)
      expect_equal(map$unit, naive$unit)
      expect_equal(
        map$trace$error[seq_along(naive$errors)],
        naive$errors
      )
    }
  }
})

test_that("a median map is a relational map whose prototypes are observations", {
  d <- dist(scale(as.matrix(iris[1:4])), method = "manhattan")
  model <- som_model(som_grid(4, 3), algorithm = som_median())
  map <- fit(model, d, keep_history = TRUE)
  expect_s3_class(map, "som_relational")
  expect_equal(unname(map$prototypes[cbind(1:12, map$medians)]), rep(1, 12))
  expect_equal(rowSums(map$prototypes), rep(1, 12))
  # the PCA initialisation gives the closest observations
  init <- initial_prototypes(som_init_pca(), d, model$grid)
  expect_identical(
    map$history[cbind(1:12, closest_observations(init, as.matrix(d)^2), 1)],
    rep(1, 12)
  )
  # the relational formula gives the squared dissimilarities to the medians
  m <- as.matrix(d)
  expect_equal(
    predict(map, m)$.distance,
    unname(apply(m[, map$medians], 1, min))
  )
  expect_equal(predict(map, m)$.unit, map$unit)
  expect_equal(
    quantisation_error(map),
    mean(apply(m[, map$medians], 1, min)^2)
  )
  expect_equal(
    augment(map, data = iris)$.distance,
    predict(map, m)$.distance
  )
  # random observations are kept as they are
  withr::local_seed(73)
  random <- fit(update(model, init = som_init_random()), d,
    keep_history = TRUE
  )
  withr::local_seed(73)
  drawn <- initial_prototypes(som_init_random(), d, model$grid)
  expect_equal(random$history[, , 1], drawn, ignore_attr = TRUE)
  expect_message(fit(model, d, verbose = TRUE),
    class = "yasomi_message_training"
  )
})

test_that("the median SOM accepts non Euclidean dissimilarities", {
  model <- som_model(som_grid(3, 2), algorithm = som_median())
  expect_no_warning(cities <- fit(model, eurodist))
  expect_true(all(cities$medians %in% seq_len(21)))
  expect_snapshot(print(cities))
})

test_that("the median algorithm is described and checked", {
  expect_snapshot({
    som_median()
    som_median("stepwise", max_iter = 10)
    som_model(som_grid(3, 2), algorithm = som_median())
  })
  expect_identical(tune_label(som_median()), "median (continuous)")
  model <- som_model(som_grid(3, 2), algorithm = som_median())
  expect_snapshot(fit(model, iris[1:4]), error = TRUE)
  expect_snapshot(fit(model, as_kernel_matrix(dist(iris[1:10, 1:4]))),
    error = TRUE
  )
  expect_snapshot(som_median(max_iter = 0), error = TRUE)
})
