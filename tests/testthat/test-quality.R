# The topographic error and the energy (#21).

#' Topographic error computed from the compiled second best matching units
#' @noRd
topographic_error_ref <- function(map, X, weights = rep(1, nrow(X))) {
  winners <- second_bmu(map$prototypes, X)
  separated <- abs(map$model$grid$dist[winners] - 1) > 1e-8
  sum(weights * separated) / sum(weights)
}

#' Energy computed observation by observation
#' @noRd
som_energy_ref <- function(map, X, radius, weights = rep(1, nrow(X))) {
  control <- model_control(map$model)
  nv <- neighborhood(map$model$grid, radius, control$kernel.fun,
    normalised = map$model$normalised
  )
  local <- apply(X, 1, function(x) {
    squared <- colSums((t(map$prototypes) - x)^2)
    min(nv %*% squared)
  })
  sum(weights * local) / sum(weights)
}

test_that("topographic_error() counts the second units that are not neighbours", {
  data <- reference_data()
  for (grid in reference_grids()) {
    map <- fit(som_model(grid, min_radius = 0.5), data$train,
      weights = data$weights
    )
    expect_equal(
      topographic_error(map),
      topographic_error_ref(map, data$train, data$weights)
    )
    expect_equal(
      topographic_error(map, data$test),
      topographic_error_ref(map, data$test)
    )
  }
  # the neighbours of a unit are at distance 1, without the diagonals of a
  # rectangular grid
  grid <- som_grid(3, 3) # unit 1 at (1, 3), 2 at (2, 3), 5 at (2, 2)
  prototypes <- unname(cbind(grid$pts, 0))
  prototypes[5, ] <- c(1.2, 2.8, 0)
  map <- fit(som_model(grid), prototypes)
  map$prototypes <- prototypes
  between <- rbind(
    c(1.8, 3, 0), # closest to unit 2, then to its neighbour 5
    c(1.05, 2.95, 0) # closest to unit 1, then to its diagonal unit 5
  )
  expect_identical(winning_units(observation_distances(map, between,
    what = "test"
  )), rbind(c(2L, 5L), c(1L, 5L)))
  expect_equal(topographic_error(map, between), 0.5)
})

test_that("som_energy() is Heskes' energy", {
  data <- reference_data()
  for (neighbourhood in c("gaussian", "linear")) {
    for (normalised in c(FALSE, TRUE)) {
      model <- som_model(reference_grids()$hex,
        neighbourhood = neighbourhood, normalised = normalised,
        min_radius = 1
      )
      map <- fit(model, data$train, weights = data$weights)
      expect_equal(
        som_energy(map),
        som_energy_ref(map, data$train, 1, data$weights)
      )
      expect_equal(
        som_energy(map, data$test, radius = 2.5),
        som_energy_ref(map, data$test, 2.5)
      )
    }
  }
  # without neighbourhood, the energy is the quantisation error
  model <- som_model(reference_grids()$rect, neighbourhood = "linear")
  map <- fit(model, data$train)
  expect_equal(som_energy(map, radius = 0), quantisation_error(map))
  expect_equal(
    som_energy(map, data$test, radius = 0),
    quantisation_error(map, data$test)
  )
  # and the energy grows with the radius
  energies <- vapply(0:3, function(r) som_energy(map, radius = r), double(1))
  expect_true(all(diff(energies) > 0))
})

test_that("Heskes' rule decreases the energy at a fixed radius", {
  data <- reference_data()
  withr::local_seed(3)
  grid <- reference_grids()$hex
  rows <- sample(nrow(data$train), grid$size)
  model <- som_model(grid,
    assignment = "heskes", normalised = FALSE, steps = 4,
    init = som_init_given(data$train[rows, ]),
    algorithm = som_batch("stepwise")
  )
  map <- fit(model, data$train, keep_history = TRUE)
  energy <- training_quality(map, "energy")
  same_radius <- diff(energy$step) == 0
  expect_gt(sum(same_radius), 4)
  expect_true(all(diff(energy$energy)[same_radius] <= 1e-12))
  # the first energy is that of the initial prototypes
  initial <- map
  initial$prototypes <- data$train[rows, ]
  expect_equal(
    energy$energy[1],
    som_energy(initial, data$train, radius = map$model$radii[1])
  )
  # the batch update ignores the normalisation, which only changes Heskes'
  # rule and the energy (#68): with the single rule, the maps are the same
  single <- update(model, assignment = "single")
  normalised <- fit(update(single, normalised = TRUE), data$train)
  plain <- fit(single, data$train)
  expect_equal(normalised$prototypes, plain$prototypes)
  expect_identical(normalised$unit, plain$unit)
})

test_that("the topographic error and the energy agree on the three types of data", {
  withr::local_seed(21)
  d <- equivalence_data()
  map <- fit(som_model(d$grid), d$X)
  rmap <- fit(som_model(d$grid), d$D)
  kmap <- fit(som_model(d$grid), d$K)
  # on the same prototypes, given as new data
  D <- as.matrix(d$D)
  for (other in list(rmap, kmap)) {
    numeric <- map
    numeric$prototypes <- other$prototypes %*% d$X
    new_data <- if (inherits(other, "som_relational")) D else unclass(d$K)
    norms <- if (inherits(other, "som_kernel")) list(new_data_norms = diag(d$K))
    for (measure in list(topographic_error, som_energy)) {
      expect_equal(
        do.call(measure, c(list(other, new_data), norms)),
        measure(numeric, d$X)
      )
      expect_equal(measure(other), measure(numeric, d$X))
    }
  }
})

test_that("the topographic error and the energy use the weights (#13)", {
  withr::local_seed(22)
  d <- equivalence_data()
  replicated <- replicate_rows(d$X, d$weights)
  map <- fit(som_model(d$grid), d$X)
  for (measure in list(topographic_error, som_energy)) {
    expect_equal(
      measure(map, d$X, weights = d$weights),
      measure(map, replicated)
    )
  }
  wmap <- fit(som_model(d$grid), d$D, weights = d$weights)
  expect_equal(
    topographic_error(wmap),
    topographic_error(wmap, as.matrix(d$D), weights = d$weights)
  )
  expect_equal(
    som_energy(wmap),
    som_energy(wmap, as.matrix(d$D), weights = d$weights)
  )
})

test_that("a map with a single unit has no topographic error", {
  data <- reference_data()
  map <- fit(som_model(som_grid(1, 1)), data$train)
  expect_identical(topographic_error(map), 0)
  expect_equal(som_energy(map), quantisation_error(map))
})

test_that("the topographic error and the energy check their arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  lean <- fit(model, data$train, keep_data = FALSE)
  expect_snapshot(topographic_error(lean), error = TRUE)
  expect_snapshot(som_energy(lean), error = TRUE)
  map <- fit(model, data$train)
  expect_snapshot(som_energy(map, radius = -1), error = TRUE)
  expect_snapshot(topographic_error(map, weights = 1:2), error = TRUE)
  expect_snapshot(som_energy(map, data$test, weights = 1:2), error = TRUE)
  expect_snapshot(topographic_error(map, data$test, extra = 1), error = TRUE)
  kmap <- fit(model, as_kernel_matrix(tcrossprod(data$train)))
  expect_snapshot(topographic_error(kmap, tcrossprod(data$train)), error = TRUE)
  # Kaski and Lagus' error of a kernel map needs its kernel matrix
  lean_kernel <- fit(model, as_kernel_matrix(tcrossprod(data$train)),
    keep_data = FALSE
  )
  expect_error(
    kaski_lagus_error(lean_kernel),
    class = "yasomi_error_missing_data"
  )
})
