tune_reference <- function(...) {
  data <- reference_data()
  grid <- reference_grids()$hex
  control <- som.tunecontrol(grid, nradii = 3, innernradii = 10, ...)
  list(
    tune = som.tune(data$train, grid, control = control),
    data = data, grid = grid, control = control
  )
}

test_that("som.tune() evaluates every configuration", {
  res <- tune_reference(kernel = c("gaussian", "linear"))
  tune <- res$tune
  expect_s3_class(tune, "somtune")
  expect_length(tune$errors, 6)
  expect_equal(tune$kernel, rep(c("gaussian", "linear"), each = 3))
  expect_equal(tune$radii, rep(res$control$radii, 2))
  expect_equal(tune$dimensions, c("Initial radius", "Kernel"))
  expect_true(tune$isquant)
  expect_equal(tune$quantisation, tune$errors)
  expect_equal(tune$best.index, which.min(tune$errors))
  expect_equal(error.quantisation(tune$best.som), min(tune$errors))
  # each configuration is a batchsom() fit from the PCA initialisation
  init <- sominit.pca(res$data$train, res$grid)$prototypes
  for (i in seq_along(tune$errors)) {
    fit <- batchsom(res$data$train, res$grid,
      prototypes = init,
      max.radius = tune$radii[i], steps = 10, max.iter = 75,
      kernel = tune$kernel[i], decrease = tune$annealing[i]
    )
    expect_equal(tune$errors[i], error.quantisation(fit))
  }
})

test_that("som.tune() accepts another criterion", {
  res <- tune_reference(criterion = error.kaskilagus)
  tune <- res$tune
  expect_false(tune$isquant)
  expect_equal(tune$errors[tune$best.index], error.kaskilagus(tune$best.som))
  expect_equal(tune$quantisation[tune$best.index], error.quantisation(tune$best.som))
})

test_that("som.tune() uses the assignment rule", {
  skip("som.tune() ignores the assignment rule (#30)")
  res <- tune_reference(assignment = "heskes")
  init <- sominit.pca(res$data$train, res$grid)$prototypes
  fit <- batchsom(res$data$train, res$grid,
    prototypes = init, assignment = "heskes",
    max.radius = res$tune$radii[1], steps = 10, max.iter = 75
  )
  expect_equal(res$tune$errors[1], error.quantisation(fit))
})

test_that("som.tune() tunes several initialisation methods", {
  skip("som.tune() fails with several initialisation methods (#39)")
  set.seed(1)
  res <- tune_reference(init = c("pca", "random"), ninit = 2)
  expect_length(res$tune$errors, 9)
  expect_false(anyNA(res$tune$errors))
  expect_equal(res$tune$init, rep(c("pca", "random"), c(3, 6)))
})

test_that("som.tunecontrol() warns about repeated PCA initialisations", {
  grid <- reference_grids()$hex
  expect_warning(som.tunecontrol(grid, ninit = 2), "deterministic")
})

test_that("print() describes the tuning results", {
  res <- tune_reference(kernel = c("gaussian", "linear"))
  expect_snapshot(print(res$tune))
})
