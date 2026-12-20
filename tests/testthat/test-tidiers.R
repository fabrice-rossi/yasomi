test_that("augment() adds the units and distances of the training data", {
  data <- reference_data()
  fit <- fit_reference_map("numeric")
  augmented <- augment(fit)
  expect_s3_class(augmented, "data.frame")
  expect_named(augmented, c(paste0("V", 1:4), ".unit", ".distance"))
  expect_identical(augmented$.unit, fit$unit)
  expect_equal(
    augmented$.distance,
    sqrt(rowSums((data$train - fit$prototypes[fit$unit, ])^2))
  )
  # with other columns, for the other variants
  frame <- data.frame(id = seq_len(nrow(data$train)))
  for (type in c("relational", "kernel")) {
    other <- augment(fit_reference_map(type), frame)
    expect_named(other, c("id", ".unit", ".distance"))
    expect_equal(other$.distance, augmented$.distance)
  }
})

test_that("augment() checks its data", {
  data <- reference_data()
  fit <- fit_reference_map("numeric")
  expect_error(augment(fit, data$test), class = "yasomi_error_dimension")
  expect_error(augment(fit, stats::dist(data$train)),
    class = "yasomi_error_unsupported"
  )
  expect_error(augment(fit, data$train, 2))
  nfit <- fit(som_model(reference_grids()$hex), data$train, keep_data = FALSE)
  kfit <- fit(som_model(reference_grids()$hex),
    as_kernel_matrix(tcrossprod(data$train)),
    keep_data = FALSE
  )
  expect_snapshot(error = TRUE, {
    augment(nfit)
    augment(fit_reference_map("relational"))
    augment(fit_reference_map("kernel"))
    augment(kfit, data$train)
  })
  expect_error(augment(nfit), class = "yasomi_error_missing_data")
  expect_error(augment(kfit, data$train), class = "yasomi_error_missing_data")
})

test_that("tidy() gives one row per unit", {
  fit <- fit_reference_map("numeric")
  grid <- fit$model$grid
  tidied <- tidy(fit)
  expect_named(tidied, c("unit", "grid_x", "grid_y", "size", paste0("V", 1:4)))
  expect_identical(tidied$unit, seq_len(grid$size))
  expect_equal(as.matrix(tidied[c("grid_x", "grid_y")]), grid$pts,
    ignore_attr = TRUE
  )
  expect_identical(tidied$size, tabulate(fit$unit, grid$size))
  expect_equal(as.matrix(tidied[paste0("V", 1:4)]), fit$prototypes,
    ignore_attr = TRUE
  )
  # no prototypes for the other variants
  expect_identical(tidy(fit_reference_map("relational")), tidied[1:4])
  # names of the variables
  data <- reference_data()
  train <- data.frame(size = data$train[, 1], other = data$train[, 2])
  named <- tidy(fit(som_model(som_grid(3, 2)), train))
  expect_named(named, c("unit", "grid_x", "grid_y", "size", "size.1", "other"))
})

test_that("tidy() and augment() undo the scaling of the map", {
  data <- reference_data()$train
  colnames(data) <- paste0("x", 1:4)
  unscaled <- function(map) {
    sweep(
      sweep(map$prototypes, 2, map$scaling$scale, "*"), 2,
      map$scaling$centre, "+"
    )
  }
  map <- fit(som_model(som_grid(3, 2), scaling = "unit_variance"), data)
  augmented <- augment(map)
  expect_equal(as.matrix(augmented[colnames(data)]), data, ignore_attr = TRUE)
  expect_equal(
    augmented$.distance, sqrt(rowSums((map$data - map$prototypes[map$unit, ])^2))
  )
  expect_equal(
    as.matrix(tidy(map)[colnames(data)]), unscaled(map),
    ignore_attr = TRUE
  )
  # the adaptive weights are folded into the scaling
  model <- som_model(som_grid(3, 2),
    scaling = "unit_variance", algorithm = som_batch(adaptive = TRUE)
  )
  adaptive <- fit(model, data)
  expect_equal(
    as.matrix(augment(adaptive)[colnames(data)]), data,
    ignore_attr = TRUE
  )
  expect_equal(
    as.matrix(tidy(adaptive)[colnames(data)]), unscaled(adaptive),
    ignore_attr = TRUE
  )
})

test_that("glance() gives the quality of the map", {
  fit <- fit_reference_map("numeric")
  glanced <- glance(fit)
  expect_named(glanced, c(
    "units", "observations", "empty_units", "quantisation_error",
    "topographic_error", "kaski_lagus_error", "energy"
  ))
  expect_identical(nrow(glanced), 1L)
  expect_identical(glanced$units, fit$model$grid$size)
  expect_identical(glanced$observations, length(fit$unit))
  expect_identical(
    glanced$empty_units,
    fit$model$grid$size - length(unique(fit$unit))
  )
  expect_identical(glanced$quantisation_error, quantisation_error(fit))
  expect_identical(glanced$kaski_lagus_error, kaski_lagus_error(fit))
  expect_identical(glanced$topographic_error, topographic_error(fit))
  expect_identical(glanced$energy, som_energy(fit))
  expect_equal(glance(fit_reference_map("relational")), glanced)
  nfit <- fit(som_model(reference_grids()$hex), reference_data()$train,
    keep_data = FALSE
  )
  glanced <- glance(nfit)
  expect_identical(glanced$kaski_lagus_error, NA_real_)
  expect_identical(glanced$topographic_error, NA_real_)
  expect_identical(glanced$energy, NA_real_)
})
