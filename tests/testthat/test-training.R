# The prototypes of the training and the quality along the training (#21).

test_that("the history holds the prototypes of each assignment", {
  data <- reference_data()
  for (type in c("numeric", "relational", "kernel")) {
    for (annealing in c("continuous", "stepwise")) {
      plain <- fit_reference_map(type, mode = annealing)
      expect_null(plain$history)
      map <- fit(plain$model, reference_typed_data(type, data),
        keep_history = TRUE
      )
      expect_equal(map$prototypes, plain$prototypes)
      history <- map$history
      expect_identical(
        dim(history),
        c(dim(map$prototypes), nrow(map$trace))
      )
      # the last assignment uses the final prototypes
      expect_equal(history[, , nrow(map$trace)], map$prototypes,
        ignore_attr = TRUE
      )
      if (type == "numeric") {
        expect_identical(dimnames(history)[[2]], colnames(map$prototypes))
      }
    }
  }
  # the first assignment uses the initial prototypes
  init <- reference_prototypes("numeric", reference_grids()$hex, data)
  map <- fit(som_model(reference_grids()$hex, init = som_init_given(init)),
    data$train,
    keep_history = TRUE
  )
  expect_equal(map$history[, , 1], init, ignore_attr = TRUE)
})

test_that("the histories of the three types of data agree", {
  withr::local_seed(31)
  d <- equivalence_data()
  rows <- sample(nrow(d$X), d$grid$size)
  for (annealing in c("continuous", "stepwise")) {
    ref <- fit(equivalence_model(d, annealing, d$X[rows, ], cut = 0), d$X,
      weights = d$weights, keep_history = TRUE
    )
    model <- equivalence_model(
      d, annealing,
      selection_matrix(rows, nrow(d$X))
    )
    for (data in list(d$D, d$K)) {
      map <- fit(model, data, weights = d$weights, keep_history = TRUE)
      expect_identical(dim(map$history)[3], dim(ref$history)[3])
      for (k in seq_len(dim(ref$history)[3])) {
        expect_equal(map$history[, , k] %*% d$X, ref$history[, , k],
          ignore_attr = TRUE
        )
      }
      expect_equal(
        training_quality(map)[-1],
        training_quality(ref)[-1]
      )
      # the spread of the prototypes in the feature space (#75)
      expect_equal(
        training_quality(map, "spread")[-1],
        training_quality(ref, "spread")[-1]
      )
    }
  }
})

test_that("training_quality() gives the measures of each assignment", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex, algorithm = som_batch("stepwise")),
    data$train,
    weights = data$weights, keep_history = TRUE
  )
  quality <- training_quality(map)
  expect_s3_class(quality, c("som_training", "data.frame"))
  expect_named(quality, c(
    "assignment", "step", "radius", "iteration", "stable",
    "quantisation_error", "topographic_error", "kaski_lagus_error", "energy"
  ))
  n <- nrow(map$trace)
  expect_identical(quality$assignment, seq_len(n))
  expect_equal(quality[2:5], map$trace[c("step", "radius", "iteration", "stable")],
    ignore_attr = TRUE
  )
  expect_identical(quality$quantisation_error, map$trace$error)
  # the last assignment uses the final prototypes
  expect_equal(quality$topographic_error[n], topographic_error(map))
  expect_equal(quality$kaski_lagus_error[n], kaski_lagus_error(map))
  expect_equal(
    quality$energy[n],
    som_energy(map, radius = map$trace$radius[n])
  )
  # an intermediate assignment
  k <- 3
  step_map <- map
  step_map$prototypes[] <- map$history[, , k]
  expect_equal(quality$topographic_error[k], topographic_error(step_map))
  expect_equal(
    quality$energy[k],
    som_energy(step_map, radius = map$trace$radius[k])
  )
  # a selection of measures, in the order of the measures
  some <- training_quality(map, c("energy", "quantisation", "energy"))
  expect_named(some, c(
    "assignment", "step", "radius", "iteration", "stable",
    "energy", "quantisation_error"
  ))
  expect_identical(some$energy, quality$energy)
  # without the history, the quantisation error only
  plain <- fit(map$model, data$train)
  expect_named(training_quality(plain), names(quality)[1:6])
  # the spread of the prototypes, on request (#75)
  spread <- training_quality(map, "spread")$spread
  naive <- apply(map$history, 3, function(prototypes) {
    sqrt(mean(rowSums(sweep(prototypes, 2, colMeans(prototypes))^2)))
  })
  expect_equal(spread, naive)
  # it needs the prototypes of vector data only
  lean <- fit(map$model, data$train,
    weights = data$weights, keep_data = FALSE, keep_history = TRUE
  )
  expect_equal(training_quality(lean, "spread")$spread, spread)
})

test_that("training_quality() can count the diagonal units (#114)", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$rect, algorithm = som_batch("stepwise")),
    data$train,
    keep_history = TRUE
  )
  measures <- c("topographic_error", "kaski_lagus_error")
  direct <- training_quality(map, measures)
  diagonal <- training_quality(map, measures, diagonals = TRUE)
  n <- nrow(map$trace)
  expect_equal(direct$topographic_error[n], topographic_error(map))
  expect_equal(
    diagonal$topographic_error[n],
    topographic_error(map, diagonals = TRUE)
  )
  expect_equal(
    diagonal$kaski_lagus_error[n],
    kaski_lagus_error(map, diagonals = TRUE)
  )
  # the diagonals shorten the paths
  expect_true(all(diagonal$kaski_lagus_error <= direct$kaski_lagus_error))
  expect_true(any(diagonal$kaski_lagus_error < direct$kaski_lagus_error))
  expect_error(training_quality(map, diagonals = NA), "TRUE.*FALSE")
})

test_that("training_quality() checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  plain <- fit(model, data$train)
  expect_snapshot(training_quality(plain, "energy"), error = TRUE)
  lean <- fit(model, data$train, keep_data = FALSE, keep_history = TRUE)
  expect_snapshot(training_quality(lean), error = TRUE)
  expect_snapshot(training_quality(plain, "kaski"), error = TRUE)
  expect_snapshot(training_quality(plain, "distortion"), error = TRUE)
  expect_snapshot(training_quality(list()), error = TRUE)
  expect_snapshot(fit(model, data$train, keep_history = NA), error = TRUE)
})

test_that("fortify() gives the quality along the training", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train, keep_history = TRUE)
  quality <- training_quality(map)
  displayed <- ggplot2::fortify(quality)
  expect_identical(
    levels(ggplot2::fortify(training_quality(map, "spread"))$measure),
    c("radius", "spread")
  )
  n <- nrow(quality)
  expect_named(displayed, c(
    "assignment", "step", "iteration", "stable", "measure", "value"
  ))
  expect_identical(levels(displayed$measure), c(
    "radius", "quantisation error", "topographic error",
    "Kaski-Lagus error", "energy"
  ))
  expect_identical(nrow(displayed), 5L * n)
  expect_equal(
    displayed$value,
    c(
      quality$radius, quality$quantisation_error, quality$topographic_error,
      quality$kaski_lagus_error, quality$energy
    )
  )
  expect_equal(ggplot2::fortify(map, type = "training"), displayed)
  plain <- ggplot2::fortify(fit(map$model, data$train), type = "training")
  expect_identical(
    levels(plain$measure),
    c("radius", "quantisation error")
  )
  expect_snapshot(ggplot2::autoplot(quality, colour = "red"), error = TRUE)
  expect_warning(
    ggplot2::fortify(map, type = "training", fill = 1:12),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("the quality along the training is drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  data <- reference_data()
  model <- som_model(reference_grids()$hex, algorithm = som_batch("stepwise"))
  map <- fit(model, data$train, keep_history = TRUE)
  vdiffr::expect_doppelganger(
    "training quality",
    ggplot2::autoplot(training_quality(map))
  )
  vdiffr::expect_doppelganger(
    "training trace",
    ggplot2::autoplot(fit(model, data$train), type = "training")
  )
})
