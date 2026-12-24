#' Collect the training report of a call
#'
#' @param expr a call with `verbose = TRUE`.
#' @returns The messages of class `"yasomi_message_training"`, as plain text.
#' @noRd
training_report <- function(expr) {
  messages <- character()
  withCallingHandlers(expr, yasomi_message_training = function(m) {
    messages <<- c(messages, cli::ansi_strip(conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  messages
}

for (type in c("numeric", "relational", "kernel")) {
  for (mode in c("continuous", "stepwise")) {
    test_that(paste("fit() reports its training:", type, mode), {
      data <- reference_data()
      model <- som_model(reference_grids()$hex, algorithm = som_batch(mode))
      typed <- reference_typed_data(type, data)
      expect_snapshot(map <- fit(model, typed, verbose = TRUE))
      expect_message(
        fit(model, typed, weights = data$weights, verbose = TRUE),
        class = "yasomi_message_training"
      )
    })
  }
}

test_that("fit() is silent without verbose", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  for (type in c("numeric", "relational", "kernel")) {
    expect_silent(fit(model, reference_typed_data(type, data)))
  }
})

test_that("fit() reports its training with Heskes' rule", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, assignment = "heskes")
  expect_snapshot(map <- fit(model, data$train, verbose = TRUE))
  raw <- update(model, normalised = FALSE, steps = 4)
  expect_snapshot(map <- fit(raw, data$train, verbose = TRUE))
})

test_that("the R loops report the training as the compiled one", {
  withr::local_seed(1)
  eq <- equivalence_data()
  rows <- sample(nrow(eq$X), eq$grid$size)
  coefs <- selection_matrix(rows, nrow(eq$X))
  for (mode in c("continuous", "stepwise")) {
    report <- function(data, init, cut = 1e-7) {
      model <- equivalence_model(eq, mode, init, cut = cut)
      training_report(fit(model, data, verbose = TRUE))
    }
    numeric <- report(eq$X, eq$X[rows, ], cut = 0)
    expect_equal(report(eq$D, coefs), numeric)
    expect_equal(report(eq$K, coefs), numeric)
  }
})

test_that("the R reference version reports its training", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, algorithm = som_batch("stepwise"))
  expect_equal(
    training_report(fit_som_r(model, data$train, verbose = TRUE)),
    training_report(fit(model, data$train, verbose = TRUE))
  )
})

test_that("fit() reports completed relational coefficients", {
  data <- reference_data()
  grid <- reference_grids()$hex
  coefs <- 2 * reference_prototypes("relational", grid, data)
  model <- som_model(grid, init = coefs)
  expect_snapshot(
    map <- fit(model, reference_typed_data("relational", data), verbose = TRUE)
  )
})

test_that("the k-means reports its iterations", {
  data <- reference_data()
  model <- kmeans_model(3, init = data$train[1:3, ])
  expect_snapshot(km <- fit(model, data$train, verbose = TRUE))
  kmodel <- kmeans_model(3, init = selection_matrix(1:3, nrow(data$train)))
  expect_snapshot(
    km <- fit(kmodel, reference_typed_data("kernel", data), verbose = TRUE)
  )
  expect_silent(fit(model, data$train))
})

test_that("the k-means warns when the partition is not stable", {
  data <- reference_data()
  model <- kmeans_model(3,
    init = data$train[1:3, ],
    algorithm = som_batch(max_iter = 1)
  )
  expect_snapshot(km <- fit(model, data$train))
  expect_snapshot(
    km <- suppressWarnings(fit(model, data$train, verbose = TRUE))
  )
  kmodel <- kmeans_model(3,
    init = selection_matrix(1:3, nrow(data$train)),
    algorithm = som_batch(max_iter = 2)
  )
  expect_warning(
    fit(kmodel, reference_typed_data("kernel", data)),
    class = "yasomi_warning_not_stable"
  )
  expect_warning(
    fit(kmodel, reference_typed_data("kernel", data), weights = data$weights),
    class = "yasomi_warning_not_stable"
  )
})

test_that("the k-means records the error of its final partition (#38)", {
  data <- reference_data()
  model <- kmeans_model(3,
    init = data$train[1:3, ],
    algorithm = som_batch(max_iter = 1)
  )
  km <- suppressWarnings(fit(model, data$train))
  expect_identical(nrow(km$trace), 2L)
  expect_equal(km$trace$error[2], quantisation_error(km))
  # the final partition is the assignment to the last prototypes
  expect_identical(
    km$cluster,
    as.integer(bmu(km$prototypes, data$train)$clusters)
  )
  for (max_iter in 1:2) {
    kmodel <- kmeans_model(3,
      init = selection_matrix(1:3, nrow(data$train)),
      algorithm = som_batch(max_iter = max_iter)
    )
    kkm <- suppressWarnings(fit(kmodel, reference_typed_data("kernel", data)))
    expect_identical(nrow(kkm$trace), max_iter + 1L)
    expect_equal(kkm$trace$error[max_iter + 1], quantisation_error(kkm))
  }
})

test_that("som_tune() reports the best configuration", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 5)
  expect_snapshot(tune <- som_tune(model, data$train,
    max_radius = c(2, 3), verbose = TRUE
  ))
  expect_silent(som_tune(model, data$train, max_radius = c(2, 3)))
})

test_that("fit() reports the radii left before a stable partition", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex,
    steps = 4, algorithm = som_batch("stepwise", max_iter = 2)
  )
  expect_snapshot(map <- fit(model, data$train, verbose = TRUE))
})

test_that("the training report shows the oscillations", {
  model <- som_model(reference_grids()$hex,
    steps = 2, algorithm = som_batch("stepwise")
  )
  # the relational and kernel loops stop a radius when the partition
  # oscillates between two states
  trace <- data.frame(
    step = c(1, 1, 1, 2, 2), radius = model$radii[c(1, 1, 1, 2, 2)],
    iteration = c(1:3, 1:2), error = c(3, 2, 2, 1.5, 1.5),
    stable = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    oscillating = c(FALSE, FALSE, TRUE, FALSE, FALSE)
  )
  expect_snapshot(report_training(trace, model))
})
