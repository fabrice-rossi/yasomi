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
    training_report(fit_som_R(model, data$train, verbose = TRUE)),
    training_report(fit(model, data$train, verbose = TRUE))
  )
})

test_that("fit() reports the extended relational formula", {
  data <- reference_data()
  grid <- reference_grids()$hex
  coefs <- 2 * reference_prototypes("relational", grid, data)
  model <- som_model(grid, init = coefs)
  expect_snapshot(
    map <- fit(model, reference_typed_data("relational", data), verbose = TRUE)
  )
})

test_that("batchkmeans() reports its iterations", {
  data <- reference_data()
  expect_snapshot(km <- batchkmeans(data$train, 3,
    prototypes = data$train[1:3, ],
    verbose = TRUE
  ))
  expect_snapshot(km <- batchkmeans(reference_typed_data("kernel", data), 3,
    prototypes = selection_matrix(1:3, nrow(data$train)), verbose = TRUE
  ))
  expect_silent(batchkmeans(data$train, 3, prototypes = data$train[1:3, ]))
})

test_that("batchkmeans() warns when the partition is not stable", {
  data <- reference_data()
  expect_snapshot(km <- batchkmeans(data$train, 3,
    prototypes = data$train[1:3, ], max.iter = 1
  ))
  expect_warning(
    batchkmeans(reference_typed_data("kernel", data), 3,
      prototypes = selection_matrix(1:3, nrow(data$train)), max.iter = 2
    ),
    class = "yasomi_warning_not_stable"
  )
})

test_that("batchkmeans() records the error of its final partition", {
  skip("batchkmeans() drops the final error when it does not converge (#38)")
  data <- reference_data()
  km <- suppressWarnings(batchkmeans(data$train, 3,
    prototypes = data$train[1:3, ], max.iter = 1
  ))
  expect_length(km$errors, 2)
  expect_equal(km$errors[2], error.quantisation(km))
})

test_that("som.tune() reports the best configuration", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_snapshot(tune <- som.tune(data$train, grid,
    control = som.tunecontrol(grid, nradii = 2, innernradii = 5),
    verbose = TRUE
  ))
  expect_silent(som.tune(data$train, grid,
    control = som.tunecontrol(grid, nradii = 2, innernradii = 5)
  ))
})
