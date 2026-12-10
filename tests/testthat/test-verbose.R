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
    test_that(paste("batchsom() reports its training:", type, mode), {
      data <- reference_data()
      grid <- reference_grids()$hex
      typed <- reference_typed_data(type, data)
      expect_snapshot(fit <- batchsom(typed, grid, mode = mode, verbose = TRUE))
      expect_message(
        batchsom(typed, grid,
          mode = mode, weights = data$weights,
          verbose = TRUE
        ),
        class = "yasomi_message_training"
      )
    })
  }
}

test_that("batchsom() is silent without verbose", {
  data <- reference_data()
  grid <- reference_grids()$hex
  for (type in c("numeric", "relational", "kernel")) {
    expect_silent(batchsom(reference_typed_data(type, data), grid))
  }
})

test_that("batchsom() reports its training with Heskes' rule", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_snapshot(fit <- batchsom(data$train, grid,
    assignment = "heskes",
    verbose = TRUE
  ))
})

test_that("the R loops report the training as the compiled one", {
  withr::local_seed(1)
  eq <- equivalence_data()
  rows <- sample(nrow(eq$X), eq$grid$size)
  coefs <- selection_matrix(rows, nrow(eq$X))
  for (mode in c("continuous", "stepwise")) {
    fit_with <- function(data, prototypes, ...) {
      training_report(batchsom(data, eq$grid,
        prototypes = prototypes, max.radius = eq$max_radius,
        steps = eq$steps, mode = mode, verbose = TRUE, ...
      ))
    }
    numeric <- fit_with(eq$X, eq$X[rows, ], cut = 0)
    relational <- fit_with(eq$D, coefs)
    kernel <- fit_with(eq$K, coefs)
    expect_equal(relational, numeric)
    expect_equal(kernel, numeric)
  }
})

test_that("the R reference versions report their training", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_equal(
    training_report(batchsom_R(data$train, grid,
      mode = "stepwise",
      verbose = TRUE
    )),
    training_report(batchsom(data$train, grid,
      mode = "stepwise",
      verbose = TRUE
    ))
  )
  expect_message(
    relationalsom.lowlevel.R(grid, as.matrix(dist(data$train))^2,
      selection_matrix(1:12, nrow(data$train)),
      assignment = "single", radii = c(2, 1, 0), weights = NULL,
      maxiter = 10, kernel = kernel.gaussian, normalised = TRUE, cut = 0,
      verbose = TRUE, extended = FALSE
    ),
    class = "yasomi_message_training"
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
