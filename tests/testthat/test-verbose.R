# The verbose output is replaced by cli messages in phase 4 (#7): for now,
# only check that every variant reports its progress.

for (type in c("numeric", "relational", "kernel")) {
  for (mode in c("continuous", "stepwise")) {
    test_that(paste("batchsom() reports its progress:", type, mode), {
      data <- reference_data()
      grid <- reference_grids()$hex
      typed <- reference_typed_data(type, data)
      expect_output(batchsom(typed, grid, mode = mode, verbose = TRUE))
      expect_output(batchsom(typed, grid,
        mode = mode, weights = data$weights,
        verbose = TRUE
      ))
    })
  }
}

test_that("batchsom() reports its progress with Heskes' rule", {
  data <- reference_data()
  grid <- reference_grids()$hex
  for (kernel in c("gaussian", "linear", "zeroone")) {
    expect_output(batchsom(data$train, grid,
      assignment = "heskes",
      kernel = kernel, verbose = TRUE
    ))
  }
})

test_that("batchkmeans() and som.tune() report their progress", {
  data <- reference_data()
  grid <- reference_grids()$hex
  expect_output(batchkmeans(data$train, 3,
    prototypes = data$train[1:3, ],
    verbose = TRUE
  ))
  expect_output(batchkmeans(reference_typed_data("kernel", data), 3,
    prototypes = selection_matrix(1:3, nrow(data$train)), verbose = TRUE
  ))
  expect_output(som.tune(data$train, grid,
    control = som.tunecontrol(grid, nradii = 2, innernradii = 5),
    verbose = TRUE
  ))
})
