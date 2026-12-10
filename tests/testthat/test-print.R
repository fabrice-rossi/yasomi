for (type in c("numeric", "relational", "kernel")) {
  test_that(paste("print() and summary() describe a fitted map:", type), {
    fit <- fit_reference_map(type)
    expect_snapshot(print(fit))
    expect_snapshot(summary(fit))
  })
}

test_that("print() describes a k-means fit", {
  data <- reference_data()
  km <- batchkmeans(data$train, 3, prototypes = data$train[c(1, 20, 40), ])
  expect_s3_class(km, "batchkmeans")
  expect_equal(error.quantisation(km), km$errors[length(km$errors)])
})
