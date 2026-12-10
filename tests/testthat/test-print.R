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
  expect_equal(quantisation_error(km), km$errors[length(km$errors)])
  expect_snapshot(print(km))
  kkm <- batchkmeans(reference_typed_data("kernel", data), 3,
    prototypes = selection_matrix(c(1, 20, 40), nrow(data$train))
  )
  expect_snapshot(print(kkm))
  expect_output(expect_invisible(print(km)))
})

test_that("summary() of a map returns its description", {
  fit <- fit_reference_map("numeric")
  sfit <- summary(fit)
  expect_s3_class(sfit, "summary_som_fit")
  expect_equal(sfit$error, fit$trace$error[nrow(fit$trace)])
  expect_equal(sfit$n, nrow(reference_data()$train))
  expect_equal(sfit$empty, sum(table(factor(fit$unit, 1:12)) == 0))
  expect_output(expect_invisible(print(fit)))
  expect_output(expect_invisible(print(sfit)))
})
