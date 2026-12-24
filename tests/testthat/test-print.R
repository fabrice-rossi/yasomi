for (type in c("numeric", "relational", "kernel")) {
  test_that(paste("print() and summary() describe a fitted map:", type), {
    fit <- fit_reference_map(type)
    expect_snapshot(print(fit))
    expect_snapshot(summary(fit))
  })
}

test_that("print() describes a k-means specification and fit", {
  data <- reference_data()
  model <- kmeans_model(3, init = data$train[c(1, 20, 40), ])
  expect_snapshot(print(model))
  expect_snapshot(print(kmeans_model(4, algorithm = som_batch(max_iter = 10))))
  expect_output(expect_invisible(print(model)))
  km <- fit(model, data$train)
  expect_s3_class(km, c("kmeans_numeric", "kmeans_fit"))
  expect_equal(quantisation_error(km), km$trace$error[nrow(km$trace)])
  expect_snapshot(print(km))
  kkm <- fit(
    kmeans_model(3, init = selection_matrix(c(1, 20, 40), nrow(data$train))),
    reference_typed_data("kernel", data)
  )
  expect_s3_class(kkm, c("kmeans_kernel", "kmeans_fit"))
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
