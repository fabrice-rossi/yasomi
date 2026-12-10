predict_training <- function(fit, type) {
  data <- reference_data()
  switch(type,
    numeric = predict(fit, data$train),
    relational = predict(fit, proxy::dist(data$train, data$train)),
    kernel = predict(fit, tcrossprod(data$train), rowSums(data$train^2))
  )
}

for (type in c("numeric", "relational", "kernel")) {
  test_that(paste("predict() on the training data gives the fitted map:", type), {
    fit <- fit_reference_map(type)
    pred <- predict_training(fit, type)
    expect_equal(pred$classif, fit$classif, ignore_attr = TRUE)
    expect_equal(pred$error, error.quantisation(fit))
  })
}

test_that("the quantisation error is the last training error", {
  for (type in c("numeric", "relational", "kernel")) {
    fit <- fit_reference_map(type)
    expect_equal(error.quantisation(fit), fit$errors[length(fit$errors)])
  }
})

test_that("the quality measures of the variants agree on new data", {
  data <- reference_data()
  fits <- lapply(
    c(numeric = "numeric", relational = "relational", kernel = "kernel"),
    fit_reference_map
  )
  new <- lapply(names(fits), reference_newdata)
  names(new) <- names(fits)
  quant <- mapply(function(fit, nd) {
    do.call(error.quantisation, c(list(fit), nd))
  }, fits, new)
  kl <- mapply(function(fit, nd) {
    do.call(error.kaskilagus, c(list(fit), nd))
  }, fits, new)
  expect_equal(quant[["relational"]], quant[["numeric"]])
  expect_equal(quant[["kernel"]], quant[["numeric"]])
  skip("the Kaski-Lagus error of new data is wrong for relational and kernel SOMs (#28)")
  expect_equal(kl[["relational"]], kl[["numeric"]])
  expect_equal(kl[["kernel"]], kl[["numeric"]])
})

test_that("predict() and the quality measures check their arguments", {
  fit <- fit_reference_map("relational")
  expect_error(predict(fit, reference_data()$test), "crossdist")
  kfit <- fit_reference_map("kernel")
  data <- reference_data()
  expect_error(
    predict(kfit, tcrossprod(data$train, data$test), 1:3),
    "incompatible"
  )
  nfit <- fit_reference_map("numeric")
  expect_error(predict(nfit, data$test[, 1:2]), "different dimensions")
  expect_error(error.quantisation(unclass(nfit)))
})

test_that("prototype distances agree between the variants", {
  fits <- lapply(
    c(numeric = "numeric", relational = "relational", kernel = "kernel"),
    fit_reference_map
  )
  pd <- lapply(fits, function(fit) as.matrix(prototype.distances(fit)))
  expect_equal(pd$relational, pd$numeric)
  expect_equal(pd$kernel, pd$numeric)
  # the full distances between prototypes
  expect_equal(as.matrix(fits$relational), as.matrix(fits$numeric),
    ignore_attr = TRUE
  )
})

test_that("as.matrix() gives the distances between kernel prototypes", {
  skip("as.matrix() on a kernel SOM gives NaN on the diagonal (#29)")
  fits <- lapply(c(numeric = "numeric", kernel = "kernel"), fit_reference_map)
  expect_equal(as.matrix(fits$kernel), as.matrix(fits$numeric),
    ignore_attr = TRUE
  )
})

test_that("distance.grid() interpolates the prototype distances", {
  fit <- fit_reference_map("numeric")
  dg <- distance.grid(prototype.distances(fit))
  expect_named(dg, c("x", "y", "z"))
  expect_equal(dim(dg$z), c(length(dg$x), length(dg$y)))
  expect_false(anyNA(dg$z))
  full <- distance.grid(prototype.distances(fit), mode = "full")
  expect_named(full, c("x", "y", "z"))
})
