test_that("mapToUnit() splits values by unit", {
  fit <- fit_reference_map("numeric")
  data <- reference_data()
  by_unit <- mapToUnit(fit, data$train[, 1])
  expect_length(by_unit, nrow(fit$prototypes))
  for (i in seq_along(by_unit)) {
    expect_equal(by_unit[[i]], data$train[fit$classif == i, 1])
  }
  rows_by_unit <- mapToUnit(fit, data$train)
  expect_equal(rows_by_unit[[1]], data$train[fit$classif == 1, ])
  expect_error(mapToUnit(fit, 1:3), class = "yasomi_error_dimension")
})

test_that("mapFactorToUnit() counts the levels by unit", {
  fit <- fit_reference_map("numeric")
  species <- datasets::iris$Species[seq(1, 150, by = 3)]
  counts <- mapFactorToUnit(fit, species)
  expect_equal(dim(counts), c(nrow(fit$prototypes), 3))
  expect_equal(colnames(counts), levels(species))
  expect_equal(rowSums(counts), as.numeric(table(factor(fit$classif,
    levels = seq_len(nrow(fit$prototypes))
  ))))
  expect_error(mapFactorToUnit(fit, as.character(species)), "must be a factor")
})

test_that("colorCode() assigns data to a one dimensional map", {
  data <- reference_data()
  codes <- colorCode(data$train, 4)
  expect_length(codes, nrow(data$train))
  expect_true(all(codes %in% 1:4))
})

test_that("grid2lines() lays the prototypes along the grid lines", {
  for (grid in names(reference_grids())) {
    fit <- fit_reference_map("numeric", grid = grid)
    lines <- grid2lines(fit)
    expect_equal(ncol(lines), ncol(fit$prototypes))
    # every prototype appears on the lines, separated by NA rows
    kept <- lines[stats::complete.cases(lines), ]
    expect_true(all(apply(fit$prototypes, 1, function(p) {
      any(apply(kept, 1, function(q) isTRUE(all.equal(p, q, check.attributes = FALSE))))
    })))
    expect_true(anyNA(lines))
  }
  fit <- fit_reference_map("numeric")
  expect_error(grid2lines(fit, fit$prototypes[-1, ]), class = "yasomi_error_dimension")
  expect_warning(grid2lines(fit_reference_map("relational")),
    class = "yasomi_warning_not_coordinates"
  )
})

test_that("as.kernelmatrix() converts Gram matrices and distances", {
  data <- reference_data()
  K <- as.kernelmatrix(tcrossprod(data$train))
  expect_s3_class(K, "kernelmatrix")
  expect_error(as.kernelmatrix(data$train), "symmetric")
  # the distances induced by the kernel are the Euclidean distances
  expect_equal(as.matrix(as.dist.kernelmatrix(K)),
    as.matrix(stats::dist(data$train)),
    ignore_attr = TRUE
  )
  # double centring of the squared distances gives the centred Gram matrix
  Kd <- as.kernelmatrix(stats::dist(data$train))
  expect_s3_class(Kd, "kernelmatrix")
  centred <- scale(data$train, scale = FALSE)
  expect_equal(unclass(Kd), tcrossprod(centred), ignore_attr = TRUE)
})

test_that("as.dist() dispatches on kernel matrices", {
  skip("as.dist() methods are never dispatched (#31)")
  data <- reference_data()
  K <- as.kernelmatrix(tcrossprod(data$train))
  expect_equal(as.matrix(as.dist(K)), as.matrix(stats::dist(data$train)),
    ignore_attr = TRUE
  )
})
