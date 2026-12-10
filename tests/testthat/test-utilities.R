test_that("split_by_unit() splits values by unit", {
  fit <- fit_reference_map("numeric")
  data <- reference_data()
  by_unit <- split_by_unit(fit, data$train[, 1])
  expect_length(by_unit, nrow(fit$prototypes))
  for (i in seq_along(by_unit)) {
    expect_equal(by_unit[[i]], data$train[fit$unit == i, 1])
  }
  rows_by_unit <- split_by_unit(fit, data$train)
  expect_equal(rows_by_unit[[1]], data$train[fit$unit == 1, ])
  expect_error(split_by_unit(fit, 1:3), class = "yasomi_error_dimension")
})

test_that("mapFactorToUnit() counts the levels by unit", {
  fit <- fit_reference_map("numeric")
  species <- datasets::iris$Species[seq(1, 150, by = 3)]
  counts <- mapFactorToUnit(fit, species)
  expect_equal(dim(counts), c(nrow(fit$prototypes), 3))
  expect_equal(colnames(counts), levels(species))
  expect_equal(rowSums(counts), as.numeric(table(factor(fit$unit,
    levels = seq_len(nrow(fit$prototypes))
  ))))
  expect_error(mapFactorToUnit(fit, as.character(species)), "must be a factor")
})

test_that("colour_code() assigns data to a one dimensional map", {
  data <- reference_data()
  codes <- colour_code(data$train, 4)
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

test_that("as_kernel_matrix() converts Gram matrices and distances", {
  data <- reference_data()
  K <- as_kernel_matrix(tcrossprod(data$train))
  expect_s3_class(K, "kernel_matrix")
  expect_error(as_kernel_matrix(data$train), "symmetric")
  # the distances induced by the kernel are the Euclidean distances
  expect_equal(as.matrix(as.dist.kernel_matrix(K)),
    as.matrix(stats::dist(data$train)),
    ignore_attr = TRUE
  )
  # double centring of the squared distances gives the centred Gram matrix
  Kd <- as_kernel_matrix(stats::dist(data$train))
  expect_s3_class(Kd, "kernel_matrix")
  centred <- scale(data$train, scale = FALSE)
  expect_equal(unclass(Kd), tcrossprod(centred), ignore_attr = TRUE)
})

test_that("as.dist() dispatches on kernel matrices (#31)", {
  data <- reference_data()
  K <- as_kernel_matrix(tcrossprod(data$train))
  expect_equal(as.matrix(as.dist(K)), as.matrix(stats::dist(data$train)),
    ignore_attr = TRUE
  )
  expect_true(attr(as.dist(K, diag = TRUE), "Diag"))
})

test_that("cross_distances() computes the distances between two sets", {
  data <- reference_data()
  full <- as.matrix(stats::dist(rbind(data$train, data$test)))
  n <- nrow(data$train)
  expect_equal(
    cross_distances(data$train, data$test),
    full[seq_len(n), n + seq_len(nrow(data$test))],
    ignore_attr = TRUE
  )
})

test_that("split_on_prefix() splits the arguments on their prefix", {
  args <- list(grid_border = "red", lwd = 2, gridlines = 1, my_grid_col = 3)
  expect_identical(
    split_on_prefix("grid", args),
    list(
      with.prefix = list(border = "red"),
      others = list(lwd = 2, gridlines = 1, my_grid_col = 3)
    )
  )
  expect_identical(
    split_on_prefix("grid", list(lwd = 2)),
    list(with.prefix = NULL, others = list(lwd = 2))
  )
})
