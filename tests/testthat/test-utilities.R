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

test_that("map_factor_to_unit() counts the levels by unit", {
  fit <- fit_reference_map("numeric")
  species <- datasets::iris$Species[seq(1, 150, by = 3)]
  counts <- map_factor_to_unit(fit, species)
  expect_equal(dim(counts), c(nrow(fit$prototypes), 3))
  expect_equal(colnames(counts), levels(species))
  expect_equal(rowSums(counts), as.numeric(table(factor(fit$unit,
    levels = seq_len(nrow(fit$prototypes))
  ))))
  expect_error(map_factor_to_unit(fit, as.character(species)), "must be a factor")
  expect_error(map_factor_to_unit(fit, species[-1]),
    class = "yasomi_error_dimension"
  )
})

test_that("colour_code() assigns data to a one dimensional map", {
  data <- reference_data()
  codes <- colour_code(data$train, 4)
  expect_length(codes, nrow(data$train))
  expect_true(all(codes %in% 1:4))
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
  kd <- as_kernel_matrix(stats::dist(data$train))
  expect_s3_class(kd, "kernel_matrix")
  centred <- scale(data$train, scale = FALSE)
  expect_equal(unclass(kd), tcrossprod(centred), ignore_attr = TRUE)
})

test_that("as_kernel_matrix() normalises kernels into cosines (#15)", {
  data <- reference_data()
  ## the cosine kernel of vectors is the Gram matrix of the unit vectors
  units <- data$train / sqrt(rowSums(data$train^2))
  K <- as_kernel_matrix(tcrossprod(data$train), cosine = TRUE)
  expect_s3_class(K, "kernel_matrix")
  expect_identical(class(K), c("kernel_matrix", "matrix", "array"))
  expect_equal(unclass(K), tcrossprod(units), ignore_attr = TRUE)
  ## the same for the centred observations, from their distances
  centred <- scale(data$train, scale = FALSE)
  centred <- centred / sqrt(rowSums(centred^2))
  kd <- as_kernel_matrix(stats::dist(data$train), cosine = TRUE)
  expect_equal(unclass(kd), tcrossprod(centred), ignore_attr = TRUE)
  ## a kernel matrix keeps a single class
  expect_identical(class(as_kernel_matrix(K)), class(K))
  expect_snapshot(as_kernel_matrix(diag(c(1, 0, 1)), cosine = TRUE),
    error = TRUE
  )
  expect_snapshot(as_kernel_matrix(diag(c(0, 0, 1)), cosine = TRUE),
    error = TRUE
  )
  expect_snapshot(as_kernel_matrix(diag(3), cosine = NA), error = TRUE)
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

## The distances of the compiled code are those of the R loop. R's sqrt()
## rounds twice on Windows with R 4.5 (the x87 code of mingw-w64): a root
## just below the midpoint of two doubles, such as that of 0.25 + 3 * 2^-54,
## goes one ulp up, whereas the compiled code rounds once. The distances
## are then compared to one ulp, element by element: a null distance must
## stay null (a relative error would divide 0 by 0).
expect_same_distances <- function(actual, expected,
                                  rounds_once = sqrt(0.25 + 3 * 2^-54) == 0.5 + 2^-53) {
  if (rounds_once) {
    expect_identical(actual, expected)
  } else {
    expect_identical(dimnames(actual), dimnames(expected))
    finite <- is.finite(expected)
    expect_identical(is.finite(actual), finite)
    expect_identical(actual[!finite], expected[!finite])
    expect_identical(ulp_differences(actual, expected), integer(0))
  }
}

## The finite distances that differ by more than one ulp (relative
## 2 * epsilon), as indices among the finite ones.
ulp_differences <- function(actual, expected) {
  finite <- is.finite(expected)
  error <- abs(actual - expected)[finite]
  which(error > 2 * .Machine$double.eps * abs(expected[finite]))
}

test_that("the comparison of distances to one ulp keeps null distances exact", {
  # the comparison of the platforms whose sqrt() rounds twice, run here
  points <- matrix(c(0, 3, 4, 0, 4, 3), 3)
  d <- cross_distances_r(points, points)
  expect_same_distances(cross_distances(points, points), d, rounds_once = FALSE)
  expect_same_distances(
    cross_distances(points[, 0], points[, 0]),
    cross_distances_r(points[, 0], points[, 0]),
    rounds_once = FALSE
  )
  expect_identical(ulp_differences(d * (1 + .Machine$double.eps), d), integer(0))
  moved <- d
  moved[2] <- d[2] * (1 + 4 * .Machine$double.eps)
  expect_identical(ulp_differences(moved, d), 2L)
  null <- d
  null[1] <- 1e-300
  expect_identical(ulp_differences(null, d), 1L)
})

test_that("cross_distances() gives the values and the names of the R loop (#169)", {
  withr::local_seed(34)
  x <- matrix(stats::rnorm(300), 60)
  y <- matrix(stats::rnorm(200), 40)
  expect_same_distances(cross_distances(x, y), cross_distances_r(x, y))
  rownames(x) <- paste0("a", 1:60)
  expect_same_distances(cross_distances(x, y), cross_distances_r(x, y))
  rownames(y) <- paste0("b", 1:40)
  x[sample(length(x), 30)] <- NA
  y[sample(length(y), 10)] <- NaN
  x[2, 3] <- Inf
  y[5, 3] <- Inf
  expect_same_distances(cross_distances(x, y), cross_distances_r(x, y))
  expect_same_distances(
    cross_distances(x[1, , drop = FALSE], y),
    cross_distances_r(x[1, , drop = FALSE], y)
  )
  expect_same_distances(cross_distances(x[0, ], y), cross_distances_r(x[0, ], y))
  expect_same_distances(
    cross_distances(x[, 0], y[, 0]), cross_distances_r(x[, 0], y[, 0])
  )
  integers <- matrix(sample(0:16, 640, replace = TRUE), 10)
  expect_same_distances(
    cross_distances(integers, integers[1:4, ]),
    cross_distances_r(integers, integers[1:4, ])
  )
  expect_same_distances(
    cross_distances(iris[1:20, 1:4], iris[30:50, 1:4]),
    cross_distances_r(iris[1:20, 1:4], iris[30:50, 1:4])
  )
  withr::local_options(yasomi.threads = 3)
  expect_same_distances(cross_distances(x, y), cross_distances_r(x, y))
  expect_error(
    cpp_cross_distances(x, y[, 1:2]),
    "different numbers of columns"
  )
})

test_that("as_kernel_matrix() corrects the spectrum of indefinite kernels (#65)", {
  raw <- as_kernel_matrix(eurodist)
  decomposition <- eigen(raw, symmetric = TRUE)
  values <- decomposition$values
  expect_lt(min(values), 0)
  rebuild <- function(v) {
    decomposition$vectors %*% (v * t(decomposition$vectors))
  }
  clipped <- as_kernel_matrix(eurodist, spectrum = "clip")
  expect_s3_class(clipped, "kernel_matrix")
  expect_equal(unclass(clipped), rebuild(pmax(values, 0)), ignore_attr = TRUE)
  expect_true(isSymmetric(unclass(clipped)))
  flipped <- as_kernel_matrix(eurodist, spectrum = "flip")
  expect_equal(unclass(flipped), rebuild(abs(values)), ignore_attr = TRUE)
  shifted <- as_kernel_matrix(eurodist, spectrum = "shift")
  shift <- -min(values)
  expect_equal(unclass(shifted), unclass(raw) + diag(shift, 21),
    ignore_attr = TRUE
  )
  # an additive constant on the squared dissimilarities
  expect_equal(c(as.dist(shifted))^2, c(eurodist)^2 + 2 * shift)
  for (corrected in list(clipped, flipped, shifted)) {
    expect_gt(min(eigen(corrected, only.values = TRUE)$values), -1e-6)
  }
  # the matrix method, before the cosine normalisation
  expect_equal(
    as_kernel_matrix(unclass(raw), spectrum = "clip", cosine = TRUE),
    as_kernel_matrix(unclass(clipped), cosine = TRUE)
  )
  # Euclidean distances are left unchanged
  euclidean <- dist(scale(iris[1:4]))
  for (spectrum in c("clip", "flip", "shift")) {
    expect_equal(
      as_kernel_matrix(euclidean, spectrum = spectrum),
      as_kernel_matrix(euclidean)
    )
  }
  # the kernel SOM of the corrected kernel has no negative distances
  model <- som_model(som_grid(3, 2))
  expect_no_warning(fit(model, clipped))
  expect_snapshot(as_kernel_matrix(eurodist, spectrum = "square"),
    error = TRUE
  )
})
