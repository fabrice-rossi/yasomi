# Sparse data of documents on five topics: each document has 8 of the 10
# core terms of its topic and 3 terms at random, so that the four axes of
# the topics stand out from the others.
topic_documents <- function(n = 200, p = 400, topics = 5) {
  withr::local_seed(42)
  topic <- rep(seq_len(topics), length.out = n)
  terms <- split(seq_len(p), rep(seq_len(topics), length.out = p))
  rows <- integer(0)
  columns <- integer(0)
  for (i in seq_len(n)) {
    chosen <- unique(c(sample(terms[[topic[i]]][1:10], 8), sample(p, 3)))
    rows <- c(rows, rep(i, length(chosen)))
    columns <- c(columns, chosen)
  }
  Matrix::sparseMatrix(
    i = rows, j = columns, x = stats::rexp(length(rows)), dims = c(n, p),
    dimnames = list(paste0("d", seq_len(n)), paste0("t", seq_len(p)))
  )
}

test_that("the principal coordinates are those of prcomp() (#67)", {
  X <- scale(as.matrix(iris[1:4]))
  for (rank in 1:4) {
    reduction <- reduced_data(X, rank = rank)
    pca <- prcomp(X, rank. = rank)
    oriented <- orient_axes(pca$x, pca$x)
    expect_equal(reduction$coordinates, oriented, ignore_attr = TRUE)
    expect_equal(
      reduction$rotation, orient_axes(pca$rotation, pca$x),
      ignore_attr = TRUE
    )
    expect_equal(reduction$sdev, pca$sdev[seq_len(rank)])
    expect_equal(reduction$centre, colMeans(X))
    expect_equal(reduction$variance, sum(pca$sdev^2))
    expect_identical(
      dimnames(reduction$coordinates),
      list(NULL, paste0("axis_", seq_len(rank)))
    )
    expect_identical(rownames(reduction$rotation), colnames(X))
    expect_identical(names(reduction$centre), colnames(X))
  }
  # a data frame
  expect_equal(reduced_data(iris[1:4], 2), reduced_data(as.matrix(iris[1:4]), 2))
})

test_that("the exact principal coordinates are those of prcomp()", {
  # more variables than observations: the dual form
  wide <- withr::with_seed(1, matrix(stats::rnorm(30 * 200), 30))
  pca <- prcomp(wide, rank. = 10)
  for (method in c("auto", "exact")) {
    reduction <- reduced_data(wide, rank = 10, method = method)
    expect_equal(reduction$sdev, pca$sdev[1:10])
    expect_equal(reduction$coordinates, orient_axes(pca$x, pca$x),
      ignore_attr = TRUE
    )
    expect_equal(reduction$rotation, orient_axes(pca$rotation, pca$x),
      ignore_attr = TRUE
    )
  }
  # all the axes of the dual form, but the null one
  expect_identical(ncol(reduced_data(wide, rank = 50)$coordinates), 29L)
  # the randomised axes of a flat spectrum are only approximate
  randomised <- reduced_data(wide, rank = 10, method = "randomised")
  expect_gt(max(abs(randomised$sdev - pca$sdev[1:10])), 1e-3)
})

test_that("the share of the variance chooses the coordinates", {
  X <- scale(as.matrix(iris[1:4]))
  variances <- prcomp(X)$sdev^2
  held <- cumsum(variances) / sum(variances)
  for (share in c(0.5, held[2], 0.95, 0.99, 1)) {
    reduction <- reduced_data(X, share = share)
    expect_identical(
      ncol(reduction$coordinates), which(held >= share - 1e-12)[1]
    )
    expect_equal(reduction$coordinates, reduced_data(X,
      rank = ncol(reduction$coordinates)
    )$coordinates)
  }
  # rank bounds the number of coordinates
  expect_warning(
    reduction <- reduced_data(X, rank = 2, share = 0.99),
    class = "yasomi_warning_share"
  )
  expect_identical(ncol(reduction$coordinates), 2L)
  expect_snapshot(reduced_data(X, rank = 2, share = 0.99))
  expect_snapshot(error = TRUE, {
    reduced_data(X, share = 0)
    reduced_data(X, share = 1.5)
    reduced_data(X, method = "svd")
  })
})

test_that("the rank is bounded by the data (#67)", {
  X <- as.matrix(iris[1:4])
  expect_identical(ncol(reduced_data(X)$coordinates), 4L)
  expect_identical(ncol(reduced_data(X[1:3, ])$coordinates), 2L)
  # a variable equal to another one adds no axis
  expect_identical(
    ncol(reduced_data(cbind(X, X[, 1]))$coordinates), 4L
  )
})

test_that("sparse and dense data give the same coordinates (#67)", {
  skip_if_not_installed("Matrix")
  sparse <- topic_documents()
  dense <- as.matrix(sparse)
  for (method in c("exact", "randomised")) {
    for (rank in c(3, 30)) {
      reduction <- reduced_data(sparse, rank = rank, method = method)
      expect_equal(reduction, reduced_data(dense, rank, method = method))
      expect_identical(rownames(reduction$coordinates), rownames(sparse))
      expect_identical(rownames(reduction$rotation), colnames(sparse))
    }
  }
  # more observations than variables
  tall <- Matrix::t(sparse)
  expect_equal(
    reduced_data(tall, rank = 5, method = "exact"),
    reduced_data(as.matrix(tall), rank = 5, method = "exact")
  )
  # other classes of the Matrix package
  pattern <- sparse != 0
  expect_equal(
    reduced_data(pattern, rank = 5),
    reduced_data(as.matrix(pattern) + 0, rank = 5)
  )
  expect_equal(
    reduced_data(Matrix::Matrix(dense, sparse = FALSE), rank = 5),
    reduced_data(dense, rank = 5)
  )
})

test_that("the randomised axes are close to the exact ones (#67)", {
  skip_if_not_installed("Matrix")
  dense <- as.matrix(topic_documents())
  reduction <- reduced_data(dense, rank = 4, method = "randomised")
  pca <- prcomp(dense, rank. = 4)
  # the four axes of the topics are separated by a gap from the others,
  # but their variances are close: the subspace is well determined, not
  # each axis
  expect_gt(pca$sdev[4] / pca$sdev[5], 1.5)
  expect_lt(
    max(abs(tcrossprod(reduction$rotation) - tcrossprod(pca$rotation))),
    1e-3
  )
  expect_equal(reduction$sdev, pca$sdev[1:4], tolerance = 1e-6)
  # the share of the variance kept
  expect_equal(reduction$variance, sum(pca$sdev^2))
})

test_that("the reduction is deterministic and keeps the random numbers (#67)", {
  X <- as.matrix(iris[1:4])
  set.seed(5)
  state <- .Random.seed
  first <- reduced_data(X, rank = 2, method = "randomised")
  expect_identical(.Random.seed, state)
  set.seed(6)
  expect_identical(reduced_data(X, rank = 2, method = "randomised"), first)
})

test_that("reduced_data() checks its arguments (#67)", {
  X <- as.matrix(iris[1:4])
  constant <- matrix(1, 5, 3)
  missing <- X
  missing[3, 2] <- NA
  expect_snapshot(error = TRUE, {
    reduced_data(X, rank = 0)
    reduced_data(constant)
    reduced_data(X[1, , drop = FALSE])
    reduced_data(missing)
    reduced_data(iris)
    reduced_data(dist(X))
    reduced_data(as_kernel_matrix(tcrossprod(X)))
  })
  skip_if_not_installed("Matrix")
  sparse <- Matrix::Matrix(missing, sparse = TRUE)
  expect_error(reduced_data(sparse), class = "yasomi_error_unsupported")
  # a sparse matrix of equal rows, whose variance cancels out
  equal <- Matrix::Matrix(matrix(c(0, 3.7, 0, 1e5), 20, 4, byrow = TRUE),
    sparse = TRUE
  )
  expect_error(reduced_data(equal), "must vary")
})

test_that("dense data with large means are reduced accurately (#67)", {
  X <- as.matrix(iris[1:4])
  shifted <- reduced_data(X + 1e8, rank = 4)
  reference <- reduced_data(X, rank = 4)
  expect_equal(shifted$coordinates, reference$coordinates, tolerance = 1e-6)
  expect_equal(shifted$sdev, reference$sdev, tolerance = 1e-6)
})

test_that("reductions and their maps are described (#67)", {
  X <- scale(as.matrix(iris[1:4]))
  reduction <- reduced_data(X, rank = 2)
  map <- fit(som_model(som_grid(4, 3)), reduction)
  expect_snapshot({
    reduction
    map
    summary(map)
  })
})

test_that("the map of all the axes is the map of the data (#67)", {
  X <- scale(as.matrix(iris[1:4]))
  reduction <- reduced_data(X, rank = 4)
  model <- som_model(som_grid(5, 4, topology = "hexagonal"))
  map <- fit(model, reduction, keep_data = TRUE)
  reference <- fit(model, X)
  expect_s3_class(map, c("som_reduced", "som_numeric", "som_fit"))
  expect_identical(map$unit, reference$unit)
  expect_equal(map$trace, reference$trace)
  # the prototypes mapped back to the variables, as the help page shows
  prototypes <- sweep(
    map$prototypes %*% t(reduction$rotation), 2, reduction$centre, "+"
  )
  expect_equal(prototypes, reference$prototypes, ignore_attr = TRUE)
  expect_equal(map$data, reduction$coordinates)
  # the map of the coordinates themselves
  plain <- fit(model, reduction$coordinates)
  expect_identical(map$prototypes, plain$prototypes)
  expect_identical(class(map), c("som_reduced", class(plain)))
  expect_identical(
    suggest_grid(reduction), suggest_grid(reduction$coordinates)
  )
})

test_that("the GTM of all the axes is the GTM of the data", {
  X <- gtm_data()
  reduction <- reduced_data(X, rank = 4)
  model <- gtm_model(som_grid(8, 6, topology = "hexagonal"))
  gtm <- without_coarse_warning(fit(model, reduction))
  reference <- without_coarse_warning(fit(model, X))
  expect_identical(class(gtm), c("som_reduced", class(reference)))
  expect_identical(gtm$reduction, reduction[
    c("rotation", "centre", "sdev", "variance")
  ])
  expect_equal(original_prototypes(gtm), reference$prototypes)
  expect_identical(gtm$unit, reference$unit)
  expect_equal(gtm$trace, reference$trace)
  expect_equal(gtm$beta, reference$beta)
  expect_identical(gtm$dimension, 4L)
  expect_equal(logLik(gtm), logLik(reference))
  expect_equal(magnification(gtm), magnification(reference))
  expect_equal(posterior_means(gtm), posterior_means(reference))
  expect_equal(tidy(gtm), tidy(reference))
  expect_equal(glance(gtm), glance(reference))
  columns <- c(".unit", ".x", ".y", ".log_likelihood")
  expect_equal(augment(gtm)[columns], augment(reference)[columns])
  # new data in the original variables, by name
  new_data <- X[c(2, 30), 4:1]
  expect_equal(
    responsibilities(gtm, new_data), responsibilities(reference, new_data)
  )
  expect_equal(
    posterior_means(gtm, new_data), posterior_means(reference, new_data)
  )
  expect_equal(
    logLik(gtm, new_data = new_data), logLik(reference, new_data = new_data)
  )
  expect_equal(predict(gtm, new_data), predict(reference, new_data))
  # the GTM of the coordinates themselves
  plain <- without_coarse_warning(fit(model, reduction$coordinates))
  expect_identical(gtm$prototypes, plain$prototypes)
  small <- without_coarse_warning(fit(model, reduced_data(X, rank = 2)))
  expect_snapshot({
    small
    summary(small)
  })
  skip_if_not_installed("Matrix")
  sparse <- topic_documents()
  sparse_gtm <- without_coarse_warning(
    fit(gtm_model(som_grid(6, 5)), reduced_data(sparse, rank = 10))
  )
  expect_equal(
    responsibilities(sparse_gtm, sparse[1:5, ]),
    responsibilities(sparse_gtm, as.matrix(sparse[1:5, ]))
  )
  expect_identical(predict(sparse_gtm, sparse)$.unit, sparse_gtm$unit)
})

test_that("maps of reduced data show the original variables", {
  skip_if_not_installed("ggplot2")
  X <- scale(as.matrix(iris[1:4]))
  model <- som_model(som_grid(5, 4, topology = "hexagonal"))
  map <- fit(model, reduced_data(X, rank = 4))
  reference <- fit(model, X)
  expect_equal(original_prototypes(map), reference$prototypes)
  expect_equal(
    original_prototypes(map, c(3, 1)),
    reference$prototypes[, c(3, 1)]
  )
  expect_identical(original_variable_names(map), colnames(X))
  expect_equal(tidy(map), tidy(reference))
  for (form in c("cells", "smooth")) {
    expect_equal(
      ggplot2::fortify(map,
        type = "components", variables = c("Petal.Width", "Sepal.Length"),
        form = form
      ),
      ggplot2::fortify(reference,
        type = "components", variables = c("Petal.Width", "Sepal.Length"),
        form = form
      )
    )
  }
  expect_equal(
    ggplot2::fortify(map, type = "components", order = "correlation"),
    ggplot2::fortify(reference, type = "components", order = "correlation")
  )
  expect_equal(
    ggplot2::fortify(map, type = "prototypes"),
    ggplot2::fortify(reference, type = "prototypes")
  )
  expect_equal(
    ggplot2::fortify(map,
      type = "components", planes = ~ Petal.Length + mean(Petal.Length),
      data = as.data.frame(X)
    ),
    ggplot2::fortify(reference,
      type = "components", planes = ~ Petal.Length + mean(Petal.Length),
      data = as.data.frame(X)
    )
  )
  variables <- list(c("Sepal.Length", "Sepal.Width"), "Petal.Length")
  expect_equal(
    gradient_field(map, variables = variables),
    gradient_field(reference, variables = variables)
  )
  expect_equal(
    prototype_images(map, width = 2),
    prototype_images(reference, width = 2)
  )
  expect_identical(
    prototype_lines(map, 3), prototype_lines(reference, 3)
  )
  # fewer coordinates: the prototypes in the subspace
  reduction <- reduced_data(X, rank = 2)
  small <- fit(model, reduction)
  prototypes <- sweep(
    small$prototypes %*% t(reduction$rotation), 2, reduction$centre, "+"
  )
  expect_equal(original_prototypes(small), prototypes)
  planes <- ggplot2::fortify(small, type = "components")
  expect_identical(levels(planes$variable), colnames(X))
  first <- planes[planes$variable == "Sepal.Length" & !duplicated(planes$unit), ]
  expect_equal(first$value[order(first$unit)], unname(prototypes[, 1]))
  # the observations keep their coordinates
  expect_identical(
    names(augment(fit(model, reduction, keep_data = TRUE)))[1:2],
    c("axis_1", "axis_2")
  )
})

test_that("new data are reduced on the axes of the map (#67)", {
  X <- scale(as.matrix(iris[1:4]))
  reduction <- reduced_data(X, rank = 2)
  map <- fit(som_model(som_grid(5, 4)), reduction)
  new_data <- X[c(1, 60, 120), ]
  coordinates <- sweep(new_data, 2, reduction$centre) %*% reduction$rotation
  expected <- predict(
    fit(som_model(som_grid(5, 4)), reduction$coordinates),
    coordinates
  )
  expect_equal(predict(map, new_data), expected)
  # by name, in any order, also in a data frame
  expect_equal(predict(map, new_data[, 4:1]), expected)
  expect_equal(predict(map, as.data.frame(new_data)), expected)
  expect_equal(
    quantisation_error(map, new_data = new_data),
    quantisation_error(map, new_data = new_data[, 4:1])
  )
  missing <- new_data
  missing[2, 3] <- NA
  expect_snapshot(error = TRUE, {
    predict(map, new_data[, 1:3])
    predict(map, missing)
  })
  skip_if_not_installed("Matrix")
  sparse <- topic_documents()
  sparse_reduction <- reduced_data(sparse, rank = 10)
  sparse_map <- fit(som_model(som_grid(4, 3)), sparse_reduction)
  expect_equal(
    predict(sparse_map, sparse[1:5, ]),
    predict(sparse_map, as.matrix(sparse[1:5, ]))
  )
  expect_equal(predict(sparse_map, sparse)$.unit, sparse_map$unit)
  sparse_missing <- sparse[1:3, ]
  sparse_missing[1, 1] <- NA
  expect_error(
    predict(sparse_map, sparse_missing),
    class = "yasomi_error_unsupported"
  )
})

test_that("maps of principal coordinates refuse what needs variables (#67)", {
  X <- scale(as.matrix(iris[1:4]))
  reduction <- reduced_data(X, rank = 2)
  grid <- som_grid(4, 3)
  expect_snapshot(error = TRUE, {
    fit(som_model(grid, algorithm = som_median()), reduction)
    fit(som_model(grid, algorithm = som_batch(adaptive = TRUE)), reduction)
    fit(som_model(grid, scaling = "unit_variance"), reduction)
    fit(gtm_model(grid, scaling = "unit_variance"), reduction)
    fit(gtm_model(grid, dimension = 2), reduction)
  })
  skip_if_not_installed("Matrix")
  sparse <- Matrix::Matrix(X, sparse = TRUE)
  expect_snapshot(error = TRUE, {
    fit(som_model(grid), sparse)
  })
})
