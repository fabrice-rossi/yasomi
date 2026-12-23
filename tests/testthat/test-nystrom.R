# The Nyström approximation of dissimilarities and kernels (#89)

#' Landmark multidimensional scaling, computed naively (de Silva and
#' Tenenbaum, 2004): the squared distances between the coordinates
#' @noRd
naive_landmark_distances <- function(D, landmarks) {
  delta <- D[landmarks, landmarks]^2
  m <- length(landmarks)
  J <- diag(m) - 1 / m
  e <- eigen(-0.5 * J %*% delta %*% J, symmetric = TRUE)
  kept <- e$values > 1e-10 * max(abs(e$values))
  L <- t(e$vectors[, kept]) / sqrt(e$values[kept])
  coordinates <- -0.5 * t(L %*% (t(D[, landmarks]^2) - colMeans(delta)))
  as.matrix(dist(coordinates))^2
}

test_that("all the observations as landmarks recover the data", {
  X <- scale(iris[1:4])
  d <- dist(X)
  full <- nystrom_data(d, landmarks = 150)
  expect_s3_class(full, "nystrom_data")
  expect_setequal(full$landmarks, 1:150)
  expect_equal(c(dist(full$coordinates)), c(d), tolerance = 1e-10)
  expect_identical(ncol(full$coordinates), 4L)
  expect_identical(colnames(full$coordinates), paste0("axis_", 1:4))
  # the coordinates are the principal coordinates, in decreasing order
  variances <- apply(full$coordinates, 2, var)
  expect_equal(variances, prcomp(X)$sdev^2,
    tolerance = 1e-10, ignore_attr = TRUE
  )
  # the same map as the relational and the kernel maps
  model <- som_model(som_grid(5, 4, topology = "hexagonal"))
  nystrom_map <- fit(update(model, algorithm = som_batch(cut = 0)), full)
  expect_s3_class(nystrom_map, c("som_nystrom", "som_numeric"))
  relational <- fit(model, d)
  expect_identical(nystrom_map$unit, relational$unit)
  expect_equal(nystrom_map$trace, relational$trace[names(nystrom_map$trace)],
    tolerance = 1e-10
  )
  K <- as_kernel_matrix(tcrossprod(X))
  kernel <- nystrom_data(K, landmarks = 150)
  expect_equal(tcrossprod(kernel$coordinates), unclass(K),
    tolerance = 1e-10, ignore_attr = TRUE
  )
  expect_identical(
    fit(update(model, algorithm = som_batch(cut = 0)), kernel)$unit,
    fit(model, K)$unit
  )
})

test_that("the coordinates follow the Nyström formulas", {
  X <- scale(iris[1:4]) +
    withr::with_seed(3, matrix(rnorm(600, sd = 0.3), 150))
  D <- as.matrix(dist(X, method = "manhattan"))
  landmarks <- c(3, 17, 40, 52, 77, 90, 101, 120, 133, 149)
  # every eigenvalue, as the naive versions
  approximation <- nystrom_data(as.dist(D), landmarks, tolerance = 0)
  expect_identical(approximation$landmarks, as.integer(landmarks))
  expect_equal(as.matrix(dist(approximation$coordinates))^2,
    naive_landmark_distances(D, landmarks),
    tolerance = 1e-10, ignore_attr = TRUE
  )
  # Euclidean distances between the landmarks are recovered exactly
  E <- as.matrix(dist(X))
  euclidean <- nystrom_data(as.dist(E), landmarks, tolerance = 0)
  expect_equal(as.matrix(dist(euclidean$coordinates[landmarks, ])),
    E[landmarks, landmarks],
    tolerance = 1e-10, ignore_attr = TRUE
  )
  # the kernel approximation K_nm K_mm^-1 K_mn
  K <- exp(-E^2 / 4)
  nystrom <- nystrom_data(as_kernel_matrix(K), landmarks, tolerance = 0)
  expect_equal(tcrossprod(nystrom$coordinates),
    K[, landmarks] %*% solve(K[landmarks, landmarks], K[landmarks, ]),
    tolerance = 1e-8, ignore_attr = TRUE
  )
  # the matrix of the landmarks gives the same coordinates
  expect_equal(
    nystrom_data(E[landmarks, ], landmarks,
      type = "dissimilarities", tolerance = 0
    ),
    euclidean,
    ignore_attr = TRUE
  )
  expect_equal(
    nystrom_data(K[landmarks, ], landmarks,
      type = "kernel", tolerance = 0
    )$coordinates,
    nystrom$coordinates,
    ignore_attr = TRUE
  )
  # the columns of a dist object, without the full matrix
  expect_identical(
    dist_columns(unclass(as.dist(D)), 150, c(1, 77, 150)),
    unname(D[, c(1, 77, 150)])
  )
  # rank keeps the leading coordinates
  ranked <- nystrom_data(as.dist(E), landmarks, rank = 2, tolerance = 0)
  expect_identical(ranked$coordinates, euclidean$coordinates[, 1:2])
})

test_that("the negative eigenvalues are clipped or flipped", {
  # every eigenvalue, to recover the corrected kernels
  clipped <- nystrom_data(eurodist, landmarks = 21, tolerance = 0)
  flipped <- nystrom_data(eurodist,
    landmarks = 21, spectrum = "flip",
    tolerance = 0
  )
  values <- clipped$eigenvalues
  expect_true(any(values < 0))
  expect_identical(ncol(clipped$coordinates), sum(values > 1e-10 * max(values)))
  expect_identical(
    ncol(flipped$coordinates),
    sum(abs(values) > 1e-10 * max(abs(values)))
  )
  # the distances of the corrected kernels
  expect_equal(c(dist(clipped$coordinates)),
    c(as.dist(as_kernel_matrix(eurodist, spectrum = "clip"))),
    tolerance = 1e-8
  )
  expect_equal(c(dist(flipped$coordinates)),
    c(as.dist(as_kernel_matrix(eurodist, spectrum = "flip"))),
    tolerance = 1e-8
  )
  expect_snapshot({
    clipped
    flipped
  })
  # by default, the eigenvalues below a thousandth of the largest one are
  # dropped: those of eurodist go down to 5e-4 in absolute value
  default <- nystrom_data(eurodist, landmarks = 21, spectrum = "flip")
  expect_true(any(abs(values) < 1e-3 * max(abs(values)) &
    abs(values) > 1e-10 * max(abs(values))))
  expect_identical(
    ncol(default$coordinates),
    sum(abs(values) > 1e-3 * max(abs(values)))
  )
  expect_equal(
    default$coordinates,
    flipped$coordinates[, seq_len(ncol(default$coordinates))]
  )
  expect_snapshot(default)
})

test_that("the landmarks are drawn by k-means++ or at random", {
  X <- scale(iris[1:4])
  D <- as.matrix(dist(X))
  seeds <- withr::with_seed(5, naive_plus_plus(D^2, 25))
  drawn <- withr::with_seed(5, nystrom_data(dist(X), landmarks = 25))
  expect_identical(drawn$landmarks, seeds)
  K <- tcrossprod(X)
  feature <- outer(diag(K), diag(K), "+") - 2 * K
  kernel <- withr::with_seed(5, naive_plus_plus(pmax(feature, 0), 25))
  expect_identical(
    withr::with_seed(5, nystrom_data(as_kernel_matrix(K), 25))$landmarks,
    kernel
  )
  expect_identical(
    withr::with_seed(5, nystrom_data(dist(X), 25, method = "random"))$landmarks,
    withr::with_seed(5, sample.int(150, 25))
  )
  # the names of the observations are kept
  rownames(X) <- paste0("flower_", 1:150)
  named <- nystrom_data(dist(X[1:10, ]), landmarks = 5)
  expect_identical(rownames(named$coordinates), rownames(X)[1:10])
})

test_that("new observations are given by their dissimilarities to the landmarks", {
  X <- scale(iris[1:4])
  D <- as.matrix(dist(X))
  approximation <- withr::with_seed(2, nystrom_data(as.dist(D), 30))
  map <- fit(som_model(som_grid(5, 4)), approximation)
  cross <- D[approximation$landmarks, ]
  expect_identical(predict(map, cross)$.unit, as.vector(map$unit))
  expect_equal(quantisation_error(map, new_data = cross),
    quantisation_error(map),
    tolerance = 1e-10
  )
  expect_equal(
    predict(map, as.data.frame(cross[, 1:4]))$.unit,
    as.vector(map$unit[1:4])
  )
  # a kernel map
  K <- as_kernel_matrix(tcrossprod(X))
  kernel <- withr::with_seed(2, nystrom_data(K, 30))
  kernel_map <- fit(som_model(som_grid(5, 4)), kernel)
  expect_identical(
    predict(kernel_map, unclass(K)[kernel$landmarks, ])$.unit,
    as.vector(kernel_map$unit)
  )
  expect_snapshot(predict(map, D[1:3, ]), error = TRUE)
  expect_snapshot(predict(map, replace(cross, 1, NA)), error = TRUE)
})

test_that("the maps of a Nyström approximation are described", {
  approximation <- withr::with_seed(1, nystrom_data(eurodist, 10))
  map <- fit(som_model(som_grid(3, 2)), approximation)
  expect_snapshot({
    map
    summary(map)
  })
  # the online algorithm and the robust updates
  online <- withr::with_seed(1, fit(
    som_model(som_grid(3, 2), algorithm = som_online()), approximation
  ))
  expect_s3_class(online, "som_nystrom")
  expect_s3_class(
    fit(
      som_model(som_grid(3, 2), algorithm = som_batch(robust = som_robust("huber"))),
      approximation
    ),
    "som_nystrom"
  )
  expect_s3_class(suggest_grid(approximation), "som_grid")
  # weights act as on vector data
  weighted <- fit(som_model(som_grid(3, 2)), approximation,
    weights = rep(2, 21)
  )
  expect_identical(weighted$unit, map$unit)
  expect_snapshot(nystrom_data(as_kernel_matrix(eurodist), 21))
})

test_that("nystrom_data() checks its arguments", {
  X <- scale(iris[1:4])
  D <- as.matrix(dist(X))
  expect_snapshot(error = TRUE, {
    nystrom_data(D[1:5, ], 1:5)
    nystrom_data(D[1:5, ], 1:4, type = "dissimilarities")
    nystrom_data(dist(X), c(1, 1, 2))
    nystrom_data(dist(X), c(0, 2))
    nystrom_data(dist(X), 1)
    nystrom_data(dist(X), 200)
    nystrom_data(dist(X), 2.5)
    nystrom_data(list())
    nystrom_data(D[1:5, 6:10], 1:5, type = "dissimilarities")
    nystrom_data(as_kernel_matrix(-diag(3)), 3)
    nystrom_data(dist(c(1, NA, 3)), 2)
    nystrom_data(dist(X), 10, tolerance = 1)
    nystrom_data(dist(X), 10, tolerance = -1)
  })
  approximation <- nystrom_data(dist(X), 10)
  expect_snapshot(error = TRUE, {
    fit(som_model(som_grid(3, 2), scaling = "unit_variance"), approximation)
    fit(som_model(som_grid(3, 2), algorithm = som_median()), approximation)
    fit(
      som_model(som_grid(3, 2), algorithm = som_batch(adaptive = TRUE)),
      approximation
    )
  })
})
