## The k-means trained by the loops of the maps (#223), against a naive
## version, for every type of data and option of som_batch()

#' Naive k-means
#'
#' Lloyd's algorithm with the options of `som_batch()`, written observation
#' by observation.
#'
#' @param X a matrix of observations, possibly with missing values.
#' @param centres the initial centres, one per row.
#' @param weights the weights of the observations, or `NULL`.
#' @param rho a function giving the robust weight of a distance divided by
#'   the scale, or `NULL`.
#' @param groups the group of each variable, for adaptive weights, or
#'   `NULL`.
#' @param max_iter the maximum number of iterations.
#' @returns A list with components `centres`, `cluster`, `errors`, `rho`
#'   (the robust weights) and `lambda` (the weights of the variables).
#' @noRd
naive_kmeans <- function(X, centres, weights = NULL, rho = NULL,
                         groups = NULL, max_iter = 75) {
  n <- nrow(X)
  w <- if (is.null(weights)) rep(1, n) else weights
  group_weights <- function(dispersion) {
    totals <- tapply(dispersion, groups, sum)
    # the weights minimising the weighted sum of the dispersions of the
    # groups, the product of the weights of the groups being 1
    unname(c(exp(mean(log(totals))) / totals)[as.character(groups)])
  }
  lambda <- rep(1, ncol(X))
  if (!is.null(groups)) {
    lambda <- group_weights(apply(X, 2, function(x) {
      sum(w * (x - sum(w * x) / sum(w))^2) / sum(w)
    }))
  }
  assign <- function() {
    squared <- vapply(seq_len(nrow(centres)), function(k) {
      vapply(seq_len(n), function(i) {
        sum(lambda * (X[i, ] - centres[k, ])^2, na.rm = TRUE)
      }, 1)
    }, numeric(n))
    squared <- matrix(squared, n)
    unit <- apply(squared, 1, which.min)
    closest <- squared[cbind(seq_len(n), unit)]
    robust <- rep(1, n)
    if (!is.null(rho)) {
      distances <- sqrt(closest)
      sorted <- order(distances)
      half <- which(cumsum(w[sorted]) >= sum(w) / 2)[1]
      robust <- rho(distances / distances[sorted][half])
    }
    list(unit = unit, error = sum(w * closest) / sum(w), rho = robust)
  }
  update <- function(state) {
    for (k in unique(state$unit)) {
      members <- which(state$unit == k)
      for (j in seq_len(ncol(X))) {
        kept <- members[!is.na(X[members, j])]
        v <- w[kept] * state$rho[kept]
        if (sum(v) > 0) {
          centres[k, j] <<- sum(v * X[kept, j]) / sum(v)
        }
      }
    }
    if (!is.null(groups)) {
      lambda <<- group_weights(colSums(w * (X - centres[state$unit, ])^2))
    }
  }
  state <- assign()
  errors <- state$error
  repeat {
    previous <- state
    update(state)
    state <- assign()
    errors <- c(errors, state$error)
    moved <- sum(abs(w * state$rho - w * previous$rho)) /
      sum(w * state$rho)
    stable <- identical(state$unit, previous$unit) && moved <= 1e-4
    if (stable || length(errors) > max_iter) {
      break
    }
  }
  list(
    centres = centres, cluster = state$unit, errors = errors,
    rho = state$rho, lambda = lambda
  )
}

rho_huber <- function(u) ifelse(u <= 2, 1, 2 / u)
rho_bisquare <- function(u) ifelse(u < 7, (1 - (u / 7)^2)^2, 0)
rho_absolute <- function(u) 1 / pmax(u, 1e-3)

#' Observations around three centres, with outliers
#'
#' @returns A matrix of 94 observations of 3 variables: groups of 30, 40 and
#'   20 observations, and four outliers.
#' @noRd
kmeans_outliers <- function() {
  withr::with_seed(11, rbind(
    matrix(stats::rnorm(90), 30),
    matrix(stats::rnorm(120), 40) + 5,
    matrix(stats::rnorm(60), 20) - 5,
    matrix(stats::rnorm(12, sd = 60), 4)
  ))
}

#' Check a fit against the naive k-means
#'
#' @param km the fitted k-means.
#' @param naive the result of `naive_kmeans()`.
#' @param X the observations, to compute the centres of the relational and
#'   kernel k-means.
#' @noRd
expect_naive_kmeans <- function(km, naive, X = NULL) {
  expect_identical(km$cluster, as.integer(naive$cluster))
  expect_equal(km$trace$error, naive$errors)
  prototypes <- km$prototypes
  if (!is.null(X)) {
    prototypes <- prototypes %*% X
  }
  expect_equal(prototypes, naive$centres, ignore_attr = TRUE)
}

test_that("the k-means is Lloyd's algorithm for every type of data (#223)", {
  X <- unname(scale(as.matrix(iris[1:4])))
  attributes(X) <- list(dim = dim(X))
  K <- as_kernel_matrix(tcrossprod(X))
  D <- dist(X)
  weights <- rep(c(0.5, 1, 2, 0), length.out = 150)
  views <- list(dist(X[, 1:2]), dist(X[, 3:4]))
  for (w in list(NULL, weights)) {
    for (rows in list(5, c(1, 51), c(3, 55, 60, 100, 149))) {
      naive <- naive_kmeans(X, X[rows, , drop = FALSE], w)
      k <- length(rows)
      model <- kmeans_model(k, init = X[rows, , drop = FALSE])
      expect_naive_kmeans(fit(model, X, weights = w), naive)
      model <- update(model, init = selection_matrix(rows, 150))
      kkm <- fit(model, K, weights = w)
      expect_s3_class(kkm, c("kmeans_kernel", "kmeans_fit"), exact = TRUE)
      expect_naive_kmeans(kkm, naive, X)
      rkm <- fit(model, D, weights = w)
      expect_s3_class(rkm, c("kmeans_relational", "kmeans_fit"), exact = TRUE)
      expect_naive_kmeans(rkm, naive, X)
      several <- fit(model, views, weights = w)
      expect_naive_kmeans(several, naive, X)
      expect_equal(several$dissimilarity_weights, c(1, 1), ignore_attr = TRUE)
    }
  }
})

test_that("a start at the clusters of a stable partition is updated (#223)", {
  # every observation is closest to the first prototype, as to the first
  # unit of a map before its training
  X <- cbind(c(1, 2, 3, 10), 0)
  for (init in list(rbind(c(0, 0)), rbind(c(0, 0), c(-100, 0)))) {
    km <- fit(kmeans_model(nrow(init), init = init), X)
    expect_equal(km$prototypes[1, ], c(4, 0))
    expect_identical(km$trace$stable, c(FALSE, TRUE))
  }
})

test_that("the last iteration of a k-means is complete (#223)", {
  X <- unname(scale(as.matrix(iris[1:4])))
  attributes(X) <- list(dim = dim(X))
  rows <- c(51, 60, 61, 70)
  data <- list(X, as_kernel_matrix(tcrossprod(X)), dist(X))
  for (max_iter in 1:3) {
    for (rho in list(NULL, rho_huber)) {
      naive <- naive_kmeans(X, X[rows, ], rho = rho, max_iter = max_iter)
      algorithm <- som_batch(max_iter = max_iter, robust = !is.null(rho))
      for (type in 1:3) {
        init <- if (type == 1) X[rows, ] else selection_matrix(rows, nrow(X))
        model <- kmeans_model(4, init = init, algorithm = algorithm)
        expect_warning(km <- fit(model, data[[type]]),
          class = "yasomi_warning_not_stable"
        )
        expect_naive_kmeans(km, naive, if (type > 1) X)
        expect_identical(km$trace$iteration, c(seq_len(max_iter), NA))
        expect_identical(glance(km)$iterations, max_iter)
      }
    }
  }
  # the final assignment can confirm the partition: it is then stable
  n_iter <- length(naive_kmeans(X, X[rows, ])$errors)
  model <- kmeans_model(4,
    init = X[rows, ], algorithm = som_batch(max_iter = n_iter - 1)
  )
  expect_no_warning(km <- fit(model, X))
  expect_true(glance(km)$stable)
})

test_that("the k-means skips the missing values (#223)", {
  X <- unname(as.matrix(iris[1:4]))
  withr::with_seed(5, X[sample(length(X), 80)] <- NA)
  X[rowSums(!is.na(X)) == 0, 1] <- 5
  init <- as.matrix(iris[c(2, 70, 120), 1:4])
  weights <- rep(1:3, 50)
  for (w in list(NULL, weights)) {
    km <- fit(kmeans_model(3, init = init), X, weights = w)
    expect_naive_kmeans(km, naive_kmeans(X, init, w))
  }
  # random starts
  km <- withr::with_seed(1, fit(kmeans_model(3), X))
  expect_false(anyNA(km$prototypes))
  # a new observation is compared on its observed variables
  expect_equal(predict(km, X)$.cluster, km$cluster)
})

test_that("robust updates limit the influence of the outliers (#223)", {
  X <- kmeans_outliers()
  rows <- c(1, 40, 80)
  one_hot <- selection_matrix(rows, nrow(X))
  weights <- rep(c(1, 2), length.out = nrow(X))
  methods <- list(
    huber = rho_huber, bisquare = rho_bisquare, absolute = rho_absolute
  )
  for (method in names(methods)) {
    # the spatial medians converge slowly
    algorithm <- som_batch(max_iter = 500, robust = som_robust(method))
    model <- kmeans_model(3, init = X[rows, ], algorithm = algorithm)
    for (w in list(NULL, weights)) {
      naive <- naive_kmeans(X, X[rows, ], w, methods[[method]],
        max_iter = 500
      )
      km <- fit(model, X, weights = w)
      expect_naive_kmeans(km, naive)
      expect_equal(km$robust_weights, naive$rho)
      # the same clustering of the distances and of the linear kernel
      model$args$init <- one_hot
      for (data in list(dist(X), as_kernel_matrix(tcrossprod(X)))) {
        same <- fit(update(model), data, weights = w)
        expect_naive_kmeans(same, naive, X)
        expect_equal(same$robust_weights, naive$rho)
      }
    }
    # the prototypes and the weights agree: a fixed point of the updates
    if (method != "absolute") {
      v <- km$robust_weights * weights
      expect_equal(
        rowsum(v * X, km$cluster) / c(rowsum(v, km$cluster)),
        km$prototypes,
        ignore_attr = TRUE, tolerance = 1e-3
      )
    }
  }
  # coordinate-wise medians
  model <- update(model,
    init = X[rows, ], algorithm = som_batch(robust = som_robust("median"))
  )
  km <- fit(model, X)
  medians <- apply(X, 2, function(x) tapply(x, km$cluster, stats::median))
  expect_equal(km$prototypes, medians, ignore_attr = TRUE)
  expect_null(km$robust_weights)
  expect_error(
    fit(update(model, init = one_hot), dist(X)),
    class = "yasomi_error_unsupported"
  )
})

test_that("the adaptive weights apply to a k-means (#223)", {
  X <- kmeans_outliers()[1:90, ] %*% diag(c(1, 10, 0.1))
  colnames(X) <- c("a", "b", "c")
  rows <- c(1, 40, 80)
  weights <- rep(c(1, 3), 45)
  for (groups in list(1:3, c(1, 1, 2))) {
    adaptive <- som_adaptive(if (identical(groups, c(1, 1, 2))) groups)
    for (w in list(NULL, weights)) {
      naive <- naive_kmeans(X, X[rows, ], w, groups = groups)
      model <- kmeans_model(3,
        init = X[rows, ], algorithm = som_batch(adaptive = adaptive)
      )
      # given prototypes are in the space of the data before the weights
      km <- fit(model, X, weights = w)
      expect_identical(km$cluster, naive$cluster)
      expect_equal(km$trace$error, naive$errors)
      expect_equal(km$variable_weights, naive$lambda, ignore_attr = TRUE)
      expect_equal(prod(km$variable_weights[!duplicated(groups)]), 1)
      expect_equal(as.matrix(tidy(km)[c("a", "b", "c")]), naive$centres,
        ignore_attr = TRUE
      )
      expect_equal(
        unname(km$weight_history[nrow(km$weight_history), ]), naive$lambda
      )
      # new data are weighted too
      expect_equal(predict(km, X)$.cluster, km$cluster)
      # the Euclidean distances of the groups
      views <- lapply(unique(groups), function(g) dist(X[, groups == g]))
      several <- fit(update(model,
        init = selection_matrix(rows, 90),
        algorithm = som_batch(adaptive = som_adaptive())
      ), views, weights = w)
      expect_s3_class(several, "kmeans_relational")
      expect_naive_kmeans(several, naive, X)
      expect_equal(several$dissimilarity_weights,
        naive$lambda[!duplicated(groups)],
        ignore_attr = TRUE
      )
    }
  }
  # the last iteration is complete, for vectors and for dissimilarities
  Y <- unname(as.matrix(iris[1:4]))
  rows <- c(51, 60, 61, 70)
  algorithm <- som_batch(max_iter = 2, adaptive = TRUE)
  naive <- naive_kmeans(Y, Y[rows, ], groups = 1:4, max_iter = 2)
  model <- kmeans_model(4, init = Y[rows, ], algorithm = algorithm)
  expect_warning(km <- fit(model, Y), class = "yasomi_warning_not_stable")
  expect_identical(km$trace$iteration, c(1L, 2L, NA))
  expect_identical(km$cluster, naive$cluster)
  expect_equal(km$trace$error, naive$errors)
  expect_equal(km$variable_weights, naive$lambda, ignore_attr = TRUE)
  views <- lapply(1:4, function(j) dist(Y[, j]))
  model <- update(model, init = selection_matrix(rows, 150))
  expect_warning(several <- fit(model, views),
    class = "yasomi_warning_not_stable"
  )
  expect_naive_kmeans(several, naive, Y)
  expect_equal(several$dissimilarity_weights, naive$lambda,
    ignore_attr = TRUE
  )
})

test_that("fit() keeps the best of the starts of a k-means (#223)", {
  X <- scale(as.matrix(iris[1:4]))
  model <- kmeans_model(5, n_init = 6)
  km <- withr::with_seed(2, fit(model, X))
  single <- update(model, n_init = 1)
  runs <- withr::with_seed(2, lapply(1:6, function(i) fit(single, X)))
  errors <- vapply(runs, quantisation_error, 1)
  expect_equal(km$starts$error, errors)
  expect_equal(km$starts$loss, errors)
  # the first one, up to the rounding errors
  best <- which(errors <= min(errors) * (1 + 1e-8))[1]
  expect_identical(which(km$starts$best), best)
  expect_identical(km$cluster, runs[[best]]$cluster)
  expect_equal(km$prototypes, runs[[best]]$prototypes)
  expect_equal(km$trace, runs[[best]]$trace)
  expect_identical(km$starts$iterations[best], glance(km)$iterations)
  # the representation of the data does not change the choice
  for (data in list(dist(X), as_kernel_matrix(tcrossprod(X)))) {
    same <- withr::with_seed(2, fit(model, data))
    expect_identical(same$cluster, km$cluster)
    expect_identical(same$starts$best, km$starts$best)
  }
  # given prototypes are fitted once
  given <- fit(kmeans_model(5, init = km), X)
  expect_identical(nrow(given$starts), 1L)
  expect_snapshot({
    km <- withr::with_seed(2, fit(model, X, verbose = TRUE))
    km
    given
  })
})

test_that("a robust error chooses the best start with outliers (#223)", {
  X <- kmeans_outliers()
  expect_identical(
    kmeans_model(3, algorithm = som_batch(robust = TRUE))$init,
    som_init_random("kmeans++", cap = 0.2)
  )
  # the initialisation follows the algorithm, unless it is given
  model <- kmeans_model(3)
  expect_identical(
    update(model, algorithm = som_batch(robust = TRUE))$init,
    som_init_random("kmeans++", cap = 0.2)
  )
  given <- update(model, init = som_init_random("kmeans++"))
  expect_identical(
    update(given, algorithm = som_batch(robust = TRUE))$init, model$init
  )
  weights <- rep(c(1, 2), 47)
  losses <- list(
    huber = function(d, s) {
      u <- d / s
      s^2 * ifelse(u <= 2, u^2, 4 * u - 4)
    },
    bisquare = function(d, s) {
      u <- pmin(d / s, 7)
      s^2 * 49 / 3 * (1 - (1 - (u / 7)^2)^3)
    }
  )
  for (method in c("huber", "bisquare", "absolute", "median")) {
    model <- kmeans_model(3,
      n_init = 5, algorithm = som_batch(robust = som_robust(method))
    )
    km <- withr::with_seed(3, fit(model, X, weights = weights))
    distances <- sqrt(rowSums((X - km$prototypes[km$cluster, ])^2))
    sorted <- order(distances)
    scale <- distances[sorted][
      which(cumsum(weights[sorted]) >= sum(weights) / 2)[1]
    ]
    expected <- if (method %in% names(losses)) {
      stats::weighted.mean(losses[[method]](distances, scale), weights)
    } else {
      stats::weighted.mean(distances, weights)^2
    }
    expect_equal(km$starts$loss[km$starts$best], expected)
    expect_equal(km$starts$error[km$starts$best], quantisation_error(km))
    expect_gte(min(km$starts$loss), expected * (1 - 1e-8))
    # the three groups are found
    expect_identical(sort(tabulate(km$cluster[1:90], 3)), c(20L, 30L, 40L))
  }
  # more than half of the observations at their prototypes
  Y <- cbind(c(rep(0, 7), rep(4, 5), 5))
  model <- kmeans_model(2, init = cbind(c(0, 4)), algorithm = som_batch(
    robust = TRUE
  ))
  expect_identical(fit(model, Y)$starts$loss, 0)
})

test_that("a k-means of approximated data is that of its coordinates (#223)", {
  X <- as.matrix(iris[1:4])
  reduced <- reduced_data(X, 2)
  km <- withr::with_seed(1, fit(kmeans_model(3), reduced))
  expect_s3_class(km, c("kmeans_reduced", "kmeans_numeric", "kmeans_fit"),
    exact = TRUE
  )
  plain <- withr::with_seed(1, fit(kmeans_model(3), reduced$coordinates))
  expect_identical(km$cluster, plain$cluster)
  expect_equal(predict(km, X), predict(plain, reduced$coordinates))
  # the prototypes in the original variables
  expect_equal(
    as.matrix(tidy(km)[colnames(X)]),
    sweep(plain$prototypes %*% t(reduced$rotation), 2, reduced$centre, "+"),
    ignore_attr = TRUE
  )
  nystrom <- withr::with_seed(1, nystrom_data(dist(X), landmarks = 40))
  km <- withr::with_seed(1, fit(kmeans_model(3), nystrom))
  expect_s3_class(km, c("kmeans_nystrom", "kmeans_numeric", "kmeans_fit"),
    exact = TRUE
  )
  expect_equal(
    predict(km, as.matrix(dist(X))[nystrom$landmarks, ])$.cluster, km$cluster
  )
  # the numbers of iterations depend on the platform: the coordinates come
  # from eigenvectors, which differ at the rounding errors
  expect_match(
    format(withr::with_seed(1, fit(kmeans_model(3), reduced))),
    "Principal coordinates of 4 variables: 2 coordinates",
    all = FALSE
  )
  expect_match(
    format(km), "approximation of dissimilarities: 40 landmarks, 4 coordinates",
    all = FALSE
  )
})

test_that("the relational k-means is described and predicts (#223)", {
  X <- scale(as.matrix(iris[1:4]))
  D <- as.matrix(dist(X))
  train <- seq(1, 150, by = 2)
  algorithm <- som_batch(robust = som_robust("bisquare"))
  model <- kmeans_model(3, algorithm = algorithm)
  rkm <- withr::with_seed(4, fit(model, stats::as.dist(D[train, train])))
  km <- withr::with_seed(4, fit(model, X[train, ]))
  expect_identical(rkm$cluster, km$cluster)
  expect_equal(predict(rkm, D[train, -train]), predict(km, X[-train, ]))
  expect_equal(
    quantisation_error(rkm, D[train, -train]),
    quantisation_error(km, X[-train, ])
  )
  expect_error(predict(rkm, D[1:3, -train]), class = "yasomi_error_dimension")
  expect_snapshot(augment(rkm), error = TRUE)
  expect_equal(augment(rkm, iris[train, ])$.distance, augment(km)$.distance)
  # the distances do not need the data
  light <- fit(update(model, init = rkm), stats::as.dist(D[train, train]),
    keep_data = FALSE
  )
  expect_null(light$data)
  expect_equal(augment(light, iris[train, ]), augment(rkm, iris[train, ]),
    tolerance = 1e-5
  )
  expect_identical(som_init_given(rkm)$type, "relational")
  expect_equal(tidy(rkm), tidy(km)[c("cluster", "size")])
  expect_snapshot({
    model
    kmeans_model(3, algorithm = som_batch(adaptive = TRUE))
  })
  # without its number of iterations, which may depend on the platform
  described <- format(rkm)
  expect_match(described, "Relational batch k-means clustering", all = FALSE)
  expect_match(described, "3 clusters of 75 observations", all = FALSE)
  expect_match(described, "Robust updates: bisquare robust weights",
    all = FALSE
  )
})

test_that("negative squared dissimilarities give a single warning (#223)", {
  D <- dist(scale(iris[1:4]), method = "manhattan")^2
  warnings <- testthat::capture_warnings(
    withr::with_seed(1, fit(kmeans_model(4), D))
  )
  expect_length(grep("Negative squared", warnings), 1)
})

test_that("a k-means keeps the history of its prototypes (#223)", {
  X <- scale(as.matrix(iris[1:4]))
  model <- kmeans_model(3, init = X[c(1, 51, 101), ])
  km <- fit(model, X, keep_history = TRUE)
  expect_identical(dim(km$history), c(3L, 4L, nrow(km$trace)))
  expect_equal(km$history[, , 1], X[c(1, 51, 101), ], ignore_attr = TRUE)
  expect_equal(km$history[, , nrow(km$trace)], km$prototypes)
  expect_null(fit(model, X)$history)
})

test_that("the number of iterations of a k-means can be given (#223)", {
  iterations <- function(...) {
    kmeans_max_iter(kmeans_model(2, algorithm = som_batch(...)))
  }
  expect_equal(iterations(), 75)
  expect_equal(iterations("stepwise"), 75)
  # 1 is not the default of the continuous annealing
  expect_equal(iterations(max_iter = 1), 1)
  expect_equal(iterations("stepwise", max_iter = 9), 9)
})

test_that("a k-means does not depend on the number of threads (#223)", {
  X <- scale(as.matrix(iris[1:4]))
  for (robust in list(FALSE, TRUE, som_robust("median"))) {
    model <- kmeans_model(6, algorithm = som_batch(robust = robust))
    fits <- lapply(c(1, 3), function(threads) {
      withr::with_options(
        list(yasomi.threads = threads),
        withr::with_seed(7, fit(model, X))
      )
    })
    expect_identical(fits[[2]], fits[[1]])
  }
})
