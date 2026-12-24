## The sparse weights of a k-means (#231): the selection of the variables by
## the best of its starts, and the refit on the variables kept

#' Three groups in three variables, with three noise variables
#'
#' @returns A list with the data `X`, the true `centres` of the six
#'   variables and the `group` of each observation.
#' @noRd
sparse_kmeans_data <- function() {
  centres <- cbind(rbind(c(0, 0, 0), c(6, 0, 3), c(0, 6, -3)), matrix(0, 3, 3))
  group <- rep(1:3, each = 50)
  X <- withr::with_seed(25, centres[group, ] + stats::rnorm(900))
  colnames(X) <- c(paste0("real", 1:3), paste0("noise", 1:3))
  list(X = X, centres = centres, group = group)
}

sparse_algorithm <- function(...) {
  som_batch(adaptive = som_adaptive(sparse = TRUE, ...))
}

test_that("a k-means selects its variables and refits (#231)", {
  d <- sparse_kmeans_data()
  real <- rep(c(TRUE, FALSE), each = 3)
  model <- kmeans_model(3, init = d$centres, algorithm = sparse_algorithm())
  km <- fit(model, d$X)
  expect_identical(km$cluster, d$group)
  expect_identical(km$sparse$views$kept, real)
  expect_identical(km$sparse$views$view, colnames(d$X))
  expect_true(all(km$sparse$views$ratio[real] > 1))
  expect_true(all(km$sparse$views$ratio[!real] < 1))
  expect_named(km$sparse$trace, c("iteration", "error", "stable"))
  # the refit gives the variables kept equal weights, once standardised
  variances <- apply(d$X[, real], 2, function(x) mean((x - mean(x))^2))
  weights <- exp(mean(log(variances))) / variances
  expect_equal(km$variable_weights[real], weights, ignore_attr = TRUE)
  expect_equal(prod(km$variable_weights[real]), 1)
  expect_true(all(km$variable_weights[!real] < 1e-11))
  # one start for the selection and one for the refit, from its prototypes
  expect_identical(nrow(km$starts), 1L)
  expect_identical(nrow(km$sparse$starts), 1L)
  expect_equal(
    km$sparse$starts$loss, km$sparse$trace$error[nrow(km$sparse$trace)]
  )
  # it is the k-means of the weighted variables kept
  weighted <- sweep(d$X[, real], 2, sqrt(weights), "*")
  plain <- fit(
    kmeans_model(3, init = sweep(d$centres[, 1:3], 2, sqrt(weights), "*")),
    weighted
  )
  expect_identical(plain$cluster, km$cluster)
  expect_equal(km$prototypes[, real], plain$prototypes, ignore_attr = TRUE)
  expect_equal(quantisation_error(km), quantisation_error(plain))
  # in the units of the data, the means of the clusters
  expect_equal(
    as.matrix(tidy(km)[colnames(d$X)]), rowsum(d$X, km$cluster) / 50,
    ignore_attr = TRUE
  )
  # new data are weighted too
  expect_identical(predict(km, d$X)$.cluster, km$cluster)
  expect_identical(glance(km)$stable, TRUE)
  expect_snapshot({
    model
    km
  })
})

test_that("without the refit, a k-means keeps its sparse weights (#231)", {
  d <- sparse_kmeans_data()
  real <- rep(c(TRUE, FALSE), each = 3)
  model <- kmeans_model(3,
    init = d$centres, algorithm = sparse_algorithm(refit = FALSE)
  )
  km <- fit(model, d$X)
  expect_identical(km$sparse$views$kept, real)
  expect_equal(km$sparse$weights, km$variable_weights)
  expect_equal(km$sparse$trace, km$trace, ignore_attr = TRUE)
  expect_equal(prod(km$variable_weights[real]), 1)
  # the weights follow the excess over chance, not the variances alone
  refitted <- fit(update(model, algorithm = sparse_algorithm()), d$X)
  expect_false(isTRUE(all.equal(
    km$variable_weights[real], refitted$variable_weights[real]
  )))
  # a larger margin keeps no more variables
  strict <- fit(
    update(model, algorithm = sparse_algorithm(margin = 30, refit = FALSE)),
    d$X
  )
  expect_lte(sum(strict$sparse$views$kept), 3L)
})

test_that("the starts of a sparse k-means are compared before the refit (#231)", {
  d <- sparse_kmeans_data()
  model <- kmeans_model(3, n_init = 6, algorithm = sparse_algorithm())
  # the warnings of the starts are muffled
  expect_no_warning(km <- withr::with_seed(5, fit(model, d$X)))
  # the same starts of the selection, one by one, without the refit
  single <- update(model,
    n_init = 1, algorithm = sparse_algorithm(refit = FALSE)
  )
  runs <- suppressWarnings(
    withr::with_seed(5, lapply(1:6, function(i) fit(single, d$X)))
  )
  loss <- vapply(runs, quantisation_error, 1)
  expect_equal(km$sparse$starts$loss, loss)
  best <- which(loss <= min(loss) * (1 + 1e-8))[1]
  expect_identical(which(km$sparse$starts$best), best)
  expect_equal(km$sparse$views, runs[[best]]$sparse$views)
  expect_equal(km$sparse$weights, runs[[best]]$sparse$weights)
  expect_equal(km$weight_history, runs[[best]]$weight_history)
  # the refit has its own starts, compared by their errors
  expect_identical(nrow(km$starts), 6L)
  expect_equal(km$starts$loss, km$starts$error)
  expect_equal(min(km$starts$error), quantisation_error(km))
  # the three groups, whatever their numbers
  expect_identical(
    unname(apply(table(km$cluster, d$group), 1, max)), rep(50L, 3)
  )
})

test_that("a sparse k-means warns about few random starts (#231)", {
  d <- sparse_kmeans_data()
  model <- kmeans_model(3, n_init = 4, algorithm = sparse_algorithm())
  # once for the fit, not for each start
  expect_snapshot({
    km <- withr::with_seed(5, fit(model, d$X))
    km <- withr::with_seed(5, fit(update(model, n_init = 1), d$X))
  })
  expect_warning(
    withr::with_seed(5, fit(model, d$X)),
    class = "yasomi_warning_random_sparse"
  )
  # also without the refit
  expect_warning(
    withr::with_seed(5, fit(
      update(model, algorithm = sparse_algorithm(refit = FALSE)), d$X
    )),
    class = "yasomi_warning_random_sparse"
  )
  # five starts are enough, and given prototypes are not random
  expect_no_warning(withr::with_seed(5, fit(update(model, n_init = 5), d$X)))
  expect_no_warning(fit(update(model, init = d$centres), d$X))
})

test_that("a k-means selects among several dissimilarities (#231)", {
  d <- sparse_kmeans_data()
  views <- lapply(seq_len(ncol(d$X)), function(j) dist(d$X[, j]))
  names(views) <- colnames(d$X)
  rows <- c(1, 51, 101)
  model <- kmeans_model(3,
    init = selection_matrix(rows, 150), algorithm = sparse_algorithm()
  )
  km <- fit(model, views)
  expect_s3_class(km, "kmeans_relational")
  expect_identical(km$sparse$views$kept, rep(c(TRUE, FALSE), each = 3))
  expect_identical(
    unname(km$dissimilarity_weights[4:6]), rep(0, 3)
  )
  expect_equal(prod(km$dissimilarity_weights[1:3]), 1)
  expect_identical(km$cluster, d$group)
  # as the k-means of the variables, from the same observations
  vectors <- fit(update(model, init = d$X[rows, ]), d$X)
  expect_identical(vectors$cluster, km$cluster)
  expect_equal(
    unname(km$dissimilarity_weights[1:3]),
    unname(vectors$variable_weights[1:3])
  )
})
