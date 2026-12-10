# Integer data weights must give the same results as replicating the data
# points.

replicate_rows <- function(X, weights) X[rep(seq_len(nrow(X)), times = weights), ]

for (mode in c("continuous", "stepwise")) {
  test_that(paste("weights in batchsom() act as replications:", mode), {
    withr::local_seed(10)
    d <- equivalence_data()
    rows <- sample(nrow(d$X), d$grid$size)
    args <- list(
      somgrid = d$grid, max.radius = d$max_radius, steps = d$steps,
      mode = mode
    )
    som <- do.call(batchsom, c(
      list(d$X, prototypes = d$X[rows, ], weights = d$weights), args
    ))
    som_rep <- do.call(batchsom, c(
      list(replicate_rows(d$X, d$weights), prototypes = d$X[rows, ]), args
    ))
    expect_equal(error.quantisation(som), error.quantisation(som_rep))
    expect_equal(error.kaskilagus(som), error.kaskilagus(som_rep))
    expect_equal(som$errors, som_rep$errors)
    expect_equal(som$classif[rep(seq_along(d$weights), d$weights)], som_rep$classif)
    expect_equal(som$prototypes, som_rep$prototypes)
  })
}

test_that("weights in batchkmeans() act as replications", {
  withr::local_seed(11)
  d <- equivalence_data()
  ncenters <- 4
  rows <- sample(nrow(d$X), ncenters)
  km <- batchkmeans(d$X, ncenters, prototypes = d$X[rows, ], weights = d$weights)
  km_rep <- batchkmeans(replicate_rows(d$X, d$weights), ncenters,
    prototypes = d$X[rows, ]
  )
  expect_equal(km$prototypes, km_rep$prototypes)
  expect_equal(km$errors, km_rep$errors)
  expect_equal(error.quantisation(km), error.quantisation(km_rep))
  expect_equal(km$classif[rep(seq_along(d$weights), d$weights)], km_rep$classif)
})

# Known gaps of the weights support (#13): these tests describe the expected
# behaviour and are skipped until it is implemented.

test_that("sominit.pca() uses the weights as replications", {
  skip("weights are not supported in the PCA initialisation (#13)")
  withr::local_seed(12)
  d <- equivalence_data()
  expect_equal(
    sominit.pca(d$X, d$grid, weights = d$weights)$prototypes,
    sominit.pca(replicate_rows(d$X, d$weights), d$grid)$prototypes
  )
})

test_that("the PCA initialisation agrees on numerical and relational data with weights", {
  skip("weights are handled differently by the PCA initialisations (#13)")
  withr::local_seed(13)
  d <- equivalence_data()
  numeric_init <- sominit.pca(d$X, d$grid, weights = d$weights)$prototypes
  relational_init <- sominit.pca(d$D, d$grid, weights = d$weights)$prototypes
  expect_equal(relational_init %*% d$X, numeric_init, ignore_attr = TRUE)
})

test_that("the quality measures of new data accept weights", {
  skip("weights are not supported for new data in the quality measures (#13)")
  withr::local_seed(14)
  d <- equivalence_data()
  som <- batchsom(d$X, d$grid)
  expect_equal(
    error.quantisation(som, d$X, weights = d$weights),
    error.quantisation(som, replicate_rows(d$X, d$weights))
  )
})
