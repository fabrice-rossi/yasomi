# Integer data weights must give the same results as replicating the data
# points.

replicate_rows <- function(X, weights) X[rep(seq_len(nrow(X)), times = weights), ]

for (mode in c("continuous", "stepwise")) {
  test_that(paste("weights in fit() act as replications:", mode), {
    withr::local_seed(10)
    d <- equivalence_data()
    rows <- sample(nrow(d$X), d$grid$size)
    model <- equivalence_model(d, mode, d$X[rows, ])
    som <- fit(model, d$X, weights = d$weights)
    som_rep <- fit(model, replicate_rows(d$X, d$weights))
    expect_equal(quantisation_error(som), quantisation_error(som_rep))
    expect_equal(kaski_lagus_error(som), kaski_lagus_error(som_rep))
    expect_equal(som$trace$error, som_rep$trace$error)
    expect_equal(som$unit[rep(seq_along(d$weights), d$weights)], som_rep$unit)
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
  expect_equal(quantisation_error(km), quantisation_error(km_rep))
  expect_equal(km$classif[rep(seq_along(d$weights), d$weights)], km_rep$classif)
})

# Known gaps of the weights support (#13): these tests describe the expected
# behaviour and are skipped until it is implemented.

test_that("som_init_pca() uses the weights as replications", {
  skip("weights are not supported in the PCA initialisation (#13)")
  withr::local_seed(12)
  d <- equivalence_data()
  expect_equal(
    initial_prototypes(som_init_pca(), d$X, d$grid, d$weights),
    initial_prototypes(som_init_pca(), replicate_rows(d$X, d$weights), d$grid)
  )
})

test_that("the PCA initialisation agrees on numerical and relational data with weights", {
  skip("weights are handled differently by the PCA initialisations (#13)")
  withr::local_seed(13)
  d <- equivalence_data()
  numeric_init <- initial_prototypes(som_init_pca(), d$X, d$grid, d$weights)
  relational_init <- initial_prototypes(som_init_pca(), d$D, d$grid, d$weights)
  expect_equal(relational_init %*% d$X, numeric_init, ignore_attr = TRUE)
})

test_that("the quality measures of new data accept weights", {
  skip("weights are not supported for new data in the quality measures (#13)")
  withr::local_seed(14)
  d <- equivalence_data()
  som <- fit(som_model(d$grid), d$X)
  expect_equal(
    quantisation_error(som, d$X, weights = d$weights),
    quantisation_error(som, replicate_rows(d$X, d$weights))
  )
})
