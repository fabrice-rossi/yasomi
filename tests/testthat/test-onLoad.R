test_that(".onLoad() registers som_clust() only when tidyclust is installed", {
  local_mocked_bindings(
    tidyclust_installed = function() FALSE,
    register_som_clust = function() stop("registered")
  )
  expect_no_error(.onLoad(NULL, "yasomi"))
})

test_that(".onLoad() registers som_clust() with tidyclust", {
  skip_if_not_installed("tidyclust")
  # a second registration (e.g. when yasomi is loaded again) changes nothing
  expect_no_error(.onLoad(NULL, "yasomi"))
  models <- modelenv::get_model_env()$models
  expect_equal(sum(models == "som_clust"), 1)
  engines <- modelenv::get_from_env("som_clust")
  expect_equal(engines$engine, "yasomi")
  expect_equal(engines$mode, "partition")
})

test_that("register_som_clust() declares the model to modelenv", {
  skip_if_not_installed("tidyclust")
  env <- modelenv::get_model_env()
  own <- grep("^som_clust", ls(env), value = TRUE)
  saved <- mget(c("models", own), envir = env)
  withr::defer(list2env(saved, envir = env))
  # forget the registration made when yasomi was loaded, then make it again
  rm(list = own, envir = env)
  env$models <- setdiff(env$models, "som_clust")
  register_som_clust()
  expect_setequal(env$models, saved$models)
  expect_setequal(grep("^som_clust", ls(env), value = TRUE), own)
  expect_equal(mget(own, envir = env), saved[own])
})
