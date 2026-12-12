test_that("the results do not depend on the number of threads (#67)", {
  d <- withr::with_seed(51, equivalence_data())
  for (assignment in c("single", "heskes")) {
    for (annealing in c("continuous", "stepwise")) {
      model <- som_model(d$grid,
        assignment = assignment,
        algorithm = som_batch(annealing)
      )
      single <- withr::with_options(
        list(yasomi.threads = 1),
        fit(model, d$X, weights = d$weights)
      )
      several <- withr::with_options(
        list(yasomi.threads = 3),
        fit(model, d$X, weights = d$weights)
      )
      expect_identical(several$prototypes, single$prototypes)
      expect_identical(several$unit, single$unit)
      expect_identical(several$trace, single$trace)
    }
  }
  map <- fit(som_model(d$grid), d$X)
  withr::local_options(yasomi.threads = 2)
  expect_identical(
    predict(map, d$X, second_unit = TRUE),
    withr::with_options(
      list(yasomi.threads = 1),
      predict(map, d$X, second_unit = TRUE)
    )
  )
  online <- som_model(d$grid, algorithm = som_online(iterations = 300))
  withr::local_seed(52)
  first <- fit(online, d$X)
  withr::local_seed(52)
  second <- withr::with_options(list(yasomi.threads = 1), fit(online, d$X))
  expect_identical(first$prototypes, second$prototypes)
})

test_that("the number of threads is checked", {
  map <- fit(som_model(som_grid(3, 2)), scale(iris[1:4]))
  withr::local_options(yasomi.threads = 0)
  expect_snapshot(predict(map, scale(iris[1:4])), error = TRUE)
  withr::local_options(yasomi.threads = "a")
  expect_snapshot(fit(som_model(som_grid(3, 2)), scale(iris[1:4])),
    error = TRUE
  )
  withr::local_options(yasomi.threads = 1:2)
  expect_snapshot(fit(som_model(som_grid(3, 2)), scale(iris[1:4])),
    error = TRUE
  )
})
