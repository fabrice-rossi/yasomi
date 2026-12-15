tune_reference <- function(..., steps = 10) {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = steps)
  radii <- seq(2, 2 / 3 * grid$diam, length.out = 3)
  list(
    tune = som_tune(model, data$train, max_radius = radii, ...),
    data = data, model = model, radii = radii
  )
}

test_that("som_tune() fits every configuration", {
  res <- tune_reference(neighbourhood = c("gaussian", "linear"))
  tune <- res$tune
  expect_s3_class(tune, "som_tune")
  results <- tune$results
  expect_named(results, c(
    "max_radius", "neighbourhood", "run", "criterion", "quantisation_error"
  ))
  expect_identical(nrow(results), 6L)
  expect_equal(results$max_radius, rep(res$radii, 2))
  expect_identical(results$neighbourhood, rep(c("gaussian", "linear"), each = 3))
  expect_identical(results$run, rep(1L, 6))
  expect_identical(tune$parameters, c("max_radius", "neighbourhood"))
  expect_true(tune$is_quantisation)
  expect_identical(tune$criterion, "quantisation_error")
  expect_equal(results$quantisation_error, results$criterion)
  expect_identical(tune$best_index, which.min(results$criterion))
  expect_equal(quantisation_error(tune$best), min(results$criterion))
  # each configuration is the fit of the updated model
  for (i in seq_len(nrow(results))) {
    model <- update(res$model,
      max_radius = results$max_radius[i],
      neighbourhood = results$neighbourhood[i]
    )
    expect_equal(
      results$criterion[i],
      quantisation_error(fit(model, res$data$train))
    )
  }
})

test_that("som_tune() accepts another criterion", {
  res <- tune_reference(criterion = kaski_lagus_error)
  tune <- res$tune
  expect_false(tune$is_quantisation)
  expect_identical(tune$criterion, "kaski_lagus_error")
  best <- tune$best_index
  expect_equal(tune$results$criterion[best], kaski_lagus_error(tune$best))
  expect_equal(
    tune$results$quantisation_error[best],
    quantisation_error(tune$best)
  )
})

test_that("som_tune() uses the assignment rule (#30)", {
  res <- tune_reference(assignment = c("single", "heskes"))
  results <- res$tune$results
  expect_identical(results$assignment, rep(c("single", "heskes"), each = 3))
  heskes <- update(res$model, assignment = "heskes", max_radius = res$radii[1])
  expect_equal(
    results$criterion[4],
    quantisation_error(fit(heskes, res$data$train))
  )
  expect_false(isTRUE(all.equal(results$criterion[1], results$criterion[4])))
})

test_that("som_tune() tunes several initialisation methods (#39)", {
  withr::local_seed(1)
  res <- tune_reference(
    init = list(som_init_pca(), som_init_random()),
    n_init = 2
  )
  results <- res$tune$results
  # the PCA initialisation is fitted once per radius, the random one twice
  expect_identical(nrow(results), 9L)
  expect_false(anyNA(results$criterion))
  expect_identical(
    results$init,
    rep(c("principal component analysis", "random (observations)"), c(3, 6))
  )
  expect_identical(results$run, c(1L, 1L, 1L, 1L, 2L, 1L, 2L, 1L, 2L))
  expect_identical(results$max_radius, res$radii[c(1:3, 1, 1, 2, 2, 3, 3)])
})

test_that("som_tune() repeats the online fits, even from the PCA (#84)", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 3)
  withr::local_seed(3)
  expect_no_warning(
    res <- som_tune(model, data$train,
      algorithm = list(som_batch(), som_online(iterations = 200)),
      n_init = 3
    )
  )
  results <- res$results
  # the batch map from the PCA once, the online one three times
  expect_identical(
    results$algorithm,
    rep(c("batch (continuous)", "online"), c(1, 3))
  )
  expect_identical(results$run, c(1L, 1:3))
  # the online fits differ: their presentations are random
  online <- results$criterion[results$algorithm == "online"]
  expect_gt(length(unique(online)), 1L)
})

test_that("som_tune() fits a model alone and describes other values", {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = 5, init = som_init_random())
  withr::local_seed(2)
  alone <- som_tune(model, data$train, n_init = 3)
  expect_identical(alone$parameters, character())
  expect_named(alone$results, c("run", "criterion", "quantisation_error"))
  expect_identical(alone$results$run, 1:3)
  algorithms <- som_tune(update(model, init = NULL), data$train,
    algorithm = list(som_batch("continuous"), som_batch("stepwise")),
    steps = list(NULL, 4)
  )
  expect_identical(
    algorithms$results$algorithm,
    rep(c("batch (continuous)", "batch (stepwise)"), 2)
  )
  expect_identical(algorithms$results$steps, rep(c("default", "4"), each = 2))
  grids <- som_tune(update(model, init = NULL), data$train,
    grid = list(grid, som_grid(3, 3))
  )
  expect_identical(
    grids$results$grid,
    c("4 x 3 hexagonal", "3 x 3 rectangular")
  )
  expect_identical(grids$best$model$grid, grids$best$model$grid)
  inits <- som_tune(update(model, init = NULL), data$train,
    init = list(som_init_pca(), reference_prototypes("numeric", grid, data))
  )
  expect_identical(
    inits$results$init,
    c("principal component analysis", "given prototypes")
  )
  # other values are described by their class
  expect_identical(tune_label(list(1, 2)), "list")
})

test_that("som_tune() checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 5)
  expect_snapshot(error = TRUE, {
    som_tune(model, data$train, c(2, 3))
    som_tune(model, data$train, radius = c(2, 3))
    som_tune(model, data$train, max_radius = c(2, 3), max_radius = 4)
    som_tune(model, data$train, max_radius = numeric())
    som_tune(model, data$train, max_radius = c(2, -1))
    som_tune(model, data$train, criterion = "quantisation")
    som_tune(model, data$train, criterion = function(map) 1:2)
    som_tune(model, data$train, weights = 1:3)
    som_tune(reference_grids()$hex, data$train)
  })
  expect_snapshot(som_tune(model, data$train, n_init = 2))
  expect_warning(som_tune(model, data$train, n_init = 2),
    class = "yasomi_warning_deterministic"
  )
})

test_that("print() describes the tuning results", {
  res <- tune_reference(neighbourhood = c("gaussian", "linear"))
  expect_snapshot(print(res$tune))
  kl <- tune_reference(criterion = kaski_lagus_error)
  expect_snapshot(print(kl$tune))
})

test_that("pareto_ranks() sorts the points into fronts (#110)", {
  set.seed(2)
  for (d in 2:3) {
    # integer values: ties and identical points
    objectives <- matrix(sample(0:4, 40 * d, replace = TRUE), ncol = d)
    objectives[c(3, 17), 2] <- NA
    ranks <- pareto_ranks(objectives)
    expect_identical(which(is.na(ranks)), c(3L, 17L))
    complete <- which(!is.na(ranks))
    dominance <- dominance_ref(objectives[complete, ])
    rank <- ranks[complete]
    for (j in seq_along(complete)) {
      dominating <- which(dominance[, j])
      # no point of a front is dominated by a point of the same front or a
      # later one
      expect_true(all(rank[dominating] < rank[j]))
      # a point of a later front is dominated by one of the previous front
      if (rank[j] > 1L) {
        expect_true(any(rank[dominating] == rank[j] - 1L))
      }
    }
  }
  expect_identical(pareto_ranks(matrix(1, 1, 2)), 1L)
})

test_that("som_tune() records measures and their Pareto front (#110)", {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = 10)
  radii <- c(0, 0.5, 1, 1.5)
  spread <- function(map) -sum(apply(map$prototypes, 2, stats::sd))
  tune <- som_tune(model, data$train,
    min_radius = radii, criterion = kaski_lagus_error,
    measures = list("organisation", "size", "quantisation_error",
      spread = spread
    )
  )
  results <- tune$results
  expect_named(results, c(
    "min_radius", "run", "criterion", "quantisation_error", "organisation",
    "size", "spread", "front", "pareto"
  ))
  expect_identical(tune$objectives, c(
    criterion = "min", organisation = "max", size = "min",
    quantisation_error = "min", spread = "min"
  ))
  maps <- lapply(radii, function(radius) {
    fit(update(model, min_radius = radius), data$train)
  })
  expect_equal(results$organisation, vapply(maps, function(map) {
    glance(co_ranking(map, level = "prototypes"))$auc
  }, numeric(1)))
  expect_equal(results$size, rep(grid$size, 4))
  expect_equal(results$spread, vapply(maps, spread, numeric(1)))
  expect_equal(results$quantisation_error, vapply(
    maps, quantisation_error,
    numeric(1)
  ))
  # the front, from the definition of dominance
  objectives <- cbind(
    results$criterion, -results$organisation, results$size,
    results$quantisation_error, results$spread
  )
  dominated <- colSums(dominance_ref(objectives)) > 0
  expect_identical(results$pareto, !dominated)
  expect_identical(results$pareto, results$front == 1L)
  # the maps of the front
  front <- which(results$pareto)
  expect_named(tune$front_maps, as.character(front))
  for (k in front) {
    expect_equal(
      tune$front_maps[[as.character(k)]]$prototypes,
      maps[[k]]$prototypes
    )
  }
  # without measures, nothing changes
  plain <- som_tune(model, data$train, min_radius = radii)
  expect_named(plain$results, c(
    "min_radius", "run", "criterion", "quantisation_error"
  ))
  expect_null(plain$objectives)
  expect_null(plain$front_maps)
})

test_that("the maps of the front follow the random fits (#110)", {
  data <- reference_data()
  model <- som_model(reference_grids()$rect,
    steps = 5,
    init = som_init_random()
  )
  set.seed(5)
  tune <- som_tune(model, data$train,
    min_radius = c(0, 1), n_init = 6,
    measures = c("organisation", "topographic_error")
  )
  results <- tune$results
  objectives <- cbind(
    results$criterion, -results$organisation, results$topographic_error
  )
  expect_identical(results$pareto, colSums(dominance_ref(objectives)) == 0)
  expect_named(tune$front_maps, as.character(which(results$pareto)))
  for (k in which(results$pareto)) {
    map <- tune$front_maps[[as.character(k)]]
    expect_equal(quantisation_error(map), results$criterion[k])
    expect_equal(topographic_error(map), results$topographic_error[k])
  }
})

test_that("a fit with a missing measure is not on the front (#110)", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 5)
  missing <- function(map) {
    if (map$model$min_radius == 0) NA_real_ else map$model$min_radius
  }
  tune <- som_tune(model, data$train,
    min_radius = c(0, 0.5, 1), measures = list(radius = missing)
  )
  expect_identical(tune$results$front, c(NA, 1L, 2L))
  expect_identical(tune$results$pareto, c(FALSE, TRUE, FALSE))
  expect_named(tune$front_maps, "2")
})

test_that("som_tune() checks its measures (#110)", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 5)
  expect_snapshot(error = TRUE, {
    som_tune(model, data$train, measures = 1)
    som_tune(model, data$train, measures = character())
    som_tune(model, data$train, measures = "trustworthiness")
    som_tune(model, data$train, measures = list(function(map) 1))
    som_tune(model, data$train, measures = c("size", "size"))
    som_tune(model, data$train,
      min_radius = c(0, 1),
      measures = list(min_radius = function(map) 1, run = function(map) 2)
    )
    som_tune(model, data$train,
      measures = list(quantisation_error = function(map) 1)
    )
    som_tune(model, data$train, measures = list(two = function(map) 1:2))
  })
  # a known measure under another name
  tune <- som_tune(model, data$train,
    min_radius = c(0, 1), measures = list(units = "size")
  )
  expect_identical(tune$objectives, c(criterion = "min", units = "min"))
})

test_that("print() describes the Pareto front (#110)", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 10)
  tune <- som_tune(model, data$train,
    min_radius = c(0, 0.5, 1, 1.5), measures = "organisation"
  )
  expect_snapshot(print(tune))
})
