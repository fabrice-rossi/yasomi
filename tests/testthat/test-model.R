test_that("som_model() resolves the defaults of the annealing", {
  grid <- reference_grids()$hex
  model <- som_model(grid)
  expect_s3_class(model, "som_model")
  max_radius <- 2 / 3 * grid$diam + 1
  expect_equal(model$max_radius, max_radius)
  expect_equal(model$steps, max(20, ceiling(5 * max_radius)))
  expect_equal(
    model$radii,
    max_radius * (1 / max_radius)^seq(0, 1, length.out = model$steps) - 1
  )
  # normalised influences by default, whatever the assignment rule (#116)
  expect_true(model$normalised)
  expect_true(som_model(grid, assignment = "heskes")$normalised)
  raw <- som_model(grid, normalised = FALSE)
  expect_false(raw$normalised)
  expect_true(update(raw, normalised = NULL)$normalised)
  stepwise <- som_model(grid, algorithm = som_batch("stepwise"))
  expect_equal(stepwise$steps, max(2, ceiling(2 * max_radius)))
  expect_equal(stepwise$algorithm$max_iter, 75)
  linear <- som_model(grid,
    max_radius = 3, min_radius = 1, steps = 5,
    decrease = "linear"
  )
  expect_equal(linear$radii, c(3, 2.5, 2, 1.5, 1))
})

test_that("som_model() gives Letrémy's annealing schedule (#76)", {
  # Letrémy's radius at the start of each step: from 4 down to 1 in the
  # first half of the training, 1/2 in the third quarter, 0 in the last
  model <- som_model(som_grid(8, 6), decrease = "letremy")
  expect_equal(model$max_radius, 4)
  expect_equal(model$min_radius, 0)
  expect_equal(model$steps, 20)
  expect_equal(
    model$radii,
    c(4, 3, 2, 2, 2, 1, 1, 1, 1, 1, rep(0.5, 5), rep(0, 5))
  )
  # the default initial radius: half the largest dimension, at least 1
  expect_equal(som_model(som_grid(9, 3), decrease = "letremy")$max_radius, 4)
  small <- som_model(som_grid(1, 1), decrease = "letremy", steps = 4)
  expect_equal(small$radii, c(1, 1, 0.5, 0))
  # a given initial radius, not necessarily whole
  stepwise <- som_model(som_grid(8, 6),
    decrease = "letremy", max_radius = 3.5,
    algorithm = som_batch("stepwise")
  )
  expect_equal(stepwise$steps, 7)
  expect_equal(stepwise$radii, c(3.5, 2, 1, 1, 0.5, 0.5, 0))
  # the radius j lasts from u = (R / j - 1) / (4 (R - 1)) on
  long <- som_model(som_grid(20, 20), decrease = "letremy", steps = 720)
  u <- (seq_len(720) - 1) / 720
  first_half <- u < 1 / 2
  starts <- vapply(
    1:10, function(j) min(u[first_half & long$radii == j]), 1
  )
  expect_equal(starts, ceiling(720 * (10 / (1:10) - 1) / 36) / 720)
  expect_identical(update(model, decrease = NULL)$decrease, "power")
})

test_that("Letrémy's schedule trains batch and online maps (#76)", {
  X <- reference_data()$train
  grid <- som_grid(4, 3, distance = "letremy")
  model <- som_model(grid, decrease = "letremy")
  map <- fit(model, X)
  expect_equal(map$model$radii, model$radii)
  # one epoch per radius, then the final assignment
  expect_equal(map$trace$radius, c(model$radii, 0))
  stepwise <- update(model, algorithm = som_batch("stepwise"))
  expect_equal(
    fit(stepwise, X)$prototypes, fit_som_r(stepwise, X)$prototypes,
    ignore_attr = TRUE
  )
  expect_snapshot(model)
})

#' Expect a model to give the same map with and without normalised
#' influences
#' @noRd
expect_same_training <- function(model, data, ...) {
  raw <- withr::with_seed(116, {
    fit(update(model, normalised = FALSE), data, ...)
  })
  normalised <- withr::with_seed(116, {
    fit(update(model, normalised = TRUE), data, ...)
  })
  expect_true(normalised$model$normalised)
  fitted <- setdiff(names(raw), "model")
  expect_identical(normalised[fitted], raw[fitted])
}

test_that("normalised does not change the training with the single rule (#116)", {
  data <- reference_data()
  grid <- reference_grids()$hex
  for (kernel in c("gaussian", "linear", "zero_one")) {
    for (annealing in c("continuous", "stepwise")) {
      model <- som_model(grid,
        neighbourhood = kernel,
        algorithm = som_batch(annealing)
      )
      expect_same_training(model, data$train, weights = data$weights)
      expect_same_training(model, dist(data$train))
      expect_same_training(model, as_kernel_matrix(tcrossprod(data$train)))
    }
  }
  # the adaptive weights of the variables and of several dissimilarities
  # used the normalised influences
  adaptive <- som_model(grid, algorithm = som_batch(adaptive = TRUE))
  expect_same_training(adaptive, data$train)
  expect_same_training(
    adaptive, list(dist(data$train[, 1:2]), dist(data$train[, 3:4]))
  )
  zero_one <- update(adaptive, neighbourhood = "zero_one")
  expect_same_training(zero_one, data$train)
  # the robust, median, online and contingency table maps
  expect_same_training(
    som_model(grid, algorithm = som_batch(robust = "huber")), data$train
  )
  expect_same_training(
    som_model(grid, neighbourhood = "zero_one", algorithm = som_median()),
    dist(data$train)
  )
  expect_same_training(
    som_model(grid, algorithm = som_online()), data$train
  )
  table <- withr::with_seed(116, table(
    sample(letters[1:8], 300, replace = TRUE),
    sample(LETTERS[1:6], 300, replace = TRUE)
  ))
  expect_same_training(
    som_model(som_grid(3, 2), neighbourhood = "zero_one"), table
  )
})

test_that("update() resolves the defaults again", {
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = 7)
  stepwise <- update(model, algorithm = som_batch("stepwise"))
  expect_equal(stepwise$steps, 7)
  expect_equal(stepwise$algorithm$annealing, "stepwise")
  # a default follows the arguments it depends on, NULL restores a default
  larger <- update(model, grid = som_grid(10, 10), steps = NULL)
  expect_equal(larger$max_radius, 2 / 3 * som_grid(10, 10)$diam + 1)
  expect_equal(larger$steps, max(20, ceiling(5 * larger$max_radius)))
  heskes <- update(model, assignment = "heskes")
  expect_true(heskes$normalised)
  expect_identical(update(model), model)
  # NULL restores any default
  given <- update(model, init = matrix(0, grid$size, 2), neighbourhood = "linear")
  expect_identical(
    update(given, init = NULL, neighbourhood = NULL, steps = NULL),
    som_model(grid)
  )
})

test_that("the building blocks describe themselves", {
  grid <- reference_grids()$hex
  expect_snapshot({
    som_model(grid)
    som_model(grid,
      neighbourhood = "zero_one", assignment = "heskes", steps = 4,
      algorithm = som_batch("stepwise", max_iter = 10),
      init = som_init_random("partition")
    )
    som_batch()
    som_batch("stepwise")
    som_batch("stepwise", max_iter = 1)
    som_init_pca()
    som_init_random()
    som_init_given(matrix(0, 12, 4))
  })
  expect_output(expect_invisible(print(som_model(grid))))
  expect_output(expect_invisible(print(som_batch())))
  expect_output(expect_invisible(print(som_init_pca())))
})

test_that("validate_som_model() checks the components", {
  model <- som_model(reference_grids()$hex)
  expect_identical(validate_som_model(model), model)
  reversed <- model
  reversed$radii <- rev(model$radii)
  no_init <- model
  no_init$init <- "pca"
  expect_snapshot(error = TRUE, {
    validate_som_model(list())
    validate_som_model(reversed)
    validate_som_model(no_init)
  })
})

test_that("som_init_given() accepts a fitted map", {
  data <- reference_data()
  grid <- reference_grids()$hex
  map <- fit(som_model(grid), data$train)
  init <- som_init_given(map)
  expect_s3_class(init, "som_init_given")
  expect_equal(init$prototypes, map$prototypes)
  expect_equal(initial_prototypes(map, data$train, grid), map$prototypes)
  # resuming the training from the final prototypes
  resumed <- fit(
    som_model(grid, steps = 2, max_radius = 1, init = map),
    data$train
  )
  expect_lte(quantisation_error(resumed), quantisation_error(map) + 1e-10)
})

test_that("som_init_pca() handles one variable and grids with one row (#42)", {
  data <- reference_data()
  # one variable: the grid is laid along the only principal axis
  x <- data$train[, 1, drop = FALSE]
  init <- initial_prototypes(som_init_pca(), x, som_grid(3, 2))
  expect_equal(dim(init), c(6L, 1L))
  expect_true(all(is.finite(init)))
  expect_equal(init[1:3, ], init[4:6, ])
  expect_equal(mean(init), mean(x))
  # the same points with dissimilarities or a kernel, up to the direction
  # of the axis
  same_points <- function(points) {
    expect_equal(sort(c(points - mean(x))), sort(c(init - mean(x))))
  }
  coef_dist <- initial_prototypes(som_init_pca(), dist(x), som_grid(3, 2))
  same_points(coef_dist %*% x)
  coef_kernel <- initial_prototypes(
    som_init_pca(), as_kernel_matrix(tcrossprod(x)), som_grid(3, 2)
  )
  same_points(coef_kernel %*% x)
  # one row: the chain goes through the centre of the data
  pc <- stats::prcomp(data$train)
  for (grid in list(som_grid(5, 1), som_grid(1, 5))) {
    init <- initial_prototypes(som_init_pca(), data$train, grid)
    centred <- scale(init, center = pc$center, scale = FALSE)
    expect_equal(c(centred %*% pc$rotation[, 2]), rep(0, 5))
  }
})

test_that("som_init_pca() lays the first axis along the longest side", {
  data <- reference_data()
  wide <- som_grid(5, 3)
  tall <- som_grid(3, 5)
  # the unit (x, y) of the wide grid is the unit (y, x) of the tall grid
  transposed <- match(
    paste(wide$pts[, 1], wide$pts[, 2]),
    paste(tall$pts[, 2], tall$pts[, 1])
  )
  for (type in c("numeric", "relational", "kernel")) {
    typed <- reference_typed_data(type, data)
    expect_equal(
      initial_prototypes(som_init_pca(), typed, tall)[transposed, ],
      initial_prototypes(som_init_pca(), typed, wide)
    )
  }
})

test_that("fit() accepts data frames and keeps the names of the variables", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  X <- data$train
  colnames(X) <- c("a", "b", "c", "d")
  map <- fit(model, X)
  map_df <- fit(model, as.data.frame(X))
  expect_equal(map_df$prototypes, map$prototypes)
  expect_equal(colnames(map$prototypes), colnames(X))
  expect_equal(map_df$data, X)
  # a numeric vector is a single variable (the PCA initialisation needs two)
  random <- update(model, init = som_init_random())
  expect_equal(ncol(fit(random, X[, 1])$prototypes), 1)
})

test_that("fit() stores the data on request, and the weights always (#13)", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  map <- fit(model, data$train, weights = data$weights)
  expect_equal(map$data, data$train)
  expect_equal(map$weights, data$weights)
  expect_null(fit(model, data$train)$weights)
  light <- fit(model, data$train, weights = data$weights, keep_data = FALSE)
  expect_null(light$data)
  expect_equal(light$weights, data$weights)
  expect_equal(light$prototypes, map$prototypes)
  # the measures of a relational map use the weights without the data
  rmodel <- som_model(reference_grids()$hex, init = som_init_given(
    reference_prototypes("relational", reference_grids()$hex, data)
  ))
  D <- dist(data$train)
  rmap <- fit(rmodel, D, weights = data$weights)
  rlight <- fit(rmodel, D, weights = data$weights, keep_data = FALSE)
  expect_null(rlight$data)
  expect_equal(kaski_lagus_error(rlight), kaski_lagus_error(rmap))
})

test_that("fit() records the training in its trace", {
  data <- reference_data()
  for (type in c("numeric", "relational", "kernel")) {
    map <- fit_reference_map(type)
    expect_s3_class(map, c(paste0("som_", c(
      numeric = "numeric", relational = "relational", kernel = "kernel"
    )[[type]]), "som_fit"))
    expect_true(is.data.frame(map$trace))
    expect_true(all(
      c("step", "radius", "iteration", "error", "stable") %in%
        names(map$trace)
    ))
    expect_equal(sort(unique(map$trace$radius), decreasing = TRUE), map$model$radii)
    expect_type(map$unit, "integer")
  }
})
