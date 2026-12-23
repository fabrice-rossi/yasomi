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
    som_model(grid, algorithm = som_batch(robust = som_robust("huber"))), data$train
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
    som_init_pca("exact")
    som_init_pca("randomised")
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

test_that("the randomised PCA gives the exact initialisation (#89)", {
  X <- scale(na.omit(countries[, 8:26]))
  weights <- withr::with_seed(4, stats::runif(nrow(X)))
  grids <- list(
    som_grid(8, 6, topology = "hexagonal"),
    som_grid(8, 1, wrap = "horizontal"),
    som_grid(8, 6, wrap = "vertical"),
    som_grid(8, 6, topology = "hexagonal", wrap = "both"),
    som_sphere(2)
  )
  typed <- list(X, dist(X), as_kernel_matrix(tcrossprod(X)))
  for (grid in grids) {
    for (data in typed) {
      for (w in list(NULL, weights)) {
        expect_equal(
          initial_prototypes(som_init_pca("randomised"), data, grid, w),
          initial_prototypes(som_init_pca(), data, grid, w),
          tolerance = 1e-4
        )
      }
    }
  }
  # the axes themselves, on the countries, whose second and third
  # eigenvalues are close
  exact <- weighted_pca(X, weights)
  randomised <- weighted_pca(X, weights, axes = 4)
  expect_equal(randomised$sdev, exact$sdev[1:4])
  expect_equal(randomised$rotation, exact$rotation[, 1:4], tolerance = 1e-4)
  # a small matrix: the subspace is the whole space
  small <- randomised_eigen(function(v) diag(3:1) %*% v, 3, 2)
  expect_equal(small$values, c(3, 2))
  expect_equal(abs(small$vectors), diag(3)[, 1:2])
})

test_that("som_init_pca() is randomised above 2000 rows by default (#89)", {
  grid <- som_grid(4, 3)
  wide <- matrix(0, 3, 2001)
  narrow <- matrix(0, 3, 2000)
  expect_identical(pca_axes(som_init_pca(), wide, grid), 2L)
  expect_null(pca_axes(som_init_pca(), narrow, grid))
  expect_null(pca_axes(som_init_pca("exact"), wide, grid))
  expect_identical(pca_axes(som_init_pca("randomised"), narrow, grid), 2L)
  # the number of observations of dissimilarities and kernels
  large <- dist(seq_len(2001))
  expect_identical(pca_axes(som_init_pca(), large, som_sphere(2)), 3L)
  expect_null(pca_axes(som_init_pca(), dist(seq_len(2000)), grid))
  # an initialisation created before the argument method
  former <- structure(list(), class = c("som_init_pca", "som_init"))
  expect_identical(pca_axes(former, wide, grid), 2L)
  expect_identical(init_description(former), init_description(som_init_pca()))
})

test_that("the randomised PCA does not change the random numbers (#89)", {
  X <- reference_data()$train
  grid <- som_grid(4, 3)
  first <- withr::with_seed(3, {
    initial_prototypes(som_init_pca("randomised"), X, grid)
    stats::runif(2)
  })
  expect_identical(first, withr::with_seed(3, stats::runif(2)))
  # the same initialisation whatever the generator of the session
  sample_init <- withr::with_seed(
    3,
    initial_prototypes(som_init_pca("randomised"), dist(X), grid),
    .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Box-Muller"
  )
  expect_identical(
    sample_init,
    initial_prototypes(som_init_pca("randomised"), dist(X), grid)
  )
  # without a seed, none is left
  withr::local_preserve_seed()
  if (exists(".Random.seed", globalenv())) {
    rm(".Random.seed", envir = globalenv())
  }
  initial_prototypes(som_init_pca("randomised"), X, grid)
  expect_false(exists(".Random.seed", globalenv()))
})

test_that("the randomised PCA does not check the kernel (#89)", {
  K <- as_kernel_matrix(eurodist)
  grid <- som_grid(3, 2)
  expect_warning(
    initial_prototypes(som_init_pca(), K, grid),
    class = "yasomi_warning_negative"
  )
  expect_no_warning(initial_prototypes(som_init_pca("randomised"), K, grid))
  expect_snapshot(error = TRUE, som_init_pca("lanczos"))
})

#' The plane of som_init_layout(), computed from its definition: the
#' layout on its principal axes, each oriented so that its largest absolute
#' score is positive, the first one along the longest side of the grid,
#' stretched onto the extent of the units
#' @noRd
layout_plane_ref <- function(layout, grid) {
  centred <- scale(layout, scale = FALSE)
  plane <- centred %*% eigen(crossprod(centred), symmetric = TRUE)$vectors
  for (j in 1:2) {
    if (plane[which.max(abs(plane[, j])), j] < 0) plane[, j] <- -plane[, j]
  }
  if (diff(range(grid$pts[, 2])) > diff(range(grid$pts[, 1]))) {
    plane <- plane[, 2:1]
  }
  for (j in 1:2) {
    target <- range(grid$pts[, j])
    plane[, j] <- target[1] + diff(target) *
      (plane[, j] - min(plane[, j])) / diff(range(plane[, j]))
  }
  plane
}

test_that("som_init_layout() starts the units from their nearest observations (#170)", {
  data <- reference_data()
  X <- data$train
  layout <- stats::cmdscale(dist(X, method = "manhattan"))
  init <- som_init_layout(layout, neighbours = 5)
  expect_s3_class(init, c("som_init_layout", "som_init"))
  expect_identical(som_init_layout(as.data.frame(layout), 5), init)
  for (grid in list(som_grid(6, 4, topology = "hexagonal"), som_grid(3, 7))) {
    plane <- layout_plane_ref(layout, grid)
    nearest <- apply(grid$pts, 1, function(unit) {
      order(colSums((t(plane) - unit)^2))[1:5]
    })
    expected <- t(apply(nearest, 2, function(i) colMeans(X[i, ])))
    prototypes <- initial_prototypes(init, X, grid)
    expect_equal(prototypes, expected, ignore_attr = TRUE)
    expect_identical(colnames(prototypes), colnames(X))
    # convex combinations of the observations for the other types
    for (type in c("relational", "kernel")) {
      coefficients <- initial_prototypes(
        init, reference_typed_data(type, data), grid
      )
      expect_equal(rowSums(coefficients), rep(1, grid$size))
      expect_equal(sum(coefficients > 0), 5 * grid$size)
      expect_equal(coefficients %*% X, prototypes, ignore_attr = TRUE)
    }
  }
  # weighted means of the nearest observations of positive weight
  grid <- som_grid(6, 4, topology = "hexagonal")
  weights <- rep(c(0, 1, 3), length.out = nrow(X))
  plane <- layout_plane(layout, grid, weights)
  positive <- which(weights > 0)
  expected <- t(apply(grid$pts, 1, function(unit) {
    i <- positive[order(colSums((t(plane[positive, ]) - unit)^2))[1:5]]
    colSums(X[i, ] * weights[i]) / sum(weights[i])
  }))
  expect_equal(
    initial_prototypes(init, X, grid, weights = weights), expected,
    ignore_attr = TRUE
  )
  # a map started from the layout
  map <- fit(som_model(grid, init = init, max_radius = 2), X)
  expect_s3_class(map, "som_numeric")
  torus <- som_grid(6, 4, topology = "hexagonal", wrap = "both")
  expect_no_error(fit(som_model(torus, init = init, max_radius = 2), X))
  expect_snapshot(print(init))
})

test_that("som_init_layout() starts a map of a contingency table (#170)", {
  counts <- matrix(c(10, 2, 1, 3, 8, 2, 1, 4, 9, 6, 1, 2), 4)
  table <- as.table(provideDimnames(counts, base = list(letters, LETTERS)))
  # the rows of the table, then its columns
  layout <- rbind(
    cbind(seq_len(4), 0), cbind(seq_len(3), 1)
  )
  model <- som_model(som_grid(3, 2),
    init = som_init_layout(layout, neighbours = 2), max_radius = 1.5
  )
  map <- fit(model, table)
  expect_s3_class(map, "som_korresp")
})

test_that("a layout on a line is laid across the middle of the grid (#170)", {
  grid <- som_grid(6, 4)
  layout <- cbind(c(3, 1, 4, 1, 5, 9, 2, 6), 0)
  plane <- layout_plane(layout, grid, NULL)
  # the line goes along the longest side, at the middle of the other one
  expect_equal(range(plane[, 1]), range(grid$pts[, 1]))
  expect_equal(plane[, 2], rep(mean(range(grid$pts[, 2])), nrow(layout)))
  expect_equal(order(plane[, 1]), order(layout[, 1]))
})

test_that("som_init_layout() checks its arguments (#170)", {
  data <- reference_data()
  X <- data$train
  layout <- stats::cmdscale(dist(X))
  missing <- layout
  missing[3, 2] <- NA
  expect_snapshot(error = TRUE, {
    som_init_layout("layout")
    som_init_layout(layout[, 1, drop = FALSE])
    som_init_layout(missing)
    som_init_layout(layout, neighbours = 0)
    initial_prototypes(som_init_layout(layout[-1, ]), X, som_grid(3, 2))
    initial_prototypes(som_init_layout(layout, 20), X, som_grid(3, 2),
      weights = c(rep(1, 10), rep(0, nrow(X) - 10))
    )
    fit(som_model(som_sphere(1), init = som_init_layout(layout)), X)
    kmeans_model(3, init = som_init_layout(layout))
  })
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
