# The decomposition of the distortion (#108).

#' Influences of the units of a map at a radius
#' @noRd
map_influences <- function(map, radius) {
  neighborhood(map$model$grid, radius, model_control(map$model)$kernel.fun,
    normalised = map$model$normalised
  )
}

#' The distortion and its terms computed from their definitions, cell by
#' cell and variable by variable (on the observed values)
#' @noRd
distortion_terms_ref <- function(map, X, radius, weights = rep(1, nrow(X))) {
  h <- map_influences(map, radius)
  M <- map$prototypes
  size <- nrow(M)
  # the best matching units, from the distances over the observed values
  squared <- t(apply(X, 1, function(x) colSums((t(M) - x)^2, na.rm = TRUE)))
  cells <- apply(squared, 1, which.min)
  terms <- matrix(0, size, 4, dimnames = list(NULL, c(
    "local_variance", "neighbourhood_variance", "neighbourhood_bias",
    "distortion"
  )))
  for (c in seq_len(size)) {
    H <- sum(h[c, ])
    for (d in seq_len(ncol(X))) {
      in_cell <- cells == c & !is.na(X[, d])
      if (!any(in_cell)) next
      x <- X[in_cell, d]
      w <- weights[in_cell]
      W <- sum(w)
      x_bar <- sum(w * x) / W
      m_bar <- sum(h[c, ] * M[, d]) / H
      terms[c, 1:3] <- terms[c, 1:3] + c(
        H * sum(w * (x - x_bar)^2),
        W * sum(h[c, ] * (M[, d] - m_bar)^2),
        W * H * (x_bar - m_bar)^2
      )
    }
    in_cell <- cells == c
    terms[c, 4] <- sum(weights[in_cell] *
      squared[in_cell, , drop = FALSE] %*% h[c, ])
  }
  terms / sum(weights)
}

#' The distortion of a map from the distances to its prototypes and the
#' units of its observations (those of the map for the training data)
#' @noRd
distortion_ref <- function(map, new_data = NULL, radius = NULL,
                           weights = NULL) {
  if (is.null(radius)) {
    radius <- map$model$radii[length(map$model$radii)]
  }
  h <- map_influences(map, radius)
  if (is.null(new_data)) {
    distances <- observation_distances(map, what = "test")
    unit <- map$unit
    weights <- measure_weights(map, weights, NULL)
  } else {
    distances <- observation_distances(map, new_data, what = "test")
    unit <- predict(map, new_data)$.unit
  }
  if (is.null(weights)) {
    weights <- rep(1, nrow(distances))
  }
  local <- rowSums(pmax(distances, 0) * h[unit, , drop = FALSE])
  sum(weights * local) / sum(weights)
}

#' The terms of a decomposition, as a matrix
#' @noRd
distortion_terms <- function(decomposition, distortion = FALSE) {
  columns <- c("local_variance", "neighbourhood_variance", "neighbourhood_bias")
  if (distortion) {
    columns <- c(columns, "distortion")
  }
  terms <- as.matrix(tidy(decomposition)[columns])
  rownames(terms) <- NULL
  terms
}

#' Expect the terms of a decomposition to sum to the distortion of the
#' map, which is not smaller than its energy
#' @noRd
expect_distortion_sum <- function(map, ...) {
  decomposition <- distortion_decomposition(map, ...)
  distortion <- distortion_ref(map, ...)
  expect_equal(sum(distortion_terms(decomposition)), distortion)
  expect_equal(sum(tidy(decomposition)$distortion), distortion)
  expect_equal(
    rowSums(distortion_terms(decomposition)), tidy(decomposition)$distortion
  )
  expect_gte(distortion, som_energy(map, ...) - 1e-12)
}

test_that("distortion_decomposition() follows the definitions of the terms", {
  data <- reference_data()
  for (grid in reference_grids()) {
    for (neighbourhood in c("gaussian", "linear", "zero_one")) {
      for (normalised in c(TRUE, FALSE)) {
        model <- som_model(grid,
          neighbourhood = neighbourhood,
          normalised = normalised, min_radius = 0.5
        )
        map <- fit(model, data$train, weights = data$weights)
        expect_equal(
          distortion_terms(distortion_decomposition(map), TRUE),
          distortion_terms_ref(map, data$train, 0.5, data$weights)
        )
        expect_equal(
          distortion_terms(
            distortion_decomposition(map, data$test, radius = 2), TRUE
          ),
          distortion_terms_ref(map, data$test, 2)
        )
        expect_distortion_sum(map)
        expect_distortion_sum(map, data$test, radius = 2)
      }
    }
  }
})

test_that("the cells of the decomposition are the best matching units", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex,
    neighbourhood = "linear", assignment = "heskes", min_radius = 1
  )
  map <- fit(model, data$train, weights = data$weights)
  units <- tidy(distortion_decomposition(map))
  expect_s3_class(units, "data.frame")
  expect_named(units, c(
    "unit", "weight", "local_variance", "neighbourhood_variance",
    "neighbourhood_bias", "distortion"
  ))
  expect_identical(units$unit, seq_len(map$model$grid$size))
  # the units of the map, whatever the radius (Heskes' rule is used by the
  # training only)
  expected <- tapply(data$weights, factor(map$unit, 1:12), sum, default = 0)
  for (radius in c(0, 1, 3)) {
    expect_equal(
      tidy(distortion_decomposition(map, radius = radius))$weight,
      as.vector(expected) / sum(data$weights)
    )
  }
  expect_equal(sum(units$weight), 1)
  # the units of predict() for new data
  predicted <- predict(map, data$test)$.unit
  expect_equal(
    tidy(distortion_decomposition(map, data$test))$weight,
    as.vector(table(factor(predicted, 1:12))) / nrow(data$test)
  )
  # glance() gives the totals and what they depend on
  totals <- glance(distortion_decomposition(map))
  expect_named(totals, c(
    "radius", "neighbourhood", "normalised", "distortion", "local_variance",
    "neighbourhood_variance", "neighbourhood_bias"
  ))
  expect_identical(totals$radius, 1)
  expect_identical(totals$neighbourhood, "linear")
  expect_true(totals$normalised)
  expect_equal(totals$local_variance, sum(units$local_variance))
  # Heskes' energy chooses the unit of each observation that minimises it
  expect_gt(totals$distortion, som_energy(map))
  expect_equal(
    glance(distortion_decomposition(map, radius = 0))$distortion,
    som_energy(map, radius = 0)
  )
  expect_false(
    glance(distortion_decomposition(fit(
      update(model, assignment = "single", normalised = FALSE), data$train
    )))$normalised
  )
})

test_that("normalised influences give the sum of squares within the cells", {
  data <- reference_data()
  model <- som_model(reference_grids()$rect, normalised = TRUE, min_radius = 1)
  map <- fit(model, data$train, weights = data$weights)
  X <- data$train
  w <- data$weights
  within <- sum(vapply(split(seq_len(nrow(X)), map$unit), function(cell) {
    centred <- sweep(X[cell, , drop = FALSE], 2, colSums(w[cell] *
      X[cell, , drop = FALSE]) / sum(w[cell]))
    sum(w[cell] * centred^2)
  }, double(1)))
  totals <- glance(distortion_decomposition(map))
  expect_equal(totals$local_variance, within / sum(w))
  # unnormalised influences weight the cells by the sums of their influences
  raw <- fit(update(model, normalised = FALSE), data$train,
    weights = data$weights
  )
  spread <- unname(rowSums(map_influences(raw, 1)))
  units <- tidy(distortion_decomposition(raw))
  expect_equal(
    units$local_variance / spread,
    tidy(distortion_decomposition(map))$local_variance
  )
})

test_that("without neighbourhood, the distortion is the local data variance", {
  data <- reference_data()
  model <- som_model(reference_grids()$rect, neighbourhood = "linear")
  map <- fit(model, data$train)
  totals <- glance(distortion_decomposition(map, radius = 0))
  expect_identical(totals$neighbourhood_variance, 0)
  expect_equal(totals$distortion, quantisation_error(map))
  # the batch prototypes are the means of their cells: no bias at radius 0
  expect_equal(totals$neighbourhood_bias, 0)
  # the organisation costs more as the radius grows
  costs <- vapply(1:3, function(radius) {
    glance(
      distortion_decomposition(map, radius = radius)
    )$neighbourhood_variance
  }, double(1))
  expect_true(all(diff(costs) > 0))
  # a single unit has no neighbourhood
  single <- fit(som_model(som_grid(1, 1)), data$train)
  totals <- glance(distortion_decomposition(single))
  expect_identical(totals$neighbourhood_variance, 0)
  expect_equal(totals$local_variance, quantisation_error(single))
})

test_that("distortion_decomposition() is exact with missing values", {
  withr::local_seed(108)
  data <- reference_data()
  X <- data$train
  X[sample(length(X), 30)] <- NA
  X[1, 2:4] <- NA
  map <- fit(som_model(reference_grids()$hex), X, weights = data$weights)
  expect_equal(
    distortion_terms(distortion_decomposition(map), TRUE),
    distortion_terms_ref(map, X, 0, data$weights)
  )
  expect_distortion_sum(map)
  expect_distortion_sum(map, X[1:20, ], radius = 1)
})

test_that("distortion_decomposition() uses the scaling and the weights", {
  withr::local_seed(109)
  d <- equivalence_data()
  map <- fit(som_model(d$grid, scaling = "unit_variance"), d$X)
  expect_distortion_sum(map)
  expect_equal(
    distortion_terms(distortion_decomposition(map, d$X)),
    distortion_terms(distortion_decomposition(map))
  )
  # integer weights replicate the observations
  replicated <- replicate_rows(d$X, d$weights)
  expect_equal(
    distortion_terms(distortion_decomposition(map, d$X, weights = d$weights)),
    distortion_terms(distortion_decomposition(map, replicated))
  )
})

test_that("the three types of data give the same decomposition", {
  withr::local_seed(110)
  d <- equivalence_data()
  map <- fit(som_model(d$grid), d$X, weights = d$weights)
  rmap <- fit(som_model(d$grid), d$D, weights = d$weights)
  kmap <- fit(som_model(d$grid), d$K, weights = d$weights)
  for (other in list(rmap, kmap)) {
    expect_distortion_sum(other)
    expect_distortion_sum(other, radius = 1.5)
    # the vector map of the same prototypes
    numeric <- map
    numeric$prototypes <- other$prototypes %*% d$X
    for (radius in c(0, 1.5)) {
      expect_equal(
        tidy(distortion_decomposition(other, radius = radius)),
        tidy(distortion_decomposition(numeric, radius = radius))
      )
    }
  }
})

test_that("distortion_decomposition() handles the other relational maps", {
  withr::local_seed(111)
  d <- equivalence_data()
  half <- seq_len(ncol(d$X) %/% 2)
  dissimilarities <- list(dist(d$X[, half]), dist(d$X[, -half]))
  multiple <- fit(som_model(d$grid), dissimilarities)
  expect_distortion_sum(multiple)
  adaptive <- fit(
    som_model(d$grid, algorithm = som_batch(adaptive = TRUE)),
    dissimilarities
  )
  expect_distortion_sum(adaptive)
  median <- fit(som_model(d$grid, algorithm = som_median()), d$D)
  expect_distortion_sum(median)
  # a contingency table: the rows and the columns on their own parts
  table <- table(
    sample(letters[1:8], 300, replace = TRUE),
    sample(LETTERS[1:6], 300, replace = TRUE)
  )
  korresp <- fit(som_model(som_grid(3, 2)), table)
  expect_distortion_sum(korresp)
  expect_distortion_sum(korresp, radius = 1)
})

test_that("non-Euclidean dissimilarities give terms that do not sum to the distortion", {
  withr::local_seed(112)
  d <- equivalence_data()
  D <- as.matrix(d$D)^0.3 + 0.5 * (as.matrix(d$D) > 0.6)
  map <- fit(som_model(d$grid), as.dist(D))
  decomposition <- suppressWarnings(
    distortion_decomposition(map, radius = 1)
  )
  units <- tidy(decomposition)
  # the distortion replaces the negative squared distances by zero, the
  # terms are the exact identity
  expect_equal(sum(units$distortion), distortion_ref(map, radius = 1))
  expect_true(all(is.finite(distortion_terms(decomposition))))
})

test_that("distortion_decomposition() checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  lean <- fit(model, data$train, keep_data = FALSE)
  expect_snapshot(distortion_decomposition(lean), error = TRUE)
  map <- fit(model, data$train)
  expect_snapshot(distortion_decomposition(map, radius = -1), error = TRUE)
  expect_snapshot(distortion_decomposition(map, weights = 1:2), error = TRUE)
  expect_snapshot(
    distortion_decomposition(map, data$test, weights = 1:2),
    error = TRUE
  )
  rmap <- fit(model, dist(data$train))
  expect_snapshot(
    distortion_decomposition(rmap, as.matrix(dist(data$train))),
    error = TRUE
  )
  expect_error(
    distortion_decomposition(rmap, as.matrix(dist(data$train))),
    class = "yasomi_error_unsupported"
  )
  rlean <- fit(model, dist(data$train), keep_data = FALSE)
  expect_snapshot(distortion_decomposition(rlean), error = TRUE)
  expect_error(
    distortion_decomposition(rlean),
    class = "yasomi_error_missing_data"
  )
})

test_that("a decomposition of the distortion is printed", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex,
    neighbourhood = "linear", assignment = "heskes", min_radius = 1
  )
  map <- fit(model, data$train)
  expect_snapshot(print(distortion_decomposition(map)))
  raw <- fit(
    som_model(reference_grids()$hex, normalised = FALSE, min_radius = 1),
    data$train
  )
  expect_snapshot(print(distortion_decomposition(raw)))
})

test_that("training_quality() gives the distortion and its terms on request", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex, algorithm = som_batch("stepwise")),
    data$train,
    weights = data$weights, keep_history = TRUE
  )
  terms <- c("local_variance", "neighbourhood_variance", "neighbourhood_bias")
  # not by default
  expect_false(any(c("distortion", terms) %in% names(training_quality(map))))
  quality <- training_quality(map, c("distortion", terms))
  expect_named(quality, c(
    "assignment", "step", "radius", "iteration", "stable", "distortion", terms
  ))
  expect_equal(rowSums(quality[terms]), quality$distortion)
  n <- nrow(quality)
  expect_equal(
    unlist(quality[n, c("distortion", terms)]),
    unlist(glance(distortion_decomposition(
      map,
      radius = quality$radius[n]
    ))[c("distortion", terms)])
  )
  # each assignment has its own best matching units
  for (k in c(2, 10)) {
    assigned <- map
    assigned$prototypes <- map$history[, , k]
    assigned$unit <- predict(assigned, data$train)$.unit
    expect_equal(
      quality$distortion[k],
      distortion_ref(assigned, radius = quality$radius[k])
    )
  }
  # the cost of the organisation decreases with the radius
  first <- quality$neighbourhood_variance[quality$step == 1]
  last <- quality$neighbourhood_variance[quality$step == max(quality$step)]
  expect_gt(mean(first), mean(last))
  # one term alone, and the relational map of the same data
  rmap <- fit(
    som_model(reference_grids()$hex, algorithm = som_batch("stepwise")),
    dist(data$train),
    weights = data$weights, keep_history = TRUE
  )
  rquality <- training_quality(rmap, c("distortion", terms))
  expect_equal(rowSums(rquality[terms]), rquality$distortion)
  expect_equal(rquality$distortion, quality$distortion)
  expect_named(
    training_quality(map, "local_variance"),
    c("assignment", "step", "radius", "iteration", "stable", "local_variance")
  )
})

test_that("fortify() gives the terms of the distortion on the grid", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  decomposition <- distortion_decomposition(map, radius = 1)
  cells <- grid_cells(map$model$grid)
  points <- ggplot2::fortify(decomposition)
  expect_named(points, c(names(cells), "term", "value", "relative"))
  expect_identical(nrow(points), 3L * nrow(cells))
  expect_identical(levels(points$term), c(
    "local variance", "neighbourhood variance", "neighbourhood bias"
  ))
  units <- tidy(decomposition)
  bias <- points[points$term == "neighbourhood bias", ]
  expect_equal(bias$value, units$neighbourhood_bias[bias$unit])
  expect_equal(range(bias$relative), c(0, 1))
})

test_that("the decomposition of the distortion is drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  decomposition <- distortion_decomposition(map, radius = 1)
  vdiffr::expect_doppelganger(
    "distortion decomposition",
    ggplot2::autoplot(decomposition)
  )
  vdiffr::expect_doppelganger(
    "distortion decomposition relative",
    ggplot2::autoplot(decomposition, common_scale = FALSE)
  )
  expect_snapshot(
    ggplot2::autoplot(decomposition, common_scale = NA),
    error = TRUE
  )
  map <- fit(
    som_model(reference_grids()$hex, algorithm = som_batch("stepwise")),
    data$train,
    keep_history = TRUE
  )
  vdiffr::expect_doppelganger(
    "training distortion terms",
    ggplot2::autoplot(training_quality(map, c(
      "distortion", "local_variance", "neighbourhood_variance",
      "neighbourhood_bias"
    )))
  )
})
