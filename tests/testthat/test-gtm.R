# The generative topographic mapping (#157).

#' The EM algorithm of the GTM written observation by observation from
#' Bishop, Svensén and Williams (1998, 1998b): responsibilities on the
#' observed variables, expected values of the missing ones given each
#' unit in the M step; the data and the mapping are centred on the
#' weighted means of the variables, as in fit.gtm_model()
#' @noRd
gtm_em_r <- function(data, weights, phi, mapping, beta, regularisation,
                     iterations) {
  n <- nrow(data)
  dimension <- ncol(data)
  units <- nrow(phi)
  if (is.null(weights)) weights <- rep(1, n)
  centre <- vapply(seq_len(dimension), function(d) {
    observed <- !is.na(data[, d])
    sum(weights[observed] * data[observed, d]) / sum(weights[observed])
  }, double(1))
  data <- sweep(data, 2, centre)
  mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] - centre
  log_likelihoods <- double(iterations + 1)
  betas <- double(iterations + 1)
  for (iteration in 0:iterations) {
    y <- phi %*% mapping
    r <- matrix(0, n, units)
    log_likelihood <- 0
    for (i in seq_len(n)) {
      o <- !is.na(data[i, ])
      squared <- vapply(seq_len(units), function(k) {
        sum((data[i, o] - y[k, o])^2)
      }, double(1))
      densities <- (beta / (2 * pi))^(sum(o) / 2) * exp(-beta / 2 * squared)
      log_likelihood <- log_likelihood +
        weights[i] * log(mean(densities))
      r[i, ] <- densities / sum(densities)
    }
    log_likelihoods[iteration + 1] <- log_likelihood
    betas[iteration + 1] <- beta
    if (iteration == iterations) break
    g <- colSums(weights * r)
    targets <- matrix(0, units, dimension)
    for (i in seq_len(n)) {
      completed <- matrix(data[i, ], units, dimension, byrow = TRUE)
      missing <- is.na(data[i, ])
      completed[, missing] <- y[, missing]
      targets <- targets + weights[i] * r[i, ] * completed
    }
    mapping <- solve(
      t(phi) %*% diag(g) %*% phi + diag(regularisation / beta, ncol(phi)),
      t(phi) %*% targets
    )
    updated <- phi %*% mapping
    expected <- 0
    for (i in seq_len(n)) {
      o <- !is.na(data[i, ])
      for (k in seq_len(units)) {
        expected <- expected + weights[i] * r[i, k] * (
          sum((data[i, o] - updated[k, o])^2) +
            sum((y[k, !o] - updated[k, !o])^2 + 1 / beta)
        )
      }
    }
    beta <- sum(weights) * dimension / expected
  }
  list(
    prototypes = sweep(y, 2, centre, "+"), beta = beta,
    log_likelihood = log_likelihoods, betas = betas
  )
}

test_that("the GTM reproduces the outputs of ugtm (#157)", {
  ref <- readRDS(test_path("fixtures", "gtm-reference.rds"))
  model <- gtm_model(som_grid(6, 6),
    basis = som_grid(3, 3), width = sqrt(ref$s),
    regularisation = ref$regularisation, tol = 0
  )
  basis <- latent_basis(model)
  # ugtm lays the latent points and the centres on [-1, 1]^2
  to_ugtm <- function(p) -1 + 2 * (p - 1) / 5
  matching <- function(a, b) {
    apply(b, 1, function(row) {
      which(abs(a[, 1] - row[1]) < 1e-12 & abs(a[, 2] - row[2]) < 1e-12)
    })
  }
  units <- matching(to_ugtm(model$grid$pts), ref$latent)
  functions <- matching(
    to_ugtm(basis_positions(model$grid, model$basis)), ref$centres
  )
  expect_equal(basis$phi[units, c(functions, 10)], ref$phi, tolerance = 1e-12)
  # the EM started from the initial model of ugtm
  mapping <- matrix(0, 10, 4)
  mapping[c(functions, 10), ] <- t(ref$initial$w)
  mapping[10, ] <- mapping[10, ] + colMeans(ref$data)
  for (fitted in ref$fits) {
    model <- update(model, max_iter = fitted$iterations, tol = 0)
    result <- gtm_em(vector_space(ref$data, NULL), model, basis$phi,
      mapping, 1 / ref$initial$beta_inv,
      keep_history = FALSE
    )
    expect_equal(nrow(result$trace), fitted$iterations + 1)
    expect_equal(unname(result$prototypes[units, ]), t(fitted$y),
      tolerance = 1e-10
    )
    expect_equal(1 / result$beta, fitted$beta_inv, tolerance = 1e-12)
    r <- gtm_posterior(ref$data, NULL, result$prototypes, result$beta)
    expect_equal(r$responsibilities[, units], fitted$r, tolerance = 1e-10)
    means <- latent_means(model$grid, r$responsibilities)
    expect_equal(to_ugtm(as.matrix(means)), fitted$means,
      tolerance = 1e-10, ignore_attr = TRUE
    )
  }
})

test_that("the EM of the GTM follows its equations (#157)", {
  data <- gtm_data()
  weights <- rep(c(1, 2, 0.5), length.out = nrow(data))
  missing <- data
  missing[cbind(c(2, 5, 9, 9, 20, 31), c(1, 3, 2, 4, 4, 1))] <- NA
  for (grid in gtm_grids()) {
    model <- gtm_model(grid, regularisation = 0.01, max_iter = 4, tol = 0)
    phi <- latent_basis(model)$phi
    for (case in list(
      list(data = data, weights = NULL),
      list(data = data, weights = weights),
      list(data = missing, weights = weights)
    )) {
      space <- vector_space(case$data, case$weights)
      filled <- fill_missing_means(case$data, case$weights)
      start <- gtm_start(
        space, model, phi,
        compute_init(model$init, case$data, grid, case$weights)$prototypes,
        weighted_pca(filled, case$weights)$sdev
      )
      result <- gtm_em(space, model, phi, start$mapping, start$beta,
        keep_history = FALSE
      )
      expected <- gtm_em_r(
        case$data, case$weights, phi, start$mapping, start$beta, 0.01, 4
      )
      expect_equal(result$prototypes, expected$prototypes,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_equal(result$beta, expected$beta, tolerance = 1e-8)
      expect_equal(result$trace$log_likelihood, expected$log_likelihood,
        tolerance = 1e-8
      )
      expect_equal(result$trace$beta, expected$betas, tolerance = 1e-8)
    }
  }
})

test_that("the penalised log-likelihood of the GTM increases (#157)", {
  data <- gtm_data()
  data[cbind(c(3, 7, 11), c(2, 4, 1))] <- NA
  for (grid in gtm_grids()) {
    map <- suppressWarnings(small_gtm(grid, data, max_iter = 30))
    expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
    penalty <- map$trace$log_likelihood - map$trace$penalised_log_likelihood
    expect_true(all(penalty >= 0))
  }
})

test_that("the weights of the GTM are replication counts (#157)", {
  data <- gtm_data()
  times <- rep(1:3, length.out = nrow(data))
  grid <- som_grid(5, 4, topology = "hexagonal")
  weighted <- small_gtm(grid, data, weights = times)
  replicated <- small_gtm(grid, data[rep(seq_len(nrow(data)), times), ])
  expect_equal(weighted$prototypes, replicated$prototypes, tolerance = 1e-8)
  expect_equal(weighted$beta, replicated$beta, tolerance = 1e-8)
  expect_equal(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)),
    tolerance = 1e-8
  )
  expect_equal(attr(logLik(weighted), "nobs"), sum(times))
  # zero weights leave observations out
  zero <- small_gtm(grid, data, weights = as.double(times > 1))
  kept <- small_gtm(grid, data[times > 1, ])
  expect_equal(zero$prototypes, kept$prototypes, tolerance = 1e-8)
})

test_that("the basis functions of the GTM follow the prior structure (#157)", {
  # a sheet: the centres stretched over the extent of the latent points
  model <- gtm_model(som_grid(7, 5),
    basis = som_grid(3, 2, topology = "hexagonal"), width = 1.5
  )
  basis <- latent_basis(model)
  centres <- basis_positions(model$grid, model$basis)
  # the second row of the basis shifted by half a unit, the first and last
  # units at the corners of the latent points
  expected <- cbind(c(1, 3.4, 5.8, 2.2, 4.6, 7), rep(c(5, 1), each = 3))
  expect_equal(centres, expected, ignore_attr = TRUE)
  # four pairs of neighbours along the rows, five across them
  steps <- c(rep(2.4, 4), rep(sqrt(1.2^2 + 4^2), 5))
  expect_equal(basis$sigma, 1.5 * mean(steps))
  squared <- as.matrix(dist(rbind(model$grid$pts, centres)))[1:35, 36:41]^2
  expect_equal(basis$phi, cbind(exp(-squared / (2 * basis$sigma^2)), 1),
    ignore_attr = TRUE
  )
  # a torus: the chords of the circles of the periods, the latent points
  # on the flat torus of the four coordinates of the circles
  grid <- som_grid(8, 8, topology = "hexagonal", wrap = "both")
  model <- gtm_model(grid, basis = som_grid(4, 4,
    topology = "hexagonal",
    wrap = "both"
  ))
  basis <- latent_basis(model)
  centres <- basis_positions(grid, model$basis)
  periods <- c(8, 8 * sqrt(3) / 2)
  circles <- function(points) {
    cbind(
      periods[1] / (2 * pi) * cos(2 * pi * points[, 1] / periods[1]),
      periods[1] / (2 * pi) * sin(2 * pi * points[, 1] / periods[1]),
      periods[2] / (2 * pi) * cos(2 * pi * points[, 2] / periods[2]),
      periods[2] / (2 * pi) * sin(2 * pi * points[, 2] / periods[2])
    )
  }
  squared <- as.matrix(dist(rbind(circles(grid$pts), circles(centres))))[
    1:64, 65:80
  ]^2
  expect_equal(basis$phi[, 1:16], exp(-squared / (2 * basis$sigma^2)),
    ignore_attr = TRUE
  )
  # the centres share the period of the latent points, twice as far apart
  expect_equal(basis$sigma, 2, tolerance = 1e-12)
  # a sphere: the chords, in the units of the grid
  model <- gtm_model(som_sphere(3), basis = som_sphere(1), width = 0.5)
  basis <- latent_basis(model)
  scale <- model$grid$diam / pi
  chords <- as.matrix(dist(rbind(model$grid$sphere, model$basis$sphere)))[
    1:92, 93:104
  ] * scale
  expect_equal(basis$sigma, 0.5 * model$grid$diam / model$basis$diam)
  expect_equal(basis$phi[, 1:12], exp(-chords^2 / (2 * basis$sigma^2)),
    tolerance = 1e-12, ignore_attr = TRUE
  )
  # the offsets are tangent to the sphere
  normal <- basis$offsets[, , 1] * model$grid$sphere[, 1] +
    basis$offsets[, , 2] * model$grid$sphere[, 2] +
    basis$offsets[, , 3] * model$grid$sphere[, 3]
  expect_equal(max(abs(normal)), 0, tolerance = 1e-12)
})

test_that("the default basis is eight times coarser (#157)", {
  expect_identical(
    default_basis(som_grid(33, 16))[c("xdim", "ydim", "topology")],
    list(xdim = 5, ydim = 2, topology = "rectangular")
  )
  # rounded up, two units at least
  sheet <- default_basis(som_grid(17, 9, topology = "hexagonal"))
  expect_identical(c(sheet$xdim, sheet$ydim), c(3, 2))
  expect_identical(sheet$topology, "hexagonal")
  expect_identical(c(default_basis(som_grid(5, 4))$xdim), 2)
  # three units at least along a side that wraps, and an even number of
  # rows on a hexagonal vertical wrap
  torus <- default_basis(
    som_grid(32, 24, topology = "hexagonal", wrap = "both")
  )
  expect_identical(c(torus$xdim, torus$ydim), c(4, 4))
  expect_identical(wrap_directions(torus), c(horizontal = TRUE, vertical = TRUE))
  small <- default_basis(som_grid(8, 6, topology = "hexagonal", wrap = "both"))
  expect_identical(c(small$xdim, small$ydim), c(3, 4))
  line <- default_basis(som_grid(41, 1))
  expect_identical(c(line$xdim, line$ydim), c(6, 1))
  expect_identical(default_basis(som_sphere(16))$size, som_sphere(2)$size)
  expect_identical(default_basis(som_sphere(9))$size, 12L)
  expect_identical(default_basis(som_sphere(2))$size, 12L)
})

test_that("the step of the prototypes measures the latent sampling (#157)", {
  data <- gtm_data()
  grids <- gtm_grids()
  for (name in setdiff(names(grids), "sphere")) {
    map <- small_gtm(grids[[name]], data)
    # the pairs of units at distance 1 on the grid, wrapped or not
    near <- abs(map$model$grid$dist - 1) < 1e-8 & upper.tri(map$model$grid$dist)
    steps <- as.matrix(dist(map$prototypes))[near]
    expect_equal(prototype_step(map), median(steps) * sqrt(map$beta),
      label = name
    )
  }
  # on a sphere, the pairs of the triangles of the geodesic grid
  map <- small_gtm(grids$sphere, data)
  edges <- unique(t(apply(
    rbind(
      map$model$grid$triangles[, 1:2], map$model$grid$triangles[, 2:3],
      map$model$grid$triangles[, c(1, 3)]
    ), 1, sort
  )))
  steps <- sqrt(rowSums(
    (map$prototypes[edges[, 1], ] - map$prototypes[edges[, 2], ])^2
  ))
  expect_equal(prototype_step(map), median(steps) * sqrt(map$beta))
  expect_identical(glance(map)$prototype_step, prototype_step(map))
  # a grid too coarse for the data warns, a finer one does not
  expect_snapshot(coarse <- fit(gtm_model(som_grid(5, 4)), data))
  expect_gt(prototype_step(coarse), 3)
  expect_warning(fit(gtm_model(som_grid(5, 4)), data),
    class = "yasomi_warning_coarse_grid"
  )
  expect_no_warning(
    fine <- fit(gtm_model(som_grid(16, 12)), data),
    class = "yasomi_warning_coarse_grid"
  )
  expect_lte(prototype_step(fine), 3)
})

test_that("the magnification factors are those of the mapping (#157)", {
  data <- gtm_data()
  step <- 1e-5
  for (grid in gtm_grids()[c("sheet", "hexagonal", "torus")]) {
    map <- small_gtm(grid, data)
    model <- map$model
    pts <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
    expected <- vapply(seq_len(grid$size), function(k) {
      jacobian <- vapply(1:2, function(axis) {
        move <- c(0, 0)
        move[axis] <- step
        (mapped_point(model, map$mapping, pts[k, ] + move) -
          mapped_point(model, map$mapping, pts[k, ] - move)) / (2 * step)
      }, double(ncol(data)))
      sqrt(det(crossprod(jacobian)))
    }, double(1))
    expect_equal(magnification(map), expected, tolerance = 1e-6)
  }
  # on a sphere, along the tangent planes
  map <- small_gtm(som_sphere(2), data)
  grid <- map$model$grid
  basis <- latent_basis(map$model)
  scale <- grid$diam / pi
  mapped <- function(point) {
    chords <- sqrt(colSums((t(map$model$basis$sphere) - point)^2)) * scale
    values <- c(exp(-chords^2 / (2 * basis$sigma^2)), 1)
    drop(values %*% map$mapping)
  }
  frames <- tangent_basis(grid$sphere)
  expected <- vapply(seq_len(grid$size), function(k) {
    p <- grid$sphere[k, ]
    jacobian <- vapply(frames, function(frame) {
      direction <- frame[k, ]
      angle <- step / scale
      (mapped(cos(angle) * p + sin(angle) * direction) -
        mapped(cos(angle) * p - sin(angle) * direction)) / (2 * step)
    }, double(ncol(data)))
    sqrt(det(crossprod(jacobian)))
  }, double(1))
  expect_equal(magnification(map), expected, tolerance = 1e-6)
})

test_that("the posterior means of the GTM are means on the map (#157)", {
  data <- gtm_data()
  grid <- som_grid(5, 4, topology = "hexagonal")
  map <- small_gtm(grid, data)
  r <- responsibilities(map)
  expect_equal(unname(rowSums(r)), rep(1, nrow(data)))
  expect_identical(dimnames(r)[[2]], as.character(1:20))
  expect_identical(max.col(r, ties.method = "first"), map$unit)
  means <- posterior_means(map)
  expect_equal(as.matrix(means), r %*% grid$pts, ignore_attr = TRUE)
  # new data
  expect_equal(responsibilities(map, data[1:5, ]), r[1:5, ])
  expect_equal(posterior_means(map, data[1:5, ]), means[1:5, ],
    ignore_attr = TRUE
  )
  # circular means along a direction that wraps
  torus <- som_grid(6, 4, wrap = "both")
  edges <- matrix(0, 2, torus$size)
  edges[1, c(1, 6)] <- 0.5
  edges[2, c(1, 6, 7, 12)] <- c(0.3, 0.2, 0.3, 0.2)
  means <- latent_means(torus, edges)
  box <- wrap_box(torus)
  expect_true(all(means$x >= box$x[1] & means$x <= box$x[2]))
  # across the edge, midway between the first and the last columns, or
  # closer to the first one with its larger mass
  across <- function(x, column) abs(periodic_differences(x - column, 6))
  expect_equal(across(means$x[1], 1), 0.5)
  expect_equal(across(means$x[1], 6), 0.5)
  expect_lt(across(means$x[2], 1), 0.5)
  expect_equal(across(means$x[2], 1) + across(means$x[2], 6), 1)
  expect_equal(means$y[1], unname(torus$pts[1, 2]))
  expect_equal(means$y[2], mean(torus$pts[c(1, 7), 2]))
  # with a shift, the units moved: so do the means
  shifted <- with_shift(torus, c(2, 0))
  means <- latent_means(shifted, edges)
  expect_equal(means$x[1], mean(shifted$pts[c(1, 6), 1]))
  # on a sphere, the point of the sphere drawn by the projection
  sphere <- som_sphere(2)
  single <- matrix(0, 1, sphere$size)
  single[17] <- 1
  expect_equal(unlist(latent_means(sphere, single)), sphere$pts[17, ],
    ignore_attr = TRUE
  )
  # the centre of the sphere: the point of the largest responsibility
  opposite <- matrix(0, 1, sphere$size)
  antipode <- which.min(sphere$sphere %*% sphere$sphere[1, ])
  opposite[c(1, antipode)] <- c(0.5 + 1e-14, 0.5)
  expect_equal(unlist(latent_means(sphere, opposite)), sphere$pts[1, ],
    ignore_attr = TRUE
  )
})

test_that("fit() fits a GTM on every prior structure (#157)", {
  data <- gtm_data()
  for (grid in gtm_grids()) {
    map <- small_gtm(grid, data)
    expect_s3_class(map, c("gtm_numeric", "gtm_fit", "som_numeric", "som_fit"))
    expect_true(map$converged)
    expect_identical(predict(map, data)$.unit, map$unit)
    expect_equal(dim(map$mapping), c(map$model$basis$size + 1, 4))
    expect_identical(colnames(map$prototypes), colnames(data))
    expect_equal(
      latent_basis(map$model)$phi %*% map$mapping, map$prototypes,
      ignore_attr = TRUE
    )
    expect_equal(quantisation_error(map), map$trace$error[nrow(map$trace)])
  }
  # the history of the prototypes
  expect_warning(
    map <- small_gtm(som_grid(5, 4), data, max_iter = 3, tol = 0),
    class = "yasomi_warning_not_converged"
  )
  expect_false(map$converged)
  history <- fit(map$model, data, keep_history = TRUE) |>
    suppressWarnings()
  expect_identical(dim(history$history), c(20L, 4L, 4L))
  expect_identical(history$history[, , 4], history$prototypes)
  expect_snapshot(
    fit(gtm_model(som_grid(5, 4), max_iter = 2, tol = 0), data,
      verbose = TRUE
    ) |>
      suppressWarnings()
  )
  # scaled data
  raw <- as.matrix(iris[seq(1, 150, by = 3), 1:4])
  scaled <- small_gtm(som_grid(5, 4), raw, scaling = "unit_variance")
  direct <- small_gtm(som_grid(5, 4), scale(raw))
  expect_equal(scaled$prototypes, direct$prototypes, ignore_attr = TRUE)
  expect_equal(predict(scaled, raw[1:5, ]), predict(direct, scale(raw)[1:5, ]),
    ignore_attr = TRUE
  )
  expect_equal(responsibilities(scaled, raw), responsibilities(direct),
    ignore_attr = TRUE
  )
  # other initialisations
  withr::local_seed(1)
  random <- small_gtm(som_grid(5, 4), data, init = som_init_random())
  expect_s3_class(random, "gtm_fit")
  # without regularisation, the weights fitted to given prototypes of the
  # mapping give them back
  given <- without_coarse_warning(fit(
    gtm_model(som_grid(5, 4), init = random$prototypes, regularisation = 0),
    data,
    keep_history = TRUE
  ))
  expect_equal(given$history[, , 1], random$prototypes, tolerance = 1e-8)
  # more basis functions than units: a singular system, solved by the
  # pseudo-inverse
  singular <- small_gtm(som_grid(3, 2), data,
    basis = som_grid(3, 3), regularisation = 0
  )
  expect_true(all(is.finite(singular$prototypes)))
  expect_true(all(diff(singular$trace$penalised_log_likelihood) > -1e-9))
})

test_that("a fitted GTM is described, measured and tidied (#157)", {
  data <- gtm_data()
  map <- small_gtm(som_grid(5, 4, topology = "hexagonal"), data)
  model <- map$model
  expect_snapshot({
    model
    update(model, basis = som_grid(3, 3), width = 2, scaling = "centre")
    map
    summary(map)
  })
  likelihood <- logLik(map)
  expect_s3_class(likelihood, "logLik")
  expect_equal(attr(likelihood, "df"), (model$basis$size + 1) * 4 + 1)
  expect_identical(attr(likelihood, "nobs"), nrow(data))
  posterior <- gtm_responsibilities(map, NULL, call = rlang::current_env())
  expect_equal(as.numeric(likelihood), sum(posterior$log_likelihood))
  expect_equal(
    as.numeric(logLik(map, data[1:10, ])), sum(posterior$log_likelihood[1:10])
  )
  glanced <- glance(map)
  expect_identical(glanced$log_likelihood, as.numeric(likelihood))
  expect_equal(glanced$bic, stats::BIC(likelihood))
  expect_identical(glanced$beta, map$beta)
  expect_identical(glanced$topographic_error, topographic_error(map))
  augmented <- augment(map)
  expect_identical(augmented$.unit, map$unit)
  expect_equal(augmented[c(".x", ".y")], posterior_means(map),
    ignore_attr = TRUE
  )
  expect_equal(augmented$.log_likelihood, posterior$log_likelihood)
  expect_identical(tidy(map)$size, tabulate(map$unit, 20))
  # without the data
  bare <- without_coarse_warning(fit(model, data, keep_data = FALSE))
  expect_identical(glance(bare)$topographic_error, NA_real_)
  expect_snapshot(error = TRUE, {
    responsibilities(bare)
    posterior_means(bare)
    augment(bare)
  })
})

test_that("predict() places new observations on a GTM (#157)", {
  data <- gtm_data()
  train <- seq(1, 50, by = 2)
  map <- small_gtm(som_grid(5, 4, topology = "hexagonal"), data[train, ])
  new_data <- data[-train, ]
  predicted <- predict(map, new_data, second_unit = TRUE)
  expect_named(predicted, c(
    ".unit", ".distance", ".second_unit", ".x", ".y", ".log_likelihood"
  ))
  # the units of the SOM are the modes of the responsibilities
  expect_identical(
    predicted[1:3],
    predict.som_numeric(map, new_data, second_unit = TRUE)
  )
  expect_identical(
    predicted$.unit, max.col(responsibilities(map, new_data), "first")
  )
  expect_equal(predicted[c(".x", ".y")], posterior_means(map, new_data),
    ignore_attr = TRUE
  )
  expect_equal(
    sum(predicted$.log_likelihood), as.numeric(logLik(map, new_data))
  )
  each <- vapply(seq_len(nrow(new_data)), function(i) {
    as.numeric(logLik(map, new_data[i, , drop = FALSE]))
  }, double(1))
  expect_equal(predicted$.log_likelihood, each)
  # the training observations as in augment()
  expect_equal(
    predict(map, data[train, ]), augment(map)[-(1:4)],
    ignore_attr = TRUE
  )
  # missing values are integrated out
  missing <- new_data
  missing[1, 2] <- NA
  expect_equal(
    predict(map, missing)$.log_likelihood[1],
    as.numeric(logLik(map, missing[1, , drop = FALSE]))
  )
  expect_snapshot(error = TRUE, {
    predict(map, new_data[, 1:3])
    predict(map, new_data, extra = 1)
  })
})

test_that("the measures that need a neighbourhood refuse a GTM (#157)", {
  data <- gtm_data()
  map <- small_gtm(som_grid(5, 4), data)
  expect_snapshot(error = TRUE, {
    som_energy(map)
    distortion_decomposition(map)
  })
  expect_error(som_energy(map), class = "yasomi_error_unsupported")
})

test_that("a GTM has no u-matrix nor density of a self-organising map", {
  data <- gtm_data()
  map <- small_gtm(som_grid(5, 4), data)
  expect_snapshot(error = TRUE, {
    u_matrix(map)
    distance_surface(map)
    gradient_field(map)
    smoothed_hits(map)
    p_matrix(map)
    u_star_matrix(map)
  })
  unsupported <- function(code) {
    expect_error(code, class = "yasomi_error_unsupported")
  }
  unsupported(u_matrix(map, form = "full"))
  unsupported(p_matrix(map, radius = 1))
  # the distances between its prototypes are those of a GTM
  distances <- prototype_distances(map)
  expect_s3_class(
    distances, c("gtm_prototype_dist", "som_prototype_dist", "dist"),
    exact = TRUE
  )
  expect_equal(
    as.matrix(distances), as.matrix(dist(map$prototypes)),
    ignore_attr = TRUE
  )
  unsupported(u_matrix(distances))
  unsupported(distance_surface(distances))
  skip_if_not_installed("ggplot2")
  expect_snapshot(ggplot2::autoplot(distances), error = TRUE)
  unsupported(ggplot2::fortify(distances))
  # the maps keep them all
  som <- fit(som_model(som_grid(5, 4)), data)
  expect_s3_class(
    prototype_distances(som), c("som_prototype_dist", "dist"),
    exact = TRUE
  )
  expect_identical(nrow(u_matrix(som)), 20L)
})

test_that("the responsibilities ignore the missing values (#157)", {
  data <- gtm_data()
  data[c(3, 10, 11), c(1, 4)] <- NA
  data[20, 2] <- NA
  map <- small_gtm(som_grid(5, 4), data)
  sd <- 1 / sqrt(map$beta)
  expected <- t(apply(data, 1, function(x) {
    observed <- !is.na(x)
    log_densities <- apply(map$prototypes, 1, function(prototype) {
      sum(stats::dnorm(x[observed], prototype[observed], sd, log = TRUE))
    })
    exp(log_densities - max(log_densities)) /
      sum(exp(log_densities - max(log_densities)))
  }))
  expect_equal(unname(responsibilities(map)), expected)
  expect_equal(
    unname(responsibilities(map, new_data = data[c(3, 20), ])),
    expected[c(3, 20), ]
  )
})

test_that("the initial variance of the GTM has fallbacks (#157)", {
  data <- gtm_data()
  # two variables: no third principal axis, the spread of the prototypes
  grid <- som_grid(3, 2)
  prototypes <- grid$pts
  pairs <- neighbour_pairs(grid)
  steps <- grid$pts[pairs[, 1], ] - grid$pts[pairs[, 2], ]
  space <- vector_space(data[, 1:2], NULL)
  sdev <- weighted_pca(data[, 1:2], NULL)$sdev
  expect_equal(
    initial_variance(sdev, space$steps(prototypes, grid)),
    mean(rowSums(steps^2)) / 2
  )
  # a single unit: the mean variance of the variables
  single <- som_grid(1, 1)
  centre <- matrix(colMeans(data[, 1:2]), 1)
  expect_equal(
    initial_variance(sdev, space$steps(centre, single)),
    mean(apply(data[, 1:2], 2, stats::var) * 49 / 50)
  )
  # constant data
  constant <- matrix(1, 10, 2)
  expect_identical(
    initial_variance(
      weighted_pca(constant, NULL)$sdev,
      vector_space(constant, NULL)$steps(matrix(1, 1, 2), single)
    ), 1
  )
})

test_that("the GTM handles the scalings and the grids made before wrap (#157)", {
  grid <- som_grid(8, 6)
  model <- gtm_model(grid, scaling = "unit_variance")
  expect_match(
    format(model), "centred variables of unit variance",
    all = FALSE
  )
  old <- grid
  old$wrap <- NULL
  expect_identical(
    wrap_directions(default_basis(old)),
    c(horizontal = FALSE, vertical = FALSE)
  )
  expect_message(
    without_coarse_warning(
      fit(gtm_model(som_grid(5, 4)), gtm_data(), verbose = TRUE)
    ),
    "converged",
    class = "yasomi_message_training"
  )
})

test_that("training_quality() follows the EM algorithm of a GTM (#157)", {
  data <- gtm_data()
  map <- suppressWarnings(fit(gtm_model(som_grid(5, 4), max_iter = 4, tol = 0),
    data,
    keep_history = TRUE
  ))
  quality <- training_quality(map)
  expect_named(quality, c(
    "assignment", "iteration", "log_likelihood", "stable",
    "quantisation_error", "topographic_error", "kaski_lagus_error"
  ))
  expect_equal(quality$log_likelihood, map$trace$log_likelihood)
  # the measures of the prototypes of each E step
  for (k in seq_len(nrow(quality))) {
    step <- with_prototypes(map, map$history[, , k], NULL)
    expect_equal(
      quality$quantisation_error[k],
      quantisation_error(step, new_data = data)
    )
    expect_equal(quality$topographic_error[k], topographic_error(step))
  }
  expect_named(
    training_quality(map, c("spread", "quantisation_error")),
    c(
      "assignment", "iteration", "log_likelihood", "stable",
      "spread", "quantisation_error"
    )
  )
  expect_snapshot(error = TRUE, {
    training_quality(map, "energy")
    training_quality(map, "local_variance")
  })
  skip_if_not_installed("ggplot2")
  shown <- ggplot2::fortify(quality)
  expect_true(all(is.na(shown$step)))
  expect_identical(levels(shown$measure)[1], "log-likelihood")
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "gtm training quality",
    ggplot2::autoplot(quality)
  )
})

test_that("gtm_model() and fit() check their arguments (#157)", {
  data <- gtm_data()
  grid <- som_grid(5, 4)
  model <- gtm_model(grid)
  map <- small_gtm(grid, data)
  expect_snapshot(error = TRUE, {
    gtm_model("grid")
    gtm_model(som_grid(1, 1))
    gtm_model(grid, basis = som_sphere(1))
    gtm_model(som_sphere(2), basis = som_grid(2, 2))
    gtm_model(grid, basis = som_grid(3, 3, wrap = "both"))
    gtm_model(grid, basis = som_grid(1, 1))
    gtm_model(grid, width = 0)
    gtm_model(grid, regularisation = -1)
    gtm_model(grid, max_iter = 0)
    gtm_model(grid, tol = NA)
    gtm_model(grid, init = matrix(0, 3, 4))
    gtm_model(grid, scaling = "robust")
    gtm_model(grid, dimension = 0)
    update(model, 2)
    update(model, radius = 2)
    fit(model, data, keep_data = "yes")
    fit(model, table(iris$Species, iris$Sepal.Length > 5.8))
    fit(update(model, dimension = 2), data)
    fit(update(model, scaling = "centre"), dist(data))
    fit(model, data, weights = -1)
    responsibilities(fit(som_model(grid), data))
    logLik(map, new_data = data[, 1:2])
  })
  expect_identical(update(model), model)
})
