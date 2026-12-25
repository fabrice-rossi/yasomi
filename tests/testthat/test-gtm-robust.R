# The GTM with Student noise (#228), against naive versions written
# observation by observation (helper-gtm-robust.R).

test_that("the EM of the robust GTM is that of its definition", {
  data <- gtm_data()
  weights <- rep(c(1, 2, 0.5), length.out = nrow(data))
  missing <- data
  missing[cbind(c(3, 7, 7, 11), c(2, 4, 1, 3))] <- NA
  for (grid in gtm_grids()) {
    for (robust in list(gtm_robust(3), gtm_robust())) {
      model <- gtm_model(grid,
        regularisation = 0.01, max_iter = 3, tol = 0, robust = robust
      )
      phi <- latent_basis(model)$phi
      ## the numerical search of the naive version is less accurate
      tolerance <- if (is.null(robust$nu)) 1e-5 else 1e-8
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
        range <- nu_range(robust, degenerate_nu(space$weights, 4, ncol(phi)))
        expected <- naive_student_em(
          case$data, case$weights, list(), phi, start$mapping, start$beta,
          0.01, 3,
          nu = initial_nu(robust, range),
          range = if (is.null(robust$nu)) range
        )
        expect_equal(result$prototypes, expected$prototypes,
          tolerance = tolerance, ignore_attr = TRUE
        )
        expect_equal(result$beta, expected$beta, tolerance = tolerance)
        expect_equal(result$nu, expected$nu, tolerance = tolerance)
        expect_equal(result$trace$log_likelihood, expected$log_likelihood,
          tolerance = tolerance
        )
        expect_equal(result$trace$beta, expected$betas, tolerance = tolerance)
        expect_equal(result$trace$nu, expected$nus, tolerance = tolerance)
        expect_equal(result$robust_weights, expected$robust_weights,
          tolerance = tolerance
        )
      }
    }
  }
})

test_that("the penalised log-likelihood of the robust GTM increases", {
  data <- outlier_data()
  data[cbind(c(3, 7, 11), c(2, 4, 1))] <- NA
  for (grid in gtm_grids()) {
    for (robust in list(gtm_robust(2), gtm_robust())) {
      map <- suppressWarnings(
        robust_gtm(data, robust = robust, grid = grid, max_iter = 40)
      )
      expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
      penalty <- map$trace$log_likelihood - map$trace$penalised_log_likelihood
      expect_true(all(penalty >= 0))
    }
  }
})

test_that("a robust GTM gives low weights to the outliers", {
  data <- outlier_data()
  map <- robust_gtm(data)
  expect_s3_class(map, c("gtm_numeric", "gtm_fit", "som_numeric", "som_fit"),
    exact = TRUE
  )
  expect_identical(map$nu, 3)
  expect_length(map$robust_weights, 60)
  expect_setequal(order(map$robust_weights)[1:3], 58:60)
  expect_lt(max(map$robust_weights[58:60]), 0.05)
  expect_gt(min(map$robust_weights[1:57]), 0.1)
  expect_identical(map$trace$nu, rep(3, nrow(map$trace)))
  expect_identical(glance(map)$nu, 3)
  expect_identical(summary(map)$nu, 3)
  expect_snapshot(print(map$model))
  ## without the number of iterations and the scale, which the rounding of
  ## another platform can change
  expect_snapshot(print(map), transform = function(lines) {
    lines <- lines[!grepl("iteration", lines)]
    sub("squared scale [0-9.e-]+$", "squared scale <value>.", lines)
  })
  expect_snapshot(print(summary(robust_gtm(data, robust = TRUE))$model))
  ## the Gaussian GTM follows the outliers: its noise is larger, and the
  ## largest distance between an observation and its prototype smaller
  gaussian <- small_gtm(map$model$grid, data)
  expect_null(gaussian$nu)
  expect_null(gaussian$robust_weights)
  expect_false("nu" %in% names(gaussian$trace))
  expect_identical(glance(gaussian)$nu, Inf)
  expect_gt(1 / gaussian$beta, 2 / map$beta)
  expect_gt(
    max(augment(map)$.distance), 2 * max(augment(gaussian)$.distance)
  )
  ## estimated degrees of freedom: low with the outliers, one more
  ## parameter
  estimated <- robust_gtm(data, robust = TRUE)
  expect_lt(estimated$nu, 4)
  expect_gte(estimated$nu, 1)
  expect_identical(
    attr(logLik(estimated), "df"), attr(logLik(map), "df") + 1L
  )
  expect_identical(attr(logLik(map), "df"), attr(logLik(gaussian), "df"))
  expect_match(format(estimated), "(estimated)", fixed = TRUE, all = FALSE)
  ## within their range
  bounded <- robust_gtm(data, robust = gtm_robust(range = c(5, 8)))
  expect_identical(bounded$nu, 5)
  expect_identical(bounded$trace$nu[1], 5)
  low <- robust_gtm(gaussian_sheet(), robust = gtm_robust(range = c(0.5, 2)))
  expect_identical(low$nu, 2)
  expect_identical(low$trace$nu[1], 2)
})

test_that("many degrees of freedom give the Gaussian GTM", {
  data <- gtm_data()
  grid <- som_grid(6, 5, topology = "hexagonal")
  gaussian <- small_gtm(grid, data)
  student <- robust_gtm(data, robust = gtm_robust(1e8), grid = grid)
  expect_equal(student$prototypes, gaussian$prototypes, tolerance = 1e-5)
  expect_equal(student$beta, gaussian$beta, tolerance = 1e-5)
  expect_equal(
    as.numeric(logLik(student)), as.numeric(logLik(gaussian)),
    tolerance = 1e-5
  )
  expect_equal(student$robust_weights, rep(1, 50), tolerance = 1e-5)
  ## Gaussian noise around a surface: the estimated degrees of freedom are
  ## large, and the map close to the Gaussian GTM from the same start (the
  ## principal axes of a square are not determined, and the start of a
  ## robust GTM weights the observations)
  sheet <- gaussian_sheet()
  start <- compute_init(som_init_pca(), sheet, grid, NULL)$prototypes
  estimated <- robust_gtm(sheet, robust = TRUE, grid = grid, init = start)
  gaussian <- small_gtm(grid, sheet)
  expect_gt(estimated$nu, 20)
  expect_gt(robust_gtm(sheet, robust = TRUE, grid = grid)$nu, 20)
  expect_equal(estimated$beta, gaussian$beta, tolerance = 0.1)
  expect_equal(estimated$prototypes, gaussian$prototypes, tolerance = 0.02)
})

test_that("a robust GTM starts from a Student fit of the observations", {
  ## the EM algorithm of a single Student distribution with the scale
  ## matrix s^2 I, written observation by observation
  naive_factors <- function(data, weights, nu, iterations) {
    n <- nrow(data)
    observed <- rowSums(!is.na(data))
    factors <- rep(1, n)
    for (iteration in seq_len(iterations)) {
      current <- weights * factors
      centre <- vapply(seq_len(ncol(data)), function(j) {
        seen <- !is.na(data[, j])
        sum(current[seen] * data[seen, j]) / sum(current[seen])
      }, numeric(1))
      squared <- vapply(seq_len(n), function(i) {
        sum((data[i, ] - centre)^2, na.rm = TRUE)
      }, numeric(1))
      scale <- sum(current * squared) / sum(weights * observed)
      factors <- (nu + observed) / (nu + squared / scale)
    }
    factors
  }
  data <- outlier_data()
  n <- nrow(data)
  weights <- rep(c(1, 2, 0.5), length.out = n)
  missing <- data
  missing[cbind(c(3, 7, 7, 11), c(2, 4, 1, 3))] <- NA
  for (case in list(data, missing)) {
    observed <- rowSums(!is.na(case))
    distances <- vector_centre_distances(case)
    expect_equal(
      student_factors(distances, weights, observed, 3),
      naive_factors(case, weights, 3, 300),
      tolerance = 1e-6
    )
    expect_equal(
      student_factors(distances, weights, observed, 3, max_iter = 2L),
      naive_factors(case, weights, 3, 2)
    )
  }
  ## small for the outliers
  factors <- student_factors(vector_centre_distances(data), rep(1, n), 4, 4)
  expect_lt(max(factors[58:60]), 0.1)
  expect_gt(min(factors[1:57]), 0.5)
  ## the same from the Euclidean distances, as weights are replication
  ## counts
  squared <- as.matrix(stats::dist(data))^2
  expect_equal(
    student_factors(coefficient_centre_distances(squared), weights, 4, 3),
    student_factors(vector_centre_distances(data), weights, 4, 3),
    tolerance = 1e-10
  )
  twice <- rep(seq_len(n), times = rep(1:2, length.out = n))
  expect_equal(
    student_factors(
      vector_centre_distances(data[twice, ]), rep(1, length(twice)), 4, 3
    ),
    student_factors(
      vector_centre_distances(data), rep(1:2, length.out = n), 4, 3
    )[twice],
    tolerance = 1e-10
  )
  ## observations that do not differ
  same <- matrix(1, 5, 3)
  expect_identical(
    student_factors(vector_centre_distances(same), rep(1, 5), 3, 4),
    rep(1, 5)
  )
  ## Gaussian noise keeps the weights, and does not compute the distances
  expect_identical(
    robust_start_weights(NULL, stop("not evaluated"), weights, 4, n), weights
  )
  expect_null(robust_start_weights(NULL, stop("not evaluated"), NULL, 4, n))
  distances <- vector_centre_distances(data)
  expect_identical(
    robust_start_weights(gtm_robust(3), distances, weights, 4, n),
    weights * student_factors(distances, weights, 4, 3)
  )
  ## the degrees of freedom of the start when they are estimated
  expect_identical(
    robust_start_weights(gtm_robust(), distances, NULL, 4, n), factors
  )
  ## the fit starts from the initialisation computed with these weights,
  ## which the outliers do not turn
  grid <- som_grid(6, 5, topology = "hexagonal")
  start <- compute_init(
    som_init_pca(), data, grid,
    robust_start_weights(gtm_robust(3), distances, NULL, 4, n)
  )$prototypes
  plain <- compute_init(som_init_pca(), data, grid, NULL)$prototypes
  expect_gt(max(abs(plain)), 2 * max(abs(start)))
  map <- robust_gtm(data)
  expect_equal(map$prototypes, robust_gtm(data, init = start)$prototypes)
  ## also with factors, from their numerical variables
  mixed <- multinomial_data()
  mixed[78:80, 1:3] <- mixed[78:80, 1:3] + 8
  map <- robust_gtm(mixed, factors = "multinomial", scaling = "unit_variance")
  numbers <- setdiff(seq_len(ncol(map$data)), unlist(map$multinomial))
  start <- compute_init(
    som_init_pca(), map$data, grid,
    robust_start_weights(
      gtm_robust(3), vector_centre_distances(map$data[, numbers]), NULL,
      length(numbers), nrow(mixed)
    )
  )$prototypes
  given <- robust_gtm(mixed,
    factors = "multinomial", scaling = "unit_variance", init = start
  )
  expect_equal(map$prototypes, given$prototypes)
})

test_that("outliers on one side do not turn a robust GTM", {
  ## twenty observations far above a sheet: from the principal axes of all
  ## the observations, the mapping reaches them whatever its noise
  sheet <- gaussian_sheet()
  withr::local_seed(12)
  group <- cbind(
    rnorm(20, sd = 0.2), rnorm(20, sd = 0.2), rnorm(20, sd = 0.2),
    5 + rnorm(20, sd = 0.2)
  )
  data <- rbind(sheet, group)
  grid <- som_grid(8, 6, topology = "hexagonal")
  robust <- robust_gtm(data, robust = TRUE, grid = grid)
  expect_lt(max(robust$prototypes[, 4]), 2)
  expect_lt(max(robust$robust_weights[301:320]), 0.05)
  plain <- compute_init(som_init_pca(), data, grid, NULL)$prototypes
  turned <- robust_gtm(data, robust = TRUE, grid = grid, init = plain)
  expect_gt(max(turned$prototypes[, 4]), 4)
  expect_gt(max(small_gtm(grid, data)$prototypes[, 4]), 4)
})

test_that("the responsibilities of a robust GTM follow its densities", {
  data <- outlier_data()
  data[cbind(c(3, 7, 7), c(2, 4, 1))] <- NA
  map <- robust_gtm(data, robust = gtm_robust(2.5))
  n <- nrow(data)
  observed <- rowSums(!is.na(data))
  squared <- t(vapply(seq_len(n), function(i) {
    o <- !is.na(data[i, ])
    vapply(seq_len(30), function(k) {
      sum((data[i, o] - map$prototypes[k, o])^2)
    }, double(1))
  }, double(30)))
  densities <- student_density(squared, map$beta, observed, 2.5)
  expected <- densities / rowSums(densities)
  expect_equal(unname(responsibilities(map)), expected, tolerance = 1e-10)
  log_likelihood <- log(rowMeans(densities))
  expect_equal(augment(map)$.log_likelihood, log_likelihood)
  expect_equal(as.numeric(logLik(map)), sum(log_likelihood), tolerance = 1e-8)
  factors <- (2.5 + observed) / (2.5 + map$beta * squared)
  expect_equal(map$robust_weights, rowSums(expected * factors))
  ## new data
  rows <- c(4, 7, 60, 3)
  expect_equal(
    unname(responsibilities(map, data[rows, ])), expected[rows, ],
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(logLik(map, data[rows, ])), sum(log_likelihood[rows])
  )
  weights <- rep(c(1, 0, 2, 1), length.out = n)
  expect_equal(
    as.numeric(logLik(map, weights = weights)), sum(weights * log_likelihood)
  )
  predicted <- predict(map, data)
  expect_equal(predicted$.unit, map$unit)
  expect_equal(predicted$.log_likelihood, log_likelihood)
  ## the units are still the closest prototypes
  expect_identical(map$unit, max.col(-squared, "first"))
  expect_equal(
    quantisation_error(map), mean(squared[cbind(seq_len(n), map$unit)])
  )
})

test_that("the weights of a robust GTM are replication counts", {
  data <- outlier_data(40)
  counts <- rep(c(1, 2, 1, 3), length.out = 40)
  repeated <- data[rep(seq_len(40), counts), ]
  ## the same range for both: the smallest degrees of freedom depend on
  ## the weights (see degenerate_nu()), not on the repeated observations
  for (robust in list(gtm_robust(3), gtm_robust(range = c(2.5, 100)))) {
    weighted <- robust_gtm(data, robust = robust, weights = counts)
    plain <- robust_gtm(repeated, robust = robust)
    expect_equal(weighted$prototypes, plain$prototypes, tolerance = 1e-6)
    expect_equal(weighted$beta, plain$beta, tolerance = 1e-6)
    expect_equal(weighted$nu, plain$nu, tolerance = 1e-6)
    expect_equal(
      as.numeric(logLik(weighted)), as.numeric(logLik(plain)),
      tolerance = 1e-6
    )
    expect_equal(
      weighted$robust_weights[rep(seq_len(40), counts)],
      plain$robust_weights,
      tolerance = 1e-6
    )
  }
})

test_that("the robust GTM of distances is that of the vectors", {
  data <- outlier_data(40)
  grid <- som_grid(6, 5, topology = "hexagonal")
  weights <- rep(c(1, 2, 0.5, 1), length.out = 40)
  for (robust in list(gtm_robust(3), gtm_robust())) {
    ## the same map for the three types of data
    vectors <- robust_gtm(data, robust = robust, weights = weights)
    relational <- robust_gtm(dist(data), robust = robust, weights = weights)
    kernel <- robust_gtm(
      as_kernel_matrix(tcrossprod(data)),
      robust = robust, weights = weights
    )
    for (map in list(relational, kernel)) {
      expect_equal(map$prototypes %*% data, vectors$prototypes,
        tolerance = 1e-7, ignore_attr = TRUE
      )
      expect_equal(map$beta, vectors$beta, tolerance = 1e-7)
      expect_equal(map$nu, vectors$nu, tolerance = 1e-7)
      expect_equal(map$robust_weights, vectors$robust_weights,
        tolerance = 1e-7
      )
      expect_equal(
        as.numeric(logLik(map)), as.numeric(logLik(vectors)),
        tolerance = 1e-7
      )
      expect_identical(attr(logLik(map), "df"), attr(logLik(vectors), "df"))
    }
    expect_s3_class(relational, "gtm_relational")
    expect_equal(
      unname(responsibilities(relational)),
      unname(responsibilities(vectors)),
      tolerance = 1e-6
    )
  }
  ## new observations, by their distances to the training observations
  rows <- c(2, 40, 17)
  new <- as.matrix(dist(data))[, rows]
  expect_equal(
    as.numeric(logLik(relational, new_data = new)),
    as.numeric(logLik(vectors, new_data = data[rows, ])),
    tolerance = 1e-7
  )
})

test_that("the relational robust GTM is that of its definition", {
  data <- outlier_data(30)
  dissimilarities <- dist(data, method = "manhattan")
  squared <- as.matrix(dissimilarities)^2
  weights <- rep(c(1, 2, 0.5), length.out = 30)
  for (grid in gtm_grids()[c("hexagonal", "torus")]) {
    model <- gtm_model(grid,
      regularisation = 0.01, max_iter = 3, tol = 0, robust = gtm_robust(4)
    )
    phi <- latent_basis(model)$phi
    space <- coefficient_space(squared, weights, 5L)
    prototypes <- complete_initial_coefficients(
      compute_init(model$init, dissimilarities, grid, weights)$prototypes,
      FALSE
    )
    without_negative_warning({
      start <- gtm_start(space, model, phi, prototypes, c(3, 2, 1))
      result <- gtm_em(space, model, phi, start$mapping, start$beta,
        keep_history = FALSE
      )
    })
    expected <- naive_student_relational(
      squared, weights, phi, start$mapping, start$beta, 0.01, 3, 5L, 4
    )
    expect_equal(result$prototypes, expected$prototypes, tolerance = 1e-8)
    expect_equal(result$beta, expected$beta, tolerance = 1e-8)
    expect_equal(result$trace$log_likelihood, expected$log_likelihood,
      tolerance = 1e-8
    )
    expect_equal(result$robust_weights, expected$robust_weights,
      tolerance = 1e-8
    )
  }
  ## the scaling changes the units, not the map
  scaled <- without_negative_warning(robust_gtm(
    dissimilarities,
    scaling = "unit_variance", dimension = 4L, max_iter = 20
  )) |>
    suppressWarnings(classes = "yasomi_warning_not_converged")
  plain <- without_negative_warning(robust_gtm(
    dissimilarities / scaled$scale,
    dimension = 4L, max_iter = 20
  )) |>
    suppressWarnings(classes = "yasomi_warning_not_converged")
  expect_equal(scaled$prototypes, plain$prototypes, tolerance = 1e-8)
  expect_equal(scaled$beta, plain$beta / scaled$scale^2, tolerance = 1e-8)
  expect_equal(scaled$robust_weights, plain$robust_weights, tolerance = 1e-8)
  expect_equal(
    as.numeric(logLik(scaled)),
    as.numeric(logLik(plain)) - 30 * 4 * log(scaled$scale),
    tolerance = 1e-8
  )
})

test_that("the robust noise of a generalised GTM is that of its numbers", {
  data <- multinomial_data(50)
  data$x[48] <- data$x[48] + 9
  data$y[49] <- data$y[49] - 12
  weights <- rep(c(1, 2, 0.5), length.out = 50)
  missing <- data
  missing$x[c(2, 9)] <- NA
  missing$z[9] <- NA
  missing$colour[c(5, 9, 20)] <- NA
  missing$shape[5] <- NA
  for (grid in gtm_grids()[c("hexagonal", "cylinder", "sphere")]) {
    for (robust in list(gtm_robust(3), gtm_robust())) {
      model <- gtm_model(grid,
        regularisation = 0.01, max_iter = 3, tol = 0,
        scaling = "unit_variance", factors = "multinomial", robust = robust
      )
      phi <- latent_basis(model)$phi
      tolerance <- if (is.null(robust$nu)) 1e-5 else 1e-8
      for (case in list(
        list(data = data, weights = NULL),
        list(data = missing, weights = weights)
      )) {
        coded <- coded_data(case$data, model, case$weights)
        space <- mixed_space(coded$data, case$weights, coded$factors)
        gaussian <- gaussian_columns(coded$factors, ncol(coded$data))
        filled <- fill_missing_means(coded$data[, gaussian], case$weights)
        start <- gtm_start(
          space, model, phi,
          compute_init(model$init, coded$data, grid, case$weights)$prototypes,
          weighted_pca(filled, case$weights)$sdev
        )
        result <- gtm_em(space, model, phi, start$mapping, start$beta,
          keep_history = FALSE
        )
        range <- nu_range(robust, degenerate_nu(space$weights, 3, ncol(phi)))
        expected <- naive_student_em(
          coded$data, case$weights, coded$factors, phi, start$mapping,
          start$beta, 0.01, 3,
          nu = initial_nu(robust, range),
          range = if (is.null(robust$nu)) range
        )
        expect_equal(result$prototypes, expected$prototypes,
          tolerance = tolerance, ignore_attr = TRUE
        )
        expect_equal(result$beta, expected$beta, tolerance = tolerance)
        expect_equal(result$nu, expected$nu, tolerance = tolerance)
        expect_equal(result$trace$log_likelihood, expected$log_likelihood,
          tolerance = tolerance
        )
        expect_equal(result$robust_weights, expected$robust_weights,
          tolerance = tolerance
        )
        expect_identical(
          result$unit, max.col(expected$responsibilities, "first") * 1
        )
      }
    }
  }
})

test_that("a robust generalised GTM keeps the geometry of its model", {
  data <- multinomial_data()
  data$x[78] <- data$x[78] + 9
  data$y[79] <- data$y[79] - 12
  data$z[3] <- NA
  data$colour[7] <- NA
  map <- multinomial_gtm(data, robust = gtm_robust(3), keep_history = TRUE)
  n <- nrow(data)
  nu <- map$nu
  beta <- map$beta
  expect_setequal(order(map$robust_weights)[1:2], 78:79)
  expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
  ## the densities, from the prototypes
  coded <- map$data
  observed <- rowSums(!is.na(coded[, 1:3]))
  squared <- matrix(0, n, 30)
  log_levels <- matrix(0, n, 30)
  for (i in seq_len(n)) {
    o <- which(!is.na(coded[i, 1:3]))
    levels <- 3 + which(coded[i, 4:8] == 1)
    for (k in seq_len(30)) {
      squared[i, k] <- sum((coded[i, o] - map$prototypes[k, o])^2)
      log_levels[i, k] <- sum(log(map$prototypes[k, levels]))
    }
  }
  densities <- student_density(squared, beta, observed, nu) * exp(log_levels)
  expected <- densities / rowSums(densities)
  expect_equal(unname(responsibilities(map)), expected, tolerance = 1e-10)
  expect_equal(
    as.numeric(logLik(map)), sum(log(rowMeans(densities))),
    tolerance = 1e-8
  )
  expect_equal(
    unname(responsibilities(map, data[c(4, 78, 7), ])),
    expected[c(4, 78, 7), ],
    tolerance = 1e-10
  )
  ## the squared distances are deviances: the most probable unit is the
  ## closest one, and they are those of the Gaussian noise for many
  ## degrees of freedom
  deviance <- (nu + observed) / beta * log1p(beta * squared / nu) -
    2 / beta * log_levels
  expect_identical(map$unit, max.col(-deviance, "first"))
  closest <- deviance[cbind(seq_len(n), map$unit)]
  predicted <- predict(map, data)
  expect_equal(predicted$.unit, map$unit)
  expect_equal(predicted$.distance^2, closest)
  expect_equal(quantisation_error(map), mean(closest))
  expect_equal(map$trace$error[nrow(map$trace)], mean(closest))
  expect_equal(
    student_deviance(squared, beta, observed, 1e9), squared,
    tolerance = 1e-6
  )
  ## the measures of the training use the noise of each iteration
  quality <- training_quality(map, "quantisation")
  expect_equal(quality$quantisation, map$trace$error, tolerance = 1e-8)
  ## the Fisher information of the centre of a Student distribution
  ## replaces beta in the metric of the prototypes, which the model
  ## defines between neighbouring latent points only
  precision <- beta * (nu + 3) / (nu + 3 + 2)
  expect_equal(noise_precision(map), precision)
  embedded <- cbind(
    map$prototypes[, 1:3], 2 * sqrt(map$prototypes[, 4:8]) / sqrt(precision)
  )
  expect_equal(
    c(all_prototype_distances(map)), c(stats::dist(embedded)),
    ignore_attr = TRUE
  )
  expect_error(prototype_distances(map), class = "yasomi_error_unsupported")
  ## and in the step between the prototypes of neighbouring units
  pairs <- neighbour_pairs(map$model$grid)
  steps <- sqrt(rowSums((embedded[pairs[, 1], ] - embedded[pairs[, 2], ])^2))
  expect_equal(glance(map)$prototype_step, median(steps) * sqrt(precision))
  jacobian <- latent_jacobian(map)[[1]]
  step <- 1e-5
  probabilities <- function(x) {
    e <- exp(mapped_point(map$model, map$mapping, x)[4:6])
    e / sum(e)
  }
  x <- map$model$grid$pts[8, ]
  slope <- (probabilities(x + c(step, 0)) - probabilities(x - c(step, 0))) /
    (2 * step)
  expect_equal(
    precision * sum(jacobian[8, 4:6]^2), sum(slope^2 / probabilities(x)),
    tolerance = 1e-6
  )
  ## factors alone have no noise to make robust
  expect_error(
    fit(
      gtm_model(map$model$grid, factors = "multinomial", robust = TRUE),
      data[c("colour", "shape")]
    ),
    class = "yasomi_error_unsupported"
  )
})

test_that("the Fisher information of Student noise is that of its density", {
  ## in one dimension, by numerical integration of the squared score
  for (nu in c(1.5, 4, 30)) {
    beta <- 2.5
    density <- function(x) student_density(x^2, beta, 1, nu)
    score <- function(x) (nu + 1) * beta * x / (nu + beta * x^2)
    information <- integrate(
      function(x) score(x)^2 * density(x), -Inf, Inf,
      rel.tol = 1e-10
    )$value
    expect_equal(
      noise_precision(list(beta = beta, nu = nu, dimension = 1L)),
      information,
      tolerance = 1e-6
    )
    expect_equal(integrate(density, -Inf, Inf)$value, 1, tolerance = 1e-6)
  }
  expect_identical(noise_precision(list(beta = 2.5, dimension = 3L)), 2.5)
})

test_that("the degrees of freedom maximise the expected log-likelihood", {
  ## the expected log-likelihood, up to a constant, for a mean of the
  ## expected logarithms of the factors minus the factors
  expected <- function(nu, mean_sum) {
    nu / 2 * log(nu / 2) - lgamma(nu / 2) + nu / 2 * mean_sum
  }
  for (mean_sum in c(-1.01, -1.2, -2, -5)) {
    nu <- update_nu(mean_sum, c(0.01, 1e4))
    best <- optimize(expected, c(0.01, 1e4),
      mean_sum = mean_sum, maximum = TRUE, tol = 1e-12
    )$maximum
    expect_equal(nu, best, tolerance = 1e-5)
  }
  ## increasing or decreasing over the whole range
  expect_identical(update_nu(-1.2, c(1, 5)), 5)
  expect_identical(update_nu(-1, c(1, 100)), 100)
  expect_identical(update_nu(-5, c(1, 100)), 1)
  expect_identical(initial_nu(NULL), NULL)
  expect_identical(initial_nu(gtm_robust(7)), 7)
  expect_identical(initial_nu(gtm_robust()), 4)
  expect_identical(initial_nu(gtm_robust(), c(6, 100)), 6)
  expect_identical(initial_nu(gtm_robust(), c(1, 3)), 3)
  expect_false(estimated_nu(NULL))
  expect_false(estimated_nu(gtm_robust(7)))
  expect_true(estimated_nu(gtm_robust()))
})

test_that("the degrees of freedom stay where the likelihood is bounded", {
  ## five basis functions go through five of 20 observations in three
  ## dimensions: s^(-15) against s^(15 nu)
  expect_identical(degenerate_nu(rep(1, 20), 3, 5), 1)
  ## the heaviest observations first
  expect_identical(degenerate_nu(c(1, 4, 1, 2, 2), 2, 2), 2 * 6 / 4)
  ## a mapping through all the observations
  expect_identical(degenerate_nu(rep(1, 4), 3, 5), 0)
  expect_identical(nu_range(gtm_robust(), 0.2), c(1, 100))
  expect_identical(nu_range(gtm_robust(), 3), c(6, 100))
  expect_identical(nu_range(gtm_robust(range = c(1, 4)), 3), c(6, 6))
  ## the likelihood under the limit grows without bound when the scale of
  ## the noise shrinks around the observations on the mapping
  data <- outlier_data(20)
  grid <- som_grid(6, 5, topology = "hexagonal")
  limit <- degenerate_nu(rep(1, 20), 4, 5)
  expect_identical(limit, 20 / 15)
  expect_warning(
    unbounded <- robust_gtm(data,
      robust = gtm_robust(1), grid = grid, max_iter = 300
    ) |>
      suppressWarnings(classes = "yasomi_warning_not_converged"),
    class = "yasomi_warning_unbounded_likelihood"
  )
  expect_gt(unbounded$beta, 1e4)
  expect_snapshot(
    fitted <- robust_gtm(data,
      robust = gtm_robust(1), grid = grid, max_iter = 2
    ) |>
      suppressWarnings(classes = "yasomi_warning_not_converged")
  )
  ## the estimated degrees of freedom stay at twice the limit or above
  estimated <- robust_gtm(data, robust = TRUE, grid = grid)
  expect_gte(estimated$nu, 2 * limit)
  expect_identical(estimated$trace$nu[1], 4)
  expect_lt(estimated$beta, 1e3)
  tight <- robust_gtm(data, robust = gtm_robust(range = c(1, 2)), grid = grid)
  expect_identical(tight$nu, 2 * limit)
})

test_that("the robust noise of a GTM is checked and described", {
  grid <- som_grid(6, 5)
  expect_null(gtm_model(grid)$robust)
  expect_null(gtm_model(grid, robust = FALSE)$robust)
  expect_identical(gtm_model(grid, robust = TRUE)$robust, gtm_robust())
  model <- gtm_model(grid, robust = gtm_robust(2))
  expect_identical(model$robust$nu, 2)
  expect_null(update(model, robust = NULL)$robust)
  expect_identical(update(gtm_model(grid), robust = TRUE)$robust, gtm_robust())
  expect_snapshot(print(gtm_robust()))
  expect_snapshot(print(gtm_robust(2.5)))
  expect_snapshot(error = TRUE, {
    gtm_robust(0)
    gtm_robust(range = c(3, 1))
    gtm_robust(range = c(0, 10))
    gtm_robust(range = 4)
    gtm_model(grid, robust = "student")
    gtm_model(grid, robust = som_robust())
  })
})

test_that("the functions of the maps work on a robust GTM", {
  data <- outlier_data()
  frame <- as.data.frame(data)
  map <- robust_gtm(frame, robust = TRUE, keep_history = TRUE)
  ## the measures of the training
  quality <- training_quality(map, "quantisation")
  expect_equal(quality$quantisation, map$trace$error, tolerance = 1e-8)
  ## imputation, descriptions and super-clusters
  holes <- frame
  holes$a[c(4, 59)] <- NA
  expect_false(anyNA(som_impute(map, holes)))
  expect_s3_class(describe_units(map), "som_description")
  expect_s3_class(super_cluster(map), "som_super_cluster")
  expect_gt(min(magnification(map)), 0)
  ## the noise is tuned as the other arguments, by the log-likelihood of
  ## the observations left out
  withr::local_seed(228)
  tuned <- without_coarse_warning(som_tune(
    gtm_model(som_grid(6, 5, topology = "hexagonal")), data,
    robust = list(FALSE, gtm_robust(3), gtm_robust()), folds = 2
  )) |>
    suppressWarnings(classes = "yasomi_warning_not_converged")
  expect_identical(tuned$results$robust, c("FALSE", "Student (3)", "Student"))
  expect_true(all(is.finite(tuned$results$criterion)))
  expect_lt(tuned$results$criterion[2], tuned$results$criterion[1])
  expect_identical(tune_axis_label("robust"), "Robust noise")
})
