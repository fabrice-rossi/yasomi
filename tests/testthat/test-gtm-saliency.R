# Tests of the GTM with the saliency of its variables (#229): the EM
# algorithm against a naive version written with the densities, the
# outputs of the fitted map and its geometry.

test_that("gtm_saliency() specifies the saliencies", {
  specification <- gtm_saliency()
  expect_s3_class(specification, "gtm_saliency")
  expect_identical(
    unclass(specification), list(saliency = NULL, penalty = TRUE, prior = 1)
  )
  expect_match(format(specification), "penalised estimates")
  expect_match(format(gtm_saliency(penalty = FALSE)), "maximum likelihood")
  expect_match(format(gtm_saliency(c(1, 0.5))), "given")
  expect_output(print(specification), "Saliency of the variables")
  expect_error(gtm_saliency("a"), "saliency")
  expect_error(gtm_saliency(c(0.5, 2)), "saliency")
  expect_error(gtm_saliency(c(0.5, NA)), "saliency")
  expect_error(gtm_saliency(numeric(0)), "saliency")
  expect_error(gtm_saliency(0), "positive")
  expect_error(gtm_saliency(penalty = NA), "penalty")
  expect_error(gtm_saliency(prior = -1), "prior")
  # in the specification of a GTM
  grid <- som_grid(8, 6)
  expect_null(gtm_model(grid)$saliency)
  model <- gtm_model(grid, saliency = TRUE)
  expect_identical(model$saliency, gtm_saliency())
  expect_identical(
    gtm_model(grid, saliency = gtm_saliency(1))$saliency, gtm_saliency(1)
  )
  expect_error(gtm_model(grid, saliency = "yes"), "saliency")
  expect_match(format(model), "Saliency of the variables: penalised",
    all = FALSE
  )
  expect_false(any(grepl("Saliency", format(gtm_model(grid)))))
  expect_null(update(model, saliency = FALSE)$saliency)
})

test_that("the EM of the GTM with saliencies is that of its definition", {
  data <- saliency_data(60)
  incomplete <- data
  incomplete[c(3, 70, 140, 200, 290)] <- NA
  incomplete[7, 4:5] <- NA
  cases <- list(
    list(data = data, weights = NULL, group = 1:5),
    list(data = data, weights = rep(c(1, 2, 0.5), 20), group = 1:5),
    list(data = incomplete, weights = NULL, group = 1:5),
    # two columns of the same variable
    list(data = incomplete, weights = NULL, group = c(1L, 2L, 2L, 3L, 4L))
  )
  for (case in cases) {
    variables <- max(case$group)
    options <- list(
      gtm_saliency(), gtm_saliency(penalty = FALSE), gtm_saliency(prior = 0),
      gtm_saliency(1, prior = 3),
      gtm_saliency(c(1, 0.5, 1, 0, 0.2)[seq_len(variables)])
    )
    for (option in options) {
      both <- saliency_both(case$data, case$weights, option, case$group)
      result <- both$result
      expected <- both$expected
      expect_equal(result$prototypes, expected$prototypes,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_equal(unname(result$saliency), expected$saliency,
        tolerance = 1e-8
      )
      expect_equal(unname(result$variances), expected$variances,
        tolerance = 1e-8
      )
      expect_equal(result$common$mean, expected$mean,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_equal(result$common$variance, expected$spread,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_equal(result$trace$log_likelihood, expected$log_likelihood,
        tolerance = 1e-8
      )
      expect_equal(
        result$trace$penalised_log_likelihood, expected$penalised,
        tolerance = 1e-8
      )
      expect_equal(result$saliency_history, expected$saliencies,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_identical(
        result$unit,
        as.numeric(max.col(expected$responsibilities, ties.method = "first"))
      )
    }
  }
})

test_that("the penalised log-likelihood of the GTM with saliencies increases", {
  options <- list(
    gtm_saliency(1), gtm_saliency(c(1, 0.5, 1, 0, 0.2)), gtm_saliency(),
    gtm_saliency(penalty = FALSE)
  )
  for (option in options) {
    map <- saliency_gtm(saliency = option)
    expect_true(map$converged)
    steps <- diff(map$trace$penalised_log_likelihood)
    # a variable that reaches or leaves 0 or 1 changes the penalty
    bound <- map$saliency_history == 0 | map$saliency_history == 1
    same <- rowSums(bound[-1, , drop = FALSE] != bound[-nrow(bound), ]) == 0
    expect_true(all(steps[same] > -1e-9))
    expect_true(all(magnification(map) > 0))
  }
})

test_that("a GTM with saliencies holds the parameters of its noise", {
  data <- saliency_data()
  map <- saliency_gtm(data)
  expect_s3_class(map, c("gtm_numeric", "gtm_fit", "som_numeric", "som_fit"),
    exact = TRUE
  )
  expect_named(map$saliency, colnames(data))
  expect_true(all(map$saliency >= 0 & map$saliency <= 1))
  expect_named(map$variances, colnames(data))
  expect_true(all(map$variances > 0))
  # the common distributions are those of all the observations
  expect_named(map$common, c("mean", "variance"))
  expect_identical(rownames(map$common), colnames(data))
  expect_equal(map$common$mean, unname(colMeans(data)))
  expect_equal(
    map$common$variance, unname(colMeans(sweep(data, 2, colMeans(data))^2))
  )
  steps <- nrow(map$trace)
  expect_identical(dim(map$saliency_history), c(steps, 5L))
  expect_identical(colnames(map$saliency_history), colnames(data))
  expect_identical(unname(map$saliency_history[1, ]), rep(0.5, 5))
  expect_identical(map$saliency_history[steps, ], map$saliency)
  expect_equal(map$beta, sum(map$saliency) / sum(map$saliency * map$variances))
  expect_identical(map$trace$beta[steps], map$beta)
  expect_equal(map$prototypes, latent_basis(map$model)$phi %*% map$mapping,
    ignore_attr = TRUE
  )
  # their description
  expect_match(format(map), "Saliency of the 5 variables", all = FALSE)
  described <- summary(map)
  expect_identical(described$saliency, map$saliency)
  expect_identical(described$variances, map$variances)
  expect_match(format(described), "Variances of the Gaussians: one per",
    all = FALSE
  )
  expect_identical(glance(map)$iterations, steps - 1L)
  # a plain GTM has none of them
  plain <- saliency_gtm(data, saliency = FALSE)
  expect_null(plain[["saliency"]])
  expect_null(plain$variances)
  expect_false(any(grepl("Saliency", format(plain))))
  # columns without names
  expect_warning(
    bare <- saliency_gtm(unname(data), max_iter = 2, tol = 0),
    "did not converge"
  )
  expect_named(bare$saliency, paste0("V", 1:5))
})

test_that("a variance per variable tells the noise variables", {
  data <- saliency_data()
  map <- saliency_gtm(data, saliency = gtm_saliency(1))
  expect_identical(unname(map$saliency), rep(1, 5))
  expect_true(all(map$saliency_history == 1))
  explained <- 1 - map$variances / map$common$variance
  expect_equal(saliency_explained(map), explained)
  expect_true(all(explained[1:3] > 0.5))
  expect_true(all(explained[4:5] < 0.2))
  expect_equal(map$beta, 1 / mean(map$variances))
})

test_that("the saliencies tell the noise variables", {
  skip_on_cran()
  map <- saliency_gtm(saliency_data(400))
  expect_true(all(map$saliency[1:3] > 0.9))
  expect_true(all(map$saliency[4:5] < 0.1))
  expect_identical(
    unname(is.na(saliency_explained(map))), unname(map$saliency == 0)
  )
})

test_that("the outputs of a GTM with saliencies follow its densities", {
  data <- saliency_data()
  for (option in list(gtm_saliency(), gtm_saliency(c(1, 0.5, 1, 0, 0.2)))) {
    map <- saliency_gtm(data, saliency = option)
    densities <- naive_saliency_densities(map, data)
    likelihood <- rowSums(densities$joint)
    expect_equal(responsibilities(map), densities$joint / likelihood,
      ignore_attr = TRUE
    )
    expect_equal(as.numeric(logLik(map)), sum(log(likelihood)))
    expect_equal(
      as.numeric(logLik(map)), map$trace$log_likelihood[nrow(map$trace)]
    )
    expect_equal(as.numeric(logLik(map, new_data = data)), sum(log(likelihood)))
    expect_equal(augment(map)$.log_likelihood, log(likelihood))
    # the parameters of the distributions in use
    saliency <- unname(map$saliency)
    estimated <- is.null(option$saliency)
    expect_identical(
      attr(logLik(map), "df"),
      sum(saliency > 0) * (nrow(map$mapping) + 1L) + 2L * sum(saliency < 1) +
        estimated * sum(saliency > 0 & saliency < 1)
    )
    # the best matching unit is the most probable latent point, and the
    # squared distance the deviance over beta
    units <- max.col(densities$joint, ties.method = "first")
    expect_equal(map$unit, units)
    units_count <- ncol(densities$joint)
    deviance <- 2 * log(densities$best / (densities$joint * units_count))
    expect_true(all(deviance > -1e-10))
    expect_equal(observation_distances(map), deviance / map$beta,
      ignore_attr = TRUE
    )
    closest <- deviance[cbind(seq_len(nrow(data)), units)] / map$beta
    predicted <- predict(map, data)
    expect_equal(predicted$.unit, units)
    expect_equal(predicted$.distance, sqrt(closest))
    expect_equal(quantisation_error(map), mean(closest))
    expect_equal(map$trace$error[nrow(map$trace)], mean(closest))
  }
  # new data with missing values
  incomplete <- data[1:10, ]
  incomplete[2, 1] <- NA
  incomplete[5, 4:5] <- NA
  densities <- naive_saliency_densities(map, incomplete)
  expect_equal(
    responsibilities(map, incomplete),
    densities$joint / rowSums(densities$joint),
    ignore_attr = TRUE
  )
  expect_equal(
    predict(map, incomplete)$.unit,
    max.col(densities$joint, ties.method = "first")
  )
  # a map fitted to data with missing values
  holes <- data
  holes[c(3, 70, 140, 200, 290)] <- NA
  holes[7, 4:5] <- NA
  fitted <- saliency_gtm(holes)
  densities <- naive_saliency_densities(fitted, holes)
  likelihood <- rowSums(densities$joint)
  expect_equal(as.numeric(logLik(fitted)), sum(log(likelihood)))
  expect_equal(responsibilities(fitted), densities$joint / likelihood,
    ignore_attr = TRUE
  )
  expect_equal(fitted$unit, max.col(densities$joint, ties.method = "first"))
  # a variable of saliency 0 changes the density of an observation, not
  # its place on the map
  moved <- data
  moved[, 4] <- rev(moved[, 4]) + 3
  places <- c(".unit", ".distance", ".x", ".y")
  expect_equal(predict(map, moved)[places], predict(map, data)[places])
  expect_equal(responsibilities(map, moved), responsibilities(map))
})

test_that("the geometry of a GTM with saliencies weights its variables", {
  map <- saliency_gtm(saliency = gtm_saliency(c(1, 0.6, 1, 0, 0.3)))
  grid <- map$model$grid
  scales <- sqrt(map$saliency / (map$variances * map$beta))
  expect_equal(saliency_scales(map), scales)
  embedded <- sweep(map$prototypes, 2, scales, "*")
  expect_equal(
    c(prototype_distances(map)), c(stats::dist(embedded)),
    ignore_attr = TRUE
  )
  pairs <- neighbour_pairs(grid)
  steps <- sqrt(rowSums((embedded[pairs[, 1], ] - embedded[pairs[, 2], ])^2))
  expect_equal(glance(map)$prototype_step, median(steps) * sqrt(map$beta))
  # the magnification factors, by finite differences of this embedding
  embed <- function(x) mapped_point(map$model, map$mapping, x) * scales
  step <- 1e-5
  range <- apply(grid$pts, 2, range)
  points <- cbind(
    seq(range[1, 1] + 0.2, range[2, 1] - 0.2, length.out = 7),
    seq(range[1, 2] + 0.3, range[2, 2] - 0.1, length.out = 7)
  )
  factors <- apply(points, 1, function(x) {
    jacobian <- vapply(1:2, function(axis) {
      move <- c(0, 0)
      move[axis] <- step
      (embed(x + move) - embed(x - move)) / (2 * step)
    }, double(5))
    sqrt(det(crossprod(jacobian)))
  })
  expect_equal(magnification_at(map, points), factors, tolerance = 1e-6)
  expect_equal(magnification(map), magnification_at(map, grid$pts))
  # a variance per variable equal for all is the geometry of a plain GTM
  even <- map
  even$saliency[] <- 1
  even$variances[] <- 1 / map$beta
  expect_equal(saliency_scales(even), rep(1, 5), ignore_attr = TRUE)
  # without any salient variable, the scale is that of the data
  noise <- list(saliency = c(0, 0), variances = c(1, 2), spread = c(2, 6))
  expect_identical(saliency_beta(noise, 1:2), 0.25)
})

test_that("given saliencies are kept, and 0 leaves a variable out", {
  data <- saliency_data()
  map <- saliency_gtm(data,
    saliency = gtm_saliency(c(noise2 = 0, a = 1, c = 1, b = 1, noise1 = 0))
  )
  expect_identical(
    map$saliency, c(a = 1, b = 1, c = 1, noise1 = 0, noise2 = 0)
  )
  expect_true(all(t(map$saliency_history) == map$saliency))
  # the map says nothing of the variables left out
  expect_equal(
    map$prototypes[, 4:5],
    matrix(colMeans(data)[4:5], nrow(map$prototypes), 2, byrow = TRUE),
    ignore_attr = TRUE
  )
  # it is the map of the other variables, with a variance each
  three <- saliency_gtm(data[, 1:3], saliency = gtm_saliency(1))
  expect_equal(map$prototypes[, 1:3], three$prototypes, tolerance = 1e-5)
  expect_equal(map$variances[1:3], three$variances, tolerance = 1e-5)
  expect_equal(responsibilities(map), responsibilities(three),
    tolerance = 1e-5
  )
  expect_identical(map$unit, three$unit)
  left <- stats::dnorm(
    data[, 4:5], rep(map$common$mean[4:5], each = nrow(data)),
    rep(sqrt(map$common$variance[4:5]), each = nrow(data)),
    log = TRUE
  )
  expect_equal(
    as.numeric(logLik(map)) - as.numeric(logLik(three)), sum(left),
    tolerance = 1e-5
  )
  expect_identical(attr(logLik(three), "df"), 3L * (nrow(map$mapping) + 1L))
  expect_identical(attr(logLik(map), "df"), attr(logLik(three), "df") + 4L)
  # saliencies that do not match the variables
  expect_error(
    saliency_gtm(data, saliency = gtm_saliency(c(1, 0))),
    class = "yasomi_error_dimension"
  )
  expect_error(
    saliency_gtm(data,
      saliency = gtm_saliency(c(z = 1, a = 0, b = 1, c = 1, noise1 = 1))
    ),
    class = "yasomi_error_dimension"
  )
  # given prototypes are used as they are
  start <- three$prototypes[, c(1:3, 1:2)]
  colnames(start) <- colnames(data)
  again <- saliency_gtm(data,
    saliency = gtm_saliency(c(1, 1, 1, 0, 0)), init = som_init_given(start)
  )
  expect_equal(again$prototypes[, 1:3], three$prototypes, tolerance = 0.01)
})

test_that("the columns of a term of a formula share its saliency", {
  data <- as.data.frame(saliency_data())
  map <- without_coarse_warning(fit(
    gtm_model(som_grid(8, 6, topology = "hexagonal"),
      saliency = gtm_saliency(c(1, 1, 0.5, 1)), scaling = "unit_variance"
    ),
    data, ~ a + b + poly(c, 2) + noise1
  ))
  expect_named(map$saliency, c("a", "b", "poly(c, 2)", "noise1"))
  expect_identical(length(map$variances), 5L)
  expect_identical(nrow(map$common), 5L)
  group <- c(1L, 2L, 3L, 3L, 4L)
  expect_equal(
    unname(saliency_scales(map)),
    unname(sqrt(map$saliency[group] / (map$variances * map$beta)))
  )
  expect_identical(
    attr(logLik(map), "df"), 5L * (nrow(map$mapping) + 1L) + 2L * 2L
  )
  explained <- saliency_explained(map)
  expect_named(explained, names(map$saliency))
  expect_equal(
    explained[[3]],
    1 - sum(map$variances[3:4]) / sum(map$common$variance[3:4])
  )
  # the densities are those of the scaled data, new data are scaled too
  densities <- naive_saliency_densities(map, map$data)
  expect_equal(
    responsibilities(map), densities$joint / rowSums(densities$joint),
    ignore_attr = TRUE
  )
  expect_equal(predict(map, data)$.unit, map$unit)
})

test_that("the functions of the maps work on a GTM with saliencies", {
  data <- saliency_data()
  map <- saliency_gtm(data, keep_history = TRUE)
  steps <- nrow(map$trace)
  # the measures along the training use the noise of each iteration
  expect_identical(dim(map$history), c(48L, 5L, steps))
  expect_identical(length(map$noise_history), steps)
  quality <- training_quality(map)
  expect_equal(quality$quantisation_error, map$trace$error)
  expect_equal(quality$topographic_error[steps], topographic_error(map))
  early <- saliency_iteration(map, map$trace$beta[3], 3L)
  early$prototypes[] <- map$history[, , 3]
  expect_identical(unname(early$saliency), unname(map$saliency_history[3, ]))
  expect_equal(quality$quantisation_error[3], quantisation_error(early, data))
  # a missing value takes that of the most probable unit
  incomplete <- data[1:6, ]
  incomplete[2, 1] <- NA
  incomplete[4, 3] <- NA
  unit <- predict(map, incomplete)$.unit
  imputed <- som_impute(map, incomplete)
  expect_false(anyNA(imputed))
  expect_equal(imputed[2, 1], map$prototypes[unit[2], 1], ignore_attr = TRUE)
  expect_equal(imputed[4, 3], map$prototypes[unit[4], 3], ignore_attr = TRUE)
  # descriptions, importance and super-clusters
  expect_setequal(describe_units(map)$variable, colnames(data))
  importance <- withr::with_seed(3, variable_importance(map, n_perm = 3))
  expect_setequal(importance$variable, colnames(data))
  clusters <- super_cluster(map, k = 3)
  expect_identical(
    predict(clusters, data)$.super_cluster,
    max.col(responsibilities(clusters), ties.method = "first")
  )
  # tuning, by the likelihood of the observations left out
  model <- gtm_model(map$model$grid)
  tuned <- without_coarse_warning(withr::with_seed(
    4, som_tune(model, data, saliency = list(FALSE, gtm_saliency(1)), folds = 2)
  ))
  expect_identical(tuned$results$saliency, c("FALSE", "given"))
  expect_identical(tune_label(gtm_saliency()), "penalised estimates")
  expect_identical(tune_axis_label("saliency"), "Saliency of the variables")
})

test_that("the saliencies are for numerical variables with Gaussian noise", {
  data <- saliency_data()
  grid <- som_grid(8, 6, topology = "hexagonal")
  model <- gtm_model(grid, saliency = TRUE)
  mixed <- data.frame(data, f = gl(3, 40))
  expect_error(fit(model, mixed), class = "yasomi_error_unsupported")
  expect_error(
    fit(update(model, factors = "multinomial"), mixed),
    class = "yasomi_error_unsupported"
  )
  ordered <- data.frame(data, f = factor(gl(3, 40), ordered = TRUE))
  expect_error(
    fit(update(model, ordered = "integer"), ordered),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    fit(update(model, robust = TRUE), data),
    class = "yasomi_error_unsupported"
  )
  expect_error(fit(model, dist(data)), class = "yasomi_error_unsupported")
  expect_error(
    fit(model, as_kernel_matrix(tcrossprod(data))),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    fit(model, reduced_data(data, rank = 3)),
    class = "yasomi_error_unsupported"
  )
})
