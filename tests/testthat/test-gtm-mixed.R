# The generalised GTM (#227): numerical variables with a Gaussian noise and
# factors with multinomial distributions, against naive versions written
# observation by observation (helper-gtm-mixed.R).

test_that("the EM of the generalised GTM is that of its definition", {
  data <- multinomial_data(50)
  weights <- rep(c(1, 2, 0.5), length.out = 50)
  missing <- data
  missing$x[c(2, 9)] <- NA
  missing$z[9] <- NA
  missing$colour[c(5, 9, 20)] <- NA
  missing$shape[5] <- NA
  for (grid in gtm_grids()) {
    model <- gtm_model(grid,
      regularisation = 0.01, max_iter = 3, tol = 0,
      scaling = "unit_variance", factors = "multinomial"
    )
    phi <- latent_basis(model)$phi
    for (case in list(
      list(data = data, weights = NULL),
      list(data = data, weights = weights),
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
      expected <- naive_mixed_em(
        coded$data, case$weights, coded$factors, phi, start$mapping,
        start$beta, 0.01, 3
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

test_that("the penalised log-likelihood of the generalised GTM increases", {
  data <- multinomial_data()
  data$y[c(3, 7)] <- NA
  data$colour[c(7, 11)] <- NA
  for (grid in gtm_grids()) {
    map <- suppressWarnings(multinomial_gtm(data, grid = grid, max_iter = 40))
    expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
    penalty <- map$trace$log_likelihood - map$trace$penalised_log_likelihood
    expect_true(all(penalty >= 0))
    expect_true(all(magnification(map) > 0))
  }
})

test_that("a generalised GTM holds means and probabilities", {
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  expect_s3_class(map, c("gtm_numeric", "gtm_fit", "som_numeric", "som_fit"),
    exact = TRUE
  )
  expect_identical(map$multinomial, list(colour = 4:6, shape = 7:8))
  expect_identical(map$dimension, 3L)
  expect_identical(map$coding$factors, "multinomial")
  expect_identical(
    colnames(map$prototypes),
    c(
      "x", "y", "z", "colour_red", "colour_blue", "colour_green",
      "shape_circle", "shape_square"
    )
  )
  probabilities <- map$prototypes[, 4:8]
  expect_true(all(probabilities > 0 & probabilities < 1))
  expect_equal(unname(rowSums(map$prototypes[, 4:6])), rep(1, 30))
  expect_equal(unname(rowSums(map$prototypes[, 7:8])), rep(1, 30))
  # the prototypes are the mapping through its links
  linear <- latent_basis(map$model)$phi %*% map$mapping
  expect_equal(map$prototypes[, 1:3], linear[, 1:3])
  for (columns in map$multinomial) {
    e <- exp(linear[, columns])
    expect_equal(map$prototypes[, columns], e / rowSums(e))
  }
  # the indicators are counts of the levels: neither centred nor scaled
  expect_equal(unname(map$scaling$centre[4:8]), rep(0, 5))
  expect_equal(unname(map$scaling$scale[4:8]), rep(1, 5))
  expect_equal(
    unname(map$data[, 4:6]),
    unname(naive_indicators(data$colour, c("red", "blue", "green")))
  )
  # the units are the most probable ones
  expect_identical(map$unit, max.col(responsibilities(map), "first"))
  # the tidiers: probabilities of the levels, variables as they were given
  tidied <- tidy(map)
  expect_equal(
    as.matrix(tidied[colnames(map$prototypes)[4:8]]), map$prototypes[, 4:8],
    ignore_attr = TRUE
  )
  expect_equal(
    tidied$y, map$prototypes[, "y"] * sd(data$y) + mean(data$y),
    ignore_attr = TRUE
  )
  augmented <- augment(map)
  expect_identical(augmented$colour, data$colour)
  expect_identical(augmented$shape, data$shape)
  expect_equal(augmented$z, data$z)
  expect_snapshot(print(map), transform = function(lines) {
    lines[!grepl("iteration|Variance", lines)]
  })
  expect_snapshot(map$model)
})

test_that("the responsibilities of a generalised GTM follow its densities", {
  data <- multinomial_data()
  data$y[3] <- NA
  data$colour[7] <- NA
  map <- multinomial_gtm(data)
  n <- nrow(data)
  log_densities <- naive_mixed_densities(map, map$data)
  expected <- exp(log_densities - apply(log_densities, 1, max))
  expected <- expected / rowSums(expected)
  expect_equal(unname(responsibilities(map)), expected, tolerance = 1e-10)
  log_likelihood <- apply(log_densities, 1, function(l) log(mean(exp(l))))
  expect_equal(augment(map)$.log_likelihood, log_likelihood)
  expect_equal(as.numeric(logLik(map)), sum(log_likelihood), tolerance = 1e-8)
  expect_identical(
    attr(logLik(map), "df"), nrow(map$mapping) * (3L + 2L + 1L) + 1L
  )
  # new data, as they were given
  rows <- c(4, 7, 12, 3)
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
  expect_equal(
    posterior_means(map, data[rows, ]), posterior_means(map)[rows, ],
    ignore_attr = TRUE
  )
  # the squared distances are the deviances: the most probable unit is the
  # closest one
  dimension <- rowSums(!is.na(map$data[, 1:3]))
  deviance <- -2 / map$beta *
    (log_densities - dimension / 2 * log(map$beta / (2 * pi)))
  closest <- deviance[cbind(seq_len(n), map$unit)]
  expect_identical(map$unit, max.col(-deviance, "first"))
  predicted <- predict(map, data, second_unit = TRUE)
  expect_equal(predicted$.unit, map$unit)
  expect_equal(predicted$.distance^2, closest)
  expect_equal(
    predicted$.second_unit, apply(deviance, 1, function(d) order(d)[2])
  )
  expect_equal(predicted$.log_likelihood, log_likelihood)
  expect_equal(predict(map, data)[1:2], predicted[1:2])
  expect_equal(quantisation_error(map), mean(closest))
  expect_equal(quantisation_error(map, data), mean(closest))
  expect_equal(
    quantisation_error(map, weights = weights),
    sum(weights * closest) / sum(weights)
  )
  expect_equal(glance(map)$quantisation_error, mean(closest))
  # the topographic error: best and second best units apart on the grid
  second <- apply(deviance, 1, function(d) order(d)[2])
  steps <- as.matrix(stats::dist(map$model$grid$pts))
  apart <- steps[cbind(map$unit, second)] > 1 + 1e-8
  expect_equal(topographic_error(map), mean(apart))
})

test_that("the weights of a generalised GTM are replication counts", {
  # scaled beforehand: the weighted variances are corrected as those of
  # cov.wt(), which differ from those of the repeated observations
  data <- multinomial_data(40)
  data[1:3] <- scale(data[1:3])
  weights <- rep(c(1, 2, 1, 3), 10)
  repeated <- data[rep(seq_len(40), weights), ]
  weighted <- suppressWarnings(multinomial_gtm(data,
    weights = weights, scaling = "none", max_iter = 20, tol = 0
  ))
  plain <- suppressWarnings(multinomial_gtm(repeated,
    scaling = "none", max_iter = 20, tol = 0
  ))
  expect_equal(weighted$prototypes, plain$prototypes, tolerance = 1e-8)
  expect_equal(weighted$beta, plain$beta, tolerance = 1e-8)
  expect_equal(
    as.numeric(logLik(weighted)), as.numeric(logLik(plain)),
    tolerance = 1e-8
  )
  expect_equal(
    quantisation_error(weighted), quantisation_error(plain),
    tolerance = 1e-8
  )
  # zero weights leave observations out
  kept <- rep(c(1, 1, 0, 1), 10)
  left_out <- suppressWarnings(
    multinomial_gtm(data, weights = kept, max_iter = 20, tol = 0)
  )
  removed <- suppressWarnings(
    multinomial_gtm(data[kept > 0, ], max_iter = 20, tol = 0)
  )
  expect_equal(left_out$prototypes, removed$prototypes, tolerance = 1e-8)
  expect_equal(left_out$beta, removed$beta, tolerance = 1e-8)
  expect_equal(
    as.numeric(logLik(left_out)), as.numeric(logLik(removed)),
    tolerance = 1e-8
  )
})

test_that("a level without weight keeps a small probability", {
  data <- multinomial_data(40)
  data$colour <- as.character(data$colour)
  data$colour[c(3, 17)] <- "white"
  weights <- rep(1, 40)
  weights[c(3, 17)] <- 0
  map <- multinomial_gtm(data, weights = weights)
  white <- map$prototypes[, "colour_white"]
  expect_true(all(white > 0 & white < 0.1))
  expect_true(all(is.finite(predict(map, data)$.log_likelihood)))
  # a probability rounded to zero keeps finite distances
  map$prototypes[, "colour_white"] <- 0
  expect_true(all(is.finite(predict(map, data)$.distance)))
})

test_that("only the factors coded by indicators are multinomial", {
  data <- multinomial_data()
  grid <- som_grid(6, 5, topology = "hexagonal")
  # without factors, the Gaussian GTM
  plain <- small_gtm(grid, data[1:3], scaling = "unit_variance")
  same <- multinomial_gtm(data[1:3])
  expect_null(same$multinomial)
  expect_equal(same$prototypes, plain$prototypes)
  expect_equal(logLik(same), logLik(plain))
  # an ordered factor coded by its integer codes is a numerical variable
  data$size <- factor(
    c("small", "medium", "large")[1 + (data$x > -0.5) + (data$x > 0.5)],
    levels = c("small", "medium", "large"), ordered = TRUE
  )
  integer <- multinomial_gtm(data, ordered = "integer")
  expect_identical(names(integer$multinomial), c("colour", "shape"))
  expect_identical(integer$dimension, 4L)
  indicators <- multinomial_gtm(data)
  expect_identical(
    names(indicators$multinomial), c("colour", "shape", "size")
  )
  expect_identical(indicators$multinomial$size, 9:11)
  # a factor of a single level has the probability 1 and no parameter
  data$constant <- factor("a")
  constant <- multinomial_gtm(data[c("x", "y", "z", "colour", "constant")])
  expect_identical(constant$multinomial$constant, 7L)
  expect_equal(unname(constant$prototypes[, "constant_a"]), rep(1, 30))
  expect_identical(
    attr(logLik(constant), "df"), nrow(constant$mapping) * (3L + 2L) + 1L
  )
  expect_true(all(magnification(constant) > 0))
  expect_equal(predict(constant, data)$.unit, constant$unit)
  # the other specifications refuse the multinomial factors
  expect_error(som_model(grid, factors = "multinomial"), "factors")
  expect_error(kmeans_model(3, factors = "multinomial"), "factors")
})

test_that("a generalised GTM of factors alone has no Gaussian noise", {
  data <- multinomial_data()
  factors <- data[c("colour", "shape")]
  factors$sign <- factor(ifelse(data$y > 0, "positive", "negative"))
  factors$side <- factor(c("left", "middle", "right")[
    1 + (data$z > -0.4) + (data$z > 0.6)
  ])
  factors$colour[4] <- NA
  # the warning of the latent trait model, which rlang gives once in a
  # while: always here
  withr::local_options(rlib_warning_verbosity = "verbose")
  expect_warning(
    map <- multinomial_gtm(factors, regularisation = 0.1, scaling = "none"),
    class = "yasomi_warning_latent_trait"
  )
  expect_identical(map$beta, 1)
  expect_identical(map$dimension, 0L)
  expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
  expect_true(all(map$trace$beta == 1))
  expect_identical(
    attr(logLik(map), "df"), nrow(map$mapping) * (2L + 1L + 1L + 2L)
  )
  log_densities <- naive_mixed_densities(map, map$data)
  log_likelihood <- apply(log_densities, 1, function(l) log(mean(exp(l))))
  expect_equal(as.numeric(logLik(map)), sum(log_likelihood), tolerance = 1e-8)
  expect_equal(augment(map)$.log_likelihood, log_likelihood)
  # the squared distances are minus twice the logarithms of the densities
  expect_equal(
    quantisation_error(map),
    mean(-2 * log_densities[cbind(seq_len(80), map$unit)])
  )
  expect_true(all(magnification(map) > 0))
  expect_snapshot(print(map), transform = function(lines) {
    lines[!grepl("iteration", lines)]
  })
  expect_snapshot(
    again <- multinomial_gtm(factors, regularisation = 0.1, scaling = "none")
  )
  # the EM, against its definition
  model <- gtm_model(som_grid(5, 4),
    regularisation = 0.1, max_iter = 3, tol = 0, factors = "multinomial"
  )
  coded <- coded_data(factors, model)
  phi <- latent_basis(model)$phi
  space <- mixed_space(coded$data, NULL, coded$factors)
  prototypes <- compute_init(model$init, coded$data, model$grid, NULL)$
    prototypes
  mapping <- space$uncentre_mapping(solve_regularised(
    crossprod(phi), crossprod(phi, space$centre_prototypes(prototypes)), 0.1
  ))
  result <- gtm_em(space, model, phi, mapping, 1, keep_history = FALSE)
  expected <- naive_mixed_em(
    coded$data, NULL, coded$factors, phi, mapping, 1, 0.1, 3
  )
  expect_equal(result$prototypes, expected$prototypes,
    tolerance = 1e-8, ignore_attr = TRUE
  )
  expect_equal(result$trace$log_likelihood, expected$log_likelihood,
    tolerance = 1e-8
  )
  direct <- suppressWarnings(fit(model, factors))
  expect_equal(direct$prototypes, result$prototypes)
})

test_that("neighbouring prototypes of a generalised GTM follow its metric", {
  map <- multinomial_gtm()
  grid <- map$model$grid
  beta <- map$beta
  embedded <- cbind(
    map$prototypes[, 1:3], 2 * sqrt(map$prototypes[, 4:8]) / sqrt(beta)
  )
  # the squared distance of the means, plus 8 / beta times one minus the
  # Bhattacharyya coefficient of each factor
  first <- map$prototypes[1, ]
  second <- map$prototypes[2, ]
  affinity <- function(columns) sum(sqrt(first[columns] * second[columns]))
  squared <- sum((first[1:3] - second[1:3])^2) +
    8 / beta * (1 - affinity(4:6)) + 8 / beta * (1 - affinity(7:8))
  expect_equal(sum((embedded[1, ] - embedded[2, ])^2), squared)
  expect_equal(
    c(all_prototype_distances(map)), c(stats::dist(embedded)),
    ignore_attr = TRUE
  )
  pairs <- neighbour_pairs(grid)
  steps <- sqrt(rowSums(
    (embedded[pairs[, 1], ] - embedded[pairs[, 2], ])^2
  ))
  expect_equal(glance(map)$prototype_step, median(steps) * sqrt(beta))
  # the magnification factors, by finite differences of this embedding
  embed <- function(x) {
    values <- mapped_point(map$model, map$mapping, x)
    for (columns in map$multinomial) {
      e <- exp(values[columns])
      values[columns] <- 2 * sqrt(e / sum(e)) / sqrt(beta)
    }
    values
  }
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
    }, double(8))
    sqrt(det(crossprod(jacobian)))
  })
  expect_equal(magnification_at(map, points), factors, tolerance = 1e-6)
  expect_equal(magnification(map), magnification_at(map, grid$pts))
  # the Fisher information of a factor along a direction: the sum of the
  # squared derivatives of its probabilities over these probabilities
  jacobian <- latent_jacobian(map)[[1]]
  probabilities <- function(x) {
    e <- exp(mapped_point(map$model, map$mapping, x)[4:6])
    e / sum(e)
  }
  x <- grid$pts[8, ]
  slope <- (probabilities(x + c(step, 0)) - probabilities(x - c(step, 0))) /
    (2 * step)
  expect_equal(
    beta * sum(jacobian[8, 4:6]^2), sum(slope^2 / probabilities(x)),
    tolerance = 1e-6
  )
})

test_that("a generalised GTM refuses what its model does not define", {
  data <- multinomial_data()
  map <- multinomial_gtm(data, keep_history = TRUE)
  unsupported <- function(code) {
    expect_error(code, class = "yasomi_error_unsupported")
  }
  # distances between distant prototypes
  expect_snapshot(prototype_distances(map), error = TRUE)
  unsupported(super_cluster(map, k = 3))
  unsupported(super_cluster(map, contiguous = TRUE))
  unsupported(kaski_lagus_error(map))
  unsupported(kaski_lagus_error(map, new_data = data))
  unsupported(topographic_product(map))
  unsupported(gradient_field(map))
  unsupported(trustworthiness(map, level = "prototypes"))
  unsupported(co_ranking(map, level = "prototypes"))
  unsupported(training_quality(map, "kaski_lagus_error"))
  unsupported(training_quality(map, "spread"))
  expect_true(is.na(glance(map)$kaski_lagus_error))
  # distances between observations
  expect_snapshot(co_ranking(map), error = TRUE)
  unsupported(trustworthiness(map))
  unsupported(co_ranking(map, new_data = data[1:5, ]))
  # groups of units given by the user need no distance, their sums of
  # squares do
  groups <- rep(1:3, each = 10)
  clusters <- super_cluster(map, clusters = groups)
  probabilities <- vapply(
    1:3, function(g) rowSums(responsibilities(map)[, groups == g]),
    double(nrow(data))
  )
  expect_equal(
    predict(clusters, data)$.super_cluster, max.col(probabilities, "first")
  )
  unsupported(summary(clusters))
  # the neighbouring latent points are compared by the metric of the model
  beta <- map$beta
  embedded <- cbind(
    map$prototypes[, 1:3], 2 * sqrt(map$prototypes[, 4:8]) / sqrt(beta)
  )
  full <- u_matrix(map, form = "full")
  middle <- colMeans(map$model$grid$pts[1:2, ])
  between <- is.na(full$unit) & abs(full$x - middle[1]) < 1e-8 &
    abs(full$y - middle[2]) < 1e-8
  expect_equal(
    full$distance[between], sqrt(sum((embedded[1, ] - embedded[2, ])^2))
  )
  torus <- multinomial_gtm(data, grid = som_grid(6, 5, wrap = "both"))
  expect_s3_class(with_shift(torus), "gtm_fit")
  # a GTM of coded factors has every distance
  coded <- without_coarse_warning(
    fit(gtm_model(map$model$grid, scaling = "unit_variance"), data)
  )
  expect_s3_class(prototype_distances(coded), "som_prototype_dist")
  expect_s3_class(super_cluster(coded, k = 3), "som_super_cluster")
})

test_that("the functions of the maps work on a generalised GTM", {
  data <- multinomial_data()
  map <- multinomial_gtm(data, keep_history = TRUE)
  # a missing value takes that of the most probable unit
  incomplete <- data[1:6, ]
  incomplete$colour[2] <- NA
  incomplete$y[4] <- NA
  unit <- predict(map, incomplete)$.unit
  imputed <- som_impute(map, incomplete)
  expect_false(anyNA(imputed))
  expect_identical(
    as.character(imputed$colour[2]),
    c("red", "blue", "green")[which.max(map$prototypes[unit[2], 4:6])]
  )
  expect_equal(imputed$y[4], tidy(map)$y[unit[4]])
  expect_equal(imputed$x, incomplete$x)
  # descriptions and importance, by variable
  expect_setequal(describe_units(map)$variable, names(data))
  importance <- withr::with_seed(3, variable_importance(map, n_perm = 3))
  expect_setequal(importance$variable, names(data))
  # the measures along the training use the noise of each iteration
  expect_identical(dim(map$history), c(30L, 8L, nrow(map$trace)))
  expect_equal(map$history[, , nrow(map$trace)], map$prototypes,
    ignore_attr = TRUE
  )
  quality <- training_quality(map)
  expect_named(
    quality,
    c(
      "assignment", "iteration", "log_likelihood", "stable",
      "quantisation_error", "topographic_error"
    )
  )
  expect_equal(quality$quantisation_error, map$trace$error)
  expect_equal(
    quality$topographic_error[nrow(quality)], topographic_error(map)
  )
  early <- map
  early$prototypes[] <- map$history[, , 3]
  early$beta <- map$trace$beta[3]
  expect_equal(quality$topographic_error[3], topographic_error(early))
  expect_equal(quality$quantisation_error[3], quantisation_error(early, data))
  # tuning, by the likelihood of the observations left out
  model <- gtm_model(map$model$grid,
    scaling = "unit_variance", factors = "multinomial"
  )
  tuned <- without_coarse_warning(withr::with_seed(
    4, som_tune(model, data, regularisation = c(0.001, 0.1), folds = 2)
  ))
  expect_identical(nrow(tuned$results), 2L)
  expect_false(is.null(tuned$best$multinomial))
})

test_that("new data of a generalised GTM can lack levels and variables", {
  data <- multinomial_data()
  map <- multinomial_gtm(data)
  posterior <- function(coded) {
    log_densities <- naive_mixed_densities(map, coded)
    r <- exp(log_densities - apply(log_densities, 1, max))
    r / rowSums(r)
  }
  # an unknown level is a missing value, with a single warning
  new <- data[1:6, ]
  new$colour <- as.character(new$colour)
  new$colour[2] <- "purple"
  expect_snapshot(predicted <- predict(map, new))
  missing <- data[1:6, ]
  missing$colour[2] <- NA
  expect_equal(predicted, predict(map, missing))
  coded <- map$data[1:6, ]
  coded[2, 4:6] <- NA
  expect_equal(
    unname(responsibilities(map, missing)), posterior(coded),
    tolerance = 1e-10
  )
  # the factors hidden: the numerical variables alone
  hidden <- data[1:6, ]
  hidden$colour <- NA
  hidden$shape <- NA
  coded <- map$data[1:6, ]
  coded[, 4:8] <- NA
  expect_equal(
    unname(responsibilities(map, hidden)), posterior(coded),
    tolerance = 1e-10
  )
  # the numerical variables hidden: the levels alone
  hidden <- data[1:6, ]
  hidden[1:3] <- NA_real_
  coded <- map$data[1:6, ]
  coded[, 1:3] <- NA
  expect_equal(
    unname(responsibilities(map, hidden)), posterior(coded),
    tolerance = 1e-10
  )
  # an observation needs an observed value
  hidden$colour <- NA
  hidden$shape <- NA
  expect_error(
    responsibilities(map, hidden),
    class = "yasomi_error_missing_data"
  )
})
