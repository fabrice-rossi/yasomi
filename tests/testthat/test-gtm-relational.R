# The relational and kernel GTM (#157)

#' A naive EM of the relational GTM, observation by observation
#'
#' The prototypes are the coefficients `phi %*% mapping`, whose rows sum to
#' one; their squared distances to the observations come from the
#' relational formula, negative values replaced by zero. The M step fits
#' the coefficients centred on those of the centre of mass.
#' @noRd
gtm_em_relational_r <- function(squared, weights, phi, mapping, beta,
                                regularisation, dimension, iterations) {
  n <- nrow(squared)
  units <- nrow(phi)
  if (is.null(weights)) weights <- rep(1, n)
  centre <- weights / sum(weights)
  relational <- function(alpha) {
    distances <- matrix(0, n, units)
    for (i in seq_len(n)) {
      for (k in seq_len(units)) {
        a <- alpha[k, ]
        distances[i, k] <- max(
          sum(a * squared[i, ]) - 0.5 * sum(a * (squared %*% a)), 0
        )
      }
    }
    distances
  }
  log_likelihoods <- double(iterations + 1)
  betas <- double(iterations + 1)
  for (iteration in 0:iterations) {
    alpha <- phi %*% mapping
    distances <- relational(alpha)
    densities <- (beta / (2 * pi))^(dimension / 2) * exp(-beta / 2 * distances)
    log_likelihoods[iteration + 1] <- sum(weights * log(rowMeans(densities)))
    betas[iteration + 1] <- beta
    r <- densities / rowSums(densities)
    if (iteration == iterations) break
    g <- colSums(weights * r)
    ## row i: the coefficients of observation i minus those of the centre
    centred <- diag(n) - matrix(centre, n, n, byrow = TRUE)
    mapping <- solve(
      t(phi) %*% diag(g) %*% phi + diag(regularisation / beta, ncol(phi)),
      t(phi) %*% t(weights * r) %*% centred
    )
    mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] + centre
    beta <- sum(weights) * dimension / sum(weights * r * relational(phi %*% mapping))
  }
  list(
    prototypes = alpha, beta = beta, log_likelihood = log_likelihoods,
    betas = betas, responsibilities = r
  )
}

test_that("the GTM of Euclidean distances is the GTM of the vectors (#157)", {
  data <- gtm_data()
  weights <- rep(c(1, 2, 0.5), length.out = nrow(data))
  kernel <- as_kernel_matrix(tcrossprod(data))
  new_data <- gtm_data()[c(2, 7, 30), ] + 0.1
  for (grid in gtm_grids()) {
    for (w in list(NULL, weights)) {
      vector <- small_gtm(grid, data, weights = w)
      relational <- small_gtm(grid, dist(data), weights = w)
      kernel_map <- small_gtm(grid, kernel, weights = w)
      expect_s3_class(relational, c("gtm_relational", "gtm_fit"))
      expect_s3_class(relational, "som_relational")
      expect_s3_class(kernel_map, c("gtm_kernel", "gtm_fit"))
      expect_s3_class(kernel_map, "som_kernel")
      for (map in list(relational, kernel_map)) {
        expect_identical(map$dimension, 4L)
        expect_equal(rowSums(map$prototypes), rep(1, grid$size))
        expect_equal(map$prototypes %*% data, vector$prototypes,
          tolerance = 1e-8, ignore_attr = TRUE
        )
        expect_identical(map$unit, vector$unit)
        expect_equal(map$trace, vector$trace, tolerance = 1e-8)
        expect_equal(map$beta, vector$beta, tolerance = 1e-8)
        expect_equal(responsibilities(map), responsibilities(vector),
          tolerance = 1e-8, ignore_attr = TRUE
        )
        expect_equal(posterior_means(map), posterior_means(vector),
          tolerance = 1e-8, ignore_attr = TRUE
        )
        expect_equal(magnification(map), magnification(vector),
          tolerance = 1e-8
        )
        expect_equal(logLik(map), logLik(vector), tolerance = 1e-8)
        expect_equal(glance(map), glance(vector), tolerance = 1e-8)
      }
      # new observations, as dissimilarities and as kernel values
      expected <- responsibilities(vector, new_data)
      dissimilarities <- sqrt(outer(
        rowSums(data^2), rowSums(new_data^2), "+"
      ) - 2 * tcrossprod(data, new_data))
      expect_equal(responsibilities(relational, dissimilarities), expected,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      products <- tcrossprod(data, new_data)
      norms <- rowSums(new_data^2)
      expect_equal(
        responsibilities(kernel_map, products, new_data_norms = norms),
        expected,
        tolerance = 1e-8, ignore_attr = TRUE
      )
      expect_equal(
        logLik(kernel_map, products, new_data_norms = norms),
        logLik(vector, new_data),
        tolerance = 1e-8
      )
      expect_equal(
        posterior_means(relational, dissimilarities),
        posterior_means(vector, new_data),
        tolerance = 1e-8, ignore_attr = TRUE
      )
    }
  }
})

test_that("the EM of the relational GTM follows its equations (#157)", {
  data <- gtm_data()
  weights <- rep(c(1, 2, 0.5), length.out = nrow(data))
  cases <- list(
    list(data = dist(data), weights = NULL, dimension = 4L),
    list(data = dist(data), weights = weights, dimension = 2L),
    ## not Euclidean: negative squared distances replaced by zero
    list(data = eurodist / 1000, weights = NULL, dimension = 11L),
    list(
      data = eurodist / 1000, weights = rep(1:3, length.out = 21),
      dimension = 11L
    )
  )
  for (grid in gtm_grids()[c("sheet", "torus", "sphere")]) {
    model <- gtm_model(grid, regularisation = 0.01, max_iter = 4, tol = 0)
    phi <- latent_basis(model)$phi
    for (case in cases) {
      squared <- as.matrix(case$data)^2
      space <- coefficient_space(squared, case$weights, case$dimension)
      prototypes <- complete_initial_coefficients(
        compute_init(model$init, case$data, grid, case$weights)$prototypes,
        FALSE
      )
      without_negative_warning({
        start <- gtm_start(space, model, phi, prototypes, c(1, 0.5, 0.2))
        result <- gtm_em(space, model, phi, start$mapping, start$beta,
          keep_history = FALSE
        )
        expected <- gtm_em_relational_r(
          squared, case$weights, phi, start$mapping, start$beta, 0.01,
          case$dimension, 4
        )
      })
      expect_equal(result$prototypes, expected$prototypes, tolerance = 1e-8)
      expect_equal(result$beta, expected$beta, tolerance = 1e-8)
      expect_equal(result$trace$log_likelihood, expected$log_likelihood,
        tolerance = 1e-8
      )
      expect_equal(result$trace$beta, expected$betas, tolerance = 1e-8)
      expect_identical(
        result$unit,
        max.col(expected$responsibilities, ties.method = "first")
      )
    }
  }
})

test_that("the penalised log-likelihood of the relational GTM increases (#157)", {
  data <- gtm_data()
  for (grid in gtm_grids()) {
    maps <- list(
      small_gtm(grid, dist(data), max_iter = 30),
      small_gtm(grid, as_kernel_matrix(exp(-as.matrix(dist(data))^2 / 4)),
        max_iter = 30, scaling = "unit_variance", dimension = 6
      )
    ) |>
      suppressWarnings(classes = "yasomi_warning_not_converged")
    for (map in maps) {
      expect_true(all(diff(map$trace$penalised_log_likelihood) > -1e-9))
    }
  }
})

test_that("the dimension of a relational GTM is the rank of its embedding (#157)", {
  data <- gtm_data()
  rank <- function(d) {
    n <- attr(d, "Size")
    centring <- diag(n) - 1 / n
    values <- eigen(-0.5 * centring %*% as.matrix(d)^2 %*% centring,
      symmetric = TRUE, only.values = TRUE
    )$values
    sum(values > 1e-10 * max(values))
  }
  grid <- som_grid(5, 4)
  for (d in list(dist(data), dist(data[, 1:2]), eurodist)) {
    map <- without_negative_warning(small_gtm(grid, d, scaling = "unit_variance"))
    expect_identical(map$dimension, rank(d))
    expect_identical(
      attr(logLik(map), "df"), nrow(map$mapping) * rank(d) + 1L
    )
  }
  # the weights do not change the rank
  weights <- rep(c(1, 2, 0.5), length.out = nrow(data))
  expect_identical(small_gtm(grid, dist(data), weights = weights)$dimension, 4L)
  # a given dimension
  map <- small_gtm(grid, dist(data), dimension = 2)
  expect_identical(map$dimension, 2)
  expect_identical(attr(logLik(map), "df"), nrow(map$mapping) * 2 + 1)
  # one variable
  expect_identical(small_gtm(grid, dist(data[, 1]))$dimension, 1L)
})

test_that("the scaled relational GTM is in the units of the data (#157)", {
  data <- gtm_data() * 3
  grid <- som_grid(6, 5)
  model <- gtm_model(grid, scaling = "unit_variance")
  vector <- without_coarse_warning(fit(model, data))
  relational <- without_coarse_warning(fit(model, dist(data)))
  kernel_map <- without_coarse_warning(
    fit(model, as_kernel_matrix(tcrossprod(data)))
  )
  centre <- colMeans(data)
  for (map in list(relational, kernel_map)) {
    expect_equal(map$scale, 3)
    expect_equal(
      sweep(map$prototypes %*% data, 2, centre) / 3, vector$prototypes,
      tolerance = 1e-8, ignore_attr = TRUE
    )
    expect_equal(map$beta * 9, vector$beta, tolerance = 1e-8)
    expect_equal(responsibilities(map), responsibilities(vector),
      tolerance = 1e-8, ignore_attr = TRUE
    )
    expect_equal(
      as.numeric(logLik(map)),
      as.numeric(logLik(vector)) - 50 * 4 * log(3),
      tolerance = 1e-8
    )
    expect_equal(magnification(map), 9 * magnification(vector),
      tolerance = 1e-8
    )
    expect_equal(quantisation_error(map), 9 * quantisation_error(vector),
      tolerance = 1e-8
    )
    expect_equal(map$trace$error, 9 * vector$trace$error, tolerance = 1e-8)
  }
  # with weights, as the dissimilarities divided by the scale
  weights <- rep(1:3, length.out = 21)
  scaled <- without_negative_warning(without_coarse_warning(
    fit(gtm_model(som_grid(8, 6), scaling = "unit_variance"), eurodist,
      weights = weights
    )
  ))
  divided <- without_negative_warning(without_coarse_warning(
    fit(gtm_model(som_grid(8, 6)), eurodist / scaled$scale, weights = weights)
  ))
  shift <- sum(weights) * scaled$dimension * log(scaled$scale)
  expect_equal(scaled$prototypes, divided$prototypes)
  expect_equal(scaled$beta * scaled$scale^2, divided$beta)
  expect_equal(scaled$trace$log_likelihood, divided$trace$log_likelihood - shift)
  expect_equal(responsibilities(scaled), responsibilities(divided))
  expect_equal(
    without_negative_warning(quantisation_error(scaled)),
    scaled$scale^2 * without_negative_warning(quantisation_error(divided))
  )
  new_data <- as.matrix(eurodist)[, c(3, 8)] + 50
  expect_equal(
    responsibilities(scaled, new_data),
    responsibilities(divided, new_data / scaled$scale)
  )
  # the scale with the correction of unbiased weighted variances
  normalised <- weights / sum(weights)
  root <- sqrt(normalised)
  gram <- -0.5 * weighted_double_centering(as.matrix(eurodist)^2, weights)
  values <- eigen(gram * tcrossprod(root), only.values = TRUE)$values
  expect_equal(
    scaled$scale,
    sqrt(mean(values[1:11]) / (1 - sum(normalised^2)))
  )
})

test_that("a relational GTM warns once about negative distances (#157)", {
  classes <- character()
  map <- withCallingHandlers(
    without_coarse_warning(
      fit(gtm_model(som_grid(8, 6), scaling = "unit_variance"), eurodist)
    ),
    warning = function(w) {
      classes <<- c(classes, class(w)[1])
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(classes, "yasomi_warning_negative")
})

test_that("the fit warns that the mapping collapsed (#157)", {
  grid <- som_grid(8, 6)
  expect_warning(
    fit(gtm_model(grid), gtm_data() * 1e4),
    class = "yasomi_warning_collapsed_mapping"
  )
  expect_warning(
    without_negative_warning(fit(gtm_model(grid), eurodist)),
    class = "yasomi_warning_collapsed_mapping"
  )
  expect_no_warning(
    without_coarse_warning(fit(gtm_model(grid), gtm_data()))
  )
  ## the spread of a collapsed mapping is a rounding error
  expect_snapshot(
    invisible(fit(gtm_model(som_grid(4, 3)), cbind(c(-1, 1), c(1, -1)) * 1e5)),
    transform = function(lines) {
      sub("within [0-9.e+-]+ standard", "within <spread> standard", lines)
    }
  )
})

test_that("relational and kernel GTMs are described (#157)", {
  data <- gtm_data()
  grid <- som_grid(6, 5)
  model <- gtm_model(grid, scaling = "unit_variance")
  relational <- without_coarse_warning(fit(model, dist(data * 2)))
  kernel_map <- without_coarse_warning(
    fit(update(model, dimension = 3), as_kernel_matrix(tcrossprod(data * 2)))
  )
  expect_snapshot({
    relational
    kernel_map
    summary(relational)
    update(model, dimension = 3)
  })
  expect_identical(summary(kernel_map)$type, "kernel")
  expect_identical(summary(kernel_map)$dimension, 3)
  expect_identical(summary(kernel_map)$scale, kernel_map$scale)
  expect_equal(summary(relational)$scale, 2)
  expect_identical(summary(small_gtm(grid, data))$scale, 1)
})

test_that("relational and kernel GTMs have the measures and tidiers (#157)", {
  data <- gtm_data()
  grid <- som_grid(6, 5, topology = "hexagonal")
  vector <- small_gtm(grid, data, max_iter = 20)
  relational <- without_coarse_warning(
    fit(gtm_model(grid, max_iter = 20), dist(data), keep_history = TRUE)
  )
  vector_history <- without_coarse_warning(
    fit(gtm_model(grid, max_iter = 20), data, keep_history = TRUE)
  )
  expect_identical(dim(relational$history), c(30L, 50L, 21L))
  expect_equal(training_quality(relational), training_quality(vector_history),
    tolerance = 1e-8
  )
  frame <- data.frame(id = seq_len(50))
  expect_equal(
    augment(relational, data = frame)[, -1], augment(vector)[, -(1:4)],
    tolerance = 1e-8, ignore_attr = TRUE
  )
  expect_equal(topographic_error(relational), topographic_error(vector))
  expect_equal(kaski_lagus_error(relational), kaski_lagus_error(vector),
    tolerance = 1e-8
  )
})

test_that("predict() of relational and kernel GTMs is that of vectors (#157)", {
  data <- gtm_data()
  train <- seq(1, 50, by = 2)
  grid <- som_grid(5, 4, topology = "hexagonal")
  vector <- small_gtm(grid, data[train, ])
  relational <- small_gtm(grid, dist(data[train, ]))
  kernel <- without_negative_warning(
    small_gtm(grid, as_kernel_matrix(tcrossprod(data[train, ])))
  )
  expected <- predict(vector, data[-train, ])
  cross <- as.matrix(dist(data))[train, -train]
  expect_equal(predict(relational, cross), expected, tolerance = 1e-8)
  values <- tcrossprod(data[train, ], data[-train, ])
  norms <- rowSums(data[-train, ]^2)
  expect_equal(
    without_negative_warning(
      predict(kernel, values, new_data_norms = norms)
    ),
    expected,
    tolerance = 1e-8
  )
})

test_that("the coefficient space gives the cache of any prototypes (#157)", {
  data <- gtm_data()
  squared <- as.matrix(dist(data))^2
  space <- coefficient_space(squared, NULL, 4L)
  withr::local_seed(3)
  prototypes <- matrix(stats::runif(6 * 50), 6)
  prototypes <- prototypes / rowSums(prototypes)
  cache <- space$cache(prototypes)
  expect_equal(cache$Dalpha, squared %*% t(prototypes))
  expect_equal(
    cache$nf, 0.5 * diag(prototypes %*% squared %*% t(prototypes))
  )
  # the squared distances to the points of the prototypes
  points <- prototypes %*% data
  expect_equal(
    sweep(cache$Dalpha, 2, cache$nf),
    outer(rowSums(data^2), rowSums(points^2), "+") -
      2 * tcrossprod(data, points),
    ignore_attr = TRUE
  )
  # an embedding without variance keeps its scale
  expect_identical(embedding_scale(c(0, 0), 2, rep(1, 3)), 1)
})

test_that("the GTM of several dissimilarities is that of their sum (#230)", {
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4), max_iter = 20)
  sepal <- dist(data[, 1:2])
  petal <- dist(data[, 3:4])
  several <- without_coarse_warning(
    fit(model, list(sepal = sepal, petal = petal))
  )
  whole <- without_coarse_warning(fit(model, dist(data)))
  expect_s3_class(
    several, c("gtm_relational", "gtm_fit", "som_relational", "som_fit"),
    exact = TRUE
  )
  expect_identical(several$dissimilarity_weights, c(sepal = 1, petal = 1))
  expect_equal(several$prototypes, whole$prototypes, tolerance = 1e-8)
  expect_equal(logLik(several), logLik(whole), tolerance = 1e-8)
  expect_identical(several$unit, whole$unit)
  # new observations: one matrix per dissimilarity
  new <- list(
    sepal = as.matrix(sepal)[, 1:6], petal = as.matrix(petal)[, 1:6]
  )
  expect_identical(predict(several, new)$.unit, several$unit[1:6])
  expect_equal(
    responsibilities(several, new), responsibilities(several)[1:6, ],
    ignore_attr = TRUE
  )
  # in the order of the names
  expect_identical(
    predict(several, new[2:1])$.unit, several$unit[1:6]
  )
  expect_error(
    predict(several, as.matrix(sepal)[, 1:6]),
    class = "yasomi_error_dimension"
  )
  # the unit variance of the embedding of the combined dissimilarities
  scaled <- without_coarse_warning(fit(
    update(model, scaling = "unit_variance"),
    list(sepal = 10 * sepal, petal = 10 * petal)
  ))
  reference <- without_coarse_warning(
    fit(update(model, scaling = "unit_variance"), 10 * dist(data))
  )
  expect_equal(scaled$prototypes, reference$prototypes, tolerance = 1e-8)
  expect_equal(scaled$scale, reference$scale)
})

test_that("the GTM of a Nyström approximation is that of its coordinates (#230)", {
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4), max_iter = 20)
  distances <- dist(data)
  # every observation a landmark, every axis kept: the embedding of the
  # dissimilarities, hence the GTM of the vectors and of the
  # dissimilarities
  full <- nystrom_data(distances, landmarks = 50, tolerance = 0)
  map <- without_coarse_warning(fit(model, full))
  expect_s3_class(
    map,
    c("som_nystrom", "gtm_numeric", "gtm_fit", "som_numeric", "som_fit"),
    exact = TRUE
  )
  vectors <- without_coarse_warning(fit(model, data))
  relational <- without_coarse_warning(fit(model, distances))
  expect_equal(map$beta, vectors$beta, tolerance = 1e-8)
  expect_equal(logLik(map), logLik(vectors), tolerance = 1e-8)
  expect_equal(
    responsibilities(map), responsibilities(relational),
    tolerance = 1e-6, ignore_attr = TRUE
  )
  expect_identical(map$unit, vectors$unit)
  expect_identical(map$dimension, ncol(full$coordinates))
  # the GTM of the coordinates
  withr::local_seed(4)
  approximation <- nystrom_data(distances, landmarks = 12)
  fitted <- without_coarse_warning(fit(model, approximation))
  direct <- without_coarse_warning(fit(model, approximation$coordinates))
  expect_equal(fitted$prototypes, direct$prototypes)
  expect_equal(fitted$trace, direct$trace)
  expect_identical(fitted$nystrom$landmarks, approximation$landmarks)
  expect_null(fitted$nystrom$coordinates)
  # new observations, by their dissimilarities to the landmarks
  new <- as.matrix(distances)[approximation$landmarks, 1:6]
  predicted <- predict(fitted, new)
  expect_identical(predicted$.unit, fitted$unit[1:6])
  expect_equal(
    posterior_means(fitted, new), posterior_means(fitted)[1:6, ],
    ignore_attr = TRUE
  )
  expect_equal(
    as.numeric(logLik(fitted, new_data = new)),
    sum(gtm_responsibilities(fitted, NULL, call = NULL)$log_likelihood[1:6])
  )
  expect_error(
    predict(fitted, as.matrix(distances)[, 1:6]),
    class = "yasomi_error_dimension"
  )
  # a kernel
  kernel <- as_kernel_matrix(tcrossprod(data))
  features <- nystrom_data(kernel, landmarks = 50, tolerance = 0)
  expect_equal(
    logLik(without_coarse_warning(fit(model, features))), logLik(vectors),
    tolerance = 1e-8
  )
  # the description of the map, and what it refuses
  printed <- cli::ansi_strip(format(fitted))
  expect_match(printed, "Nystr.m approximation of dissimilarities",
    all = FALSE
  )
  expect_match(
    cli::ansi_strip(format(summary(fitted))), "12 landmarks",
    all = FALSE
  )
  expect_error(
    fit(update(model, scaling = "unit_variance"), approximation),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    fit(update(model, saliency = TRUE), approximation),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    fit(update(model, dimension = 2), approximation),
    "dissimilarities and kernels only"
  )
})
